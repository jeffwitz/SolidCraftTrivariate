//! Adapt SolidCraft edge and face selections to the stock-corner kernel or host blend.
//! The host owns the B-rep topology and executes the edit as a timeline transaction.
//! Tangent propagation is configurable for host blends across split rims.

use super::*;
use solidcraft_trivariate::{
    edge_ops::{EdgeClass, request::ClassifiedChain},
    embedded_edge_edit::{self, HostProjection},
    json::Json as KernelJson,
};
use std::collections::{BTreeSet, HashMap};

struct NativeImport {
    feature_id: u64,
    model: KernelJson,
    projection: Option<HostProjection>,
}

fn preparation_failure(failure: embedded_edge_edit::RequestFailure) -> PluginError {
    bad(
        "selection",
        format!(
            "native edge treatment refused ({:?}): {}",
            failure.code, failure.details.explanation
        ),
    )
}

enum BodyOperand {
    Native(NativeImport),
    HostTreatment,
    Host,
}

fn treatment_operand(
    params: &Value,
    resolve: impl FnOnce(bool) -> Result<BodyOperand, PluginError>,
) -> Result<BodyOperand, PluginError> {
    if params["use_solidcraft"].as_bool() == Some(true) {
        return Ok(BodyOperand::HostTreatment);
    }
    // Previous callers opted in only for bodies derived from a native import.
    resolve(params["allow_host_blend"].as_bool() == Some(true))
}

fn mixed_body_route(
    has_native_import: bool,
    allow_host_blend: bool,
) -> Result<BodyOperand, PluginError> {
    match (has_native_import, allow_host_blend) {
        (false, _) => Ok(BodyOperand::Host),
        (true, true) => Ok(BodyOperand::HostTreatment),
        (true, false) => Err(bad(
            "selection",
            "This body combines a trivariate import with subsequent SolidCraft features. Select an edge or face of the finished body and enable ‘Use SolidCraft for this treatment (host only)’ to add a host treatment.",
        )),
    }
}

/// A live, unsuppressed host blend at this body's tip already has host-only
/// geometry. Its stored feature identifies that state across save and reopen.
fn host_blend_tip(features: &[Value], timeline: &Value) -> bool {
    let Some(tip_id) = features.last().and_then(|row| row["id"].as_u64()) else {
        return false;
    };
    timeline
        .pointer("/script/commands")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|step| step.pointer("/params/feature"))
        .any(|f| {
            f["id"].as_u64() == Some(tip_id)
                && f["suppressed"].as_bool() == Some(false)
                && matches!(f["type"].as_str(), Some("fillet" | "chamfer"))
        })
}

fn trivariate_operand(body: &str, allow_host_blend: bool) -> Result<BodyOperand, PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let row = data
        .get("bodies")
        .and_then(Value::as_array)
        .and_then(|rows| rows.iter().find(|r| r["body"] == body));
    let Some(features) = row
        .and_then(|r| r.get("features"))
        .and_then(Value::as_array)
    else {
        return Ok(BodyOperand::Host);
    };
    let timeline = export_timeline()?;
    let imports = timeline
        .pointer("/script/commands")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|step| step.pointer("/params/feature"))
        .filter(|feature| feature["type"] == "import");
    let [feature] = features.as_slice() else {
        let ids = features
            .iter()
            .filter_map(|row| row["id"].as_u64())
            .collect::<BTreeSet<_>>();
        let has_native_import = imports
            .filter(|feature| feature["id"].as_u64().is_some_and(|id| ids.contains(&id)))
            .any(|feature| {
                feature.get("solidcraft_trivariate_model").is_some()
                    || feature["step"].as_str().is_some_and(|step| {
                        step.contains(MODEL_MARKER) || step.contains(LEGACY_MODEL_MARKER)
                    })
            });
        return mixed_body_route(
            has_native_import,
            allow_host_blend || host_blend_tip(features, &timeline),
        );
    };
    let Some(id) = feature.get("id").and_then(Value::as_u64) else {
        return Ok(BodyOperand::Host);
    };
    let Some(feature) = imports
        .into_iter()
        .find(|feature| feature["id"].as_u64() == Some(id))
    else {
        // Feature IDs without a corresponding STEP import cannot designate
        // a native operand, even if a companion file uses the same ID.
        return Ok(BodyOperand::Host);
    };
    let step = feature["step"]
        .as_str()
        .ok_or_else(|| bad("model", "selected import feature has no STEP data"))?;
    let model = if let Some(model) = step_embedded_model(step)? {
        model
    } else if let Some(value) = feature.get("solidcraft_trivariate_model") {
        solidcraft_trivariate::json::parse(&value.to_string()).map_err(|e| bad("model", e))?
    } else {
        // The companion file is only an initial source model. Never trust it
        // for an edited import unless it still reproduces the active STEP.
        let path = format!("trivariate-model-{id}.json");
        let Ok(bytes) = files::read_file(GRANT, &path) else {
            return Ok(BodyOperand::Host);
        };
        solidcraft_trivariate::json::parse(
            std::str::from_utf8(&bytes).map_err(|e| bad("model", e))?,
        )
        .map_err(|e| bad("model", e))?
    };
    let projection = if embedded_edge_edit::is_operand(&model) {
        let projection = HostProjection::from_operand(&model).map_err(preparation_failure)?;
        let expected = projection.export_step().map_err(preparation_failure)?;
        if step_data(step).is_none() || step_data(step) != step_data(&expected) {
            return Err(bad(
                "model",
                "stored native parents do not reproduce the selected feature",
            ));
        }
        Some(projection)
    } else {
        let expected_exchange =
            solidcraft_trivariate::edge_treatment_complex::export_audited_operand_step(&model)
                .map_err(|e| bad("model", e))?;
        let expected_host =
            solidcraft_trivariate::edge_treatment_complex::export_host_operand_step(&model)
                .map_err(|e| bad("model", e))?;
        if step_data(step).is_none()
            || (step_data(step) != step_data(&expected_exchange)
                && step_data(step) != step_data(&expected_host))
        {
            return Err(bad(
                "model",
                "stored trivariate operand does not match the selected feature geometry",
            ));
        }
        None
    };
    Ok(BodyOperand::Native(NativeImport {
        feature_id: id,
        model,
        projection,
    }))
}

pub(crate) fn authenticated_treated_stock(body: &str) -> Result<Option<KernelJson>, PluginError> {
    match trivariate_operand(body, true)? {
        BodyOperand::Native(import) if import.model.field("solidcraft_operand").is_ok() => {
            Ok(Some(import.model))
        }
        _ => Ok(None),
    }
}

const MODEL_MARKER: &str = "/* SOLIDCRAFT_TRIVARIATE_MODEL_V1_PART:";
const LEGACY_MODEL_MARKER: &str = "/* SOLIDCRAFT_TRIVARIATE_MODEL_V1:";
const MODEL_CHUNK_HEX: usize = 512;
const MAX_OPERAND_BYTES: usize = 2 * 1024 * 1024;

fn step_data(step: &str) -> Option<&str> {
    let start = step.find("\nDATA;\n")? + 1;
    Some(&step[start..])
}

fn step_embedded_model(
    step: &str,
) -> Result<Option<solidcraft_trivariate::json::Json>, PluginError> {
    let mut chunks = Vec::new();
    for (start, _) in step.match_indices(MODEL_MARKER) {
        let payload_start = start + MODEL_MARKER.len();
        let end = step[payload_start..]
            .find(" */")
            .map(|offset| payload_start + offset)
            .ok_or_else(|| bad("model", "incomplete embedded operand marker"))?;
        let part = &step[payload_start..end];
        let (ordinal, hex) = part
            .split_once(':')
            .ok_or_else(|| bad("model", "malformed embedded operand part"))?;
        let (index, total) = ordinal
            .split_once('/')
            .ok_or_else(|| bad("model", "malformed embedded operand part number"))?;
        let index = index.parse::<usize>().map_err(|e| bad("model", e))?;
        let total = total.parse::<usize>().map_err(|e| bad("model", e))?;
        if total == 0
            || total > (MAX_OPERAND_BYTES * 2 / MODEL_CHUNK_HEX)
            || index == 0
            || index > total
            || hex.is_empty()
            || hex.len() > MODEL_CHUNK_HEX
            || hex.len() % 2 != 0
            || !hex.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err(bad(
                "model",
                "invalid embedded operand part bounds or encoding",
            ));
        }
        chunks.push((index, total, hex.to_string()));
    }
    if !chunks.is_empty() {
        chunks.sort_by_key(|part| part.0);
        let total = chunks[0].1;
        if chunks.len() != total
            || chunks.iter().enumerate().any(|(position, part)| {
                part.0 != position + 1
                    || part.1 != total
                    || (position + 1 < total && part.2.len() != MODEL_CHUNK_HEX)
            })
        {
            return Err(bad(
                "model",
                "embedded operand parts are missing, duplicated or out of order",
            ));
        }
        let hex = chunks.into_iter().map(|part| part.2).collect::<String>();
        if hex.len() / 2 > MAX_OPERAND_BYTES {
            return Err(bad("model", "embedded operand exceeds 2 MiB"));
        }
        let bytes = decode_hex(&hex)?;
        let text = std::str::from_utf8(&bytes).map_err(|e| bad("model", e))?;
        return solidcraft_trivariate::json::parse(text)
            .map(Some)
            .map_err(|e| bad("model", e));
    }
    let Some(start) = step.find(LEGACY_MODEL_MARKER) else {
        return Ok(None);
    };
    let payload_start = start + LEGACY_MODEL_MARKER.len();
    let end = step[payload_start..]
        .find(" */")
        .map(|offset| payload_start + offset)
        .ok_or_else(|| bad("model", "incomplete embedded operand marker"))?;
    let hex = &step[payload_start..end];
    if hex.len() > MAX_OPERAND_BYTES * 2 {
        return Err(bad("model", "embedded operand exceeds 2 MiB"));
    }
    let bytes = decode_hex(hex)?;
    let text = std::str::from_utf8(&bytes).map_err(|e| bad("model", e))?;
    solidcraft_trivariate::json::parse(text)
        .map(Some)
        .map_err(|e| bad("model", e))
}

fn decode_hex(hex: &str) -> Result<Vec<u8>, PluginError> {
    if hex.len() % 2 != 0 || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(bad("model", "invalid embedded operand marker"));
    }
    let bytes = hex
        .as_bytes()
        .chunks_exact(2)
        .map(|pair| {
            let digits = std::str::from_utf8(pair).map_err(|e| bad("model", e))?;
            u8::from_str_radix(digits, 16).map_err(|e| bad("model", e))
        })
        .collect::<Result<Vec<_>, PluginError>>()?;
    Ok(bytes)
}

pub(crate) fn embed_model_in_step(
    step: &str,
    model: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    let hex = model
        .to_string()
        .bytes()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    if hex.len() / 2 > MAX_OPERAND_BYTES {
        return Err(bad("model", "embedded operand exceeds 2 MiB"));
    }
    let total = hex.len().div_ceil(MODEL_CHUNK_HEX);
    let marker = hex
        .as_bytes()
        .chunks(MODEL_CHUNK_HEX)
        .enumerate()
        .map(|(index, chunk)| {
            let payload = std::str::from_utf8(chunk).expect("hex chunk is ASCII");
            format!("{MODEL_MARKER}{}/{}:{payload} */\n", index + 1, total)
        })
        .collect::<String>();
    let index = step
        .find("DATA;")
        .ok_or_else(|| bad("model", "exported STEP has no DATA section"))?;
    let mut output = String::with_capacity(step.len() + marker.len());
    output.push_str(&step[..index]);
    output.push_str(&marker);
    output.push_str(&step[index..]);
    Ok(output)
}

fn homogeneous_point(h: [i64; 4]) -> Result<[f64; 3], &'static str> {
    if h[3] <= 0 {
        return Err("boundary edge has a nonpositive rational weight");
    }
    Ok([
        h[0] as f64 / h[3] as f64,
        h[1] as f64 / h[3] as f64,
        h[2] as f64 / h[3] as f64,
    ])
}

fn curve_point(controls: &[[i64; 4]], t: f64) -> Result<[f64; 3], &'static str> {
    let n = controls
        .len()
        .checked_sub(1)
        .ok_or("empty boundary curve")?;
    let mut h = [0.0; 4];
    for (i, c) in controls.iter().enumerate() {
        let choose = (0..i).fold(1.0, |a, j| a * (n - j) as f64 / (j + 1) as f64);
        let b = choose * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32);
        for axis in 0..4 {
            h[axis] += b * c[axis] as f64;
        }
    }
    if h[3] <= 0.0 || !h[3].is_finite() {
        return Err("invalid rational boundary curve");
    }
    Ok([h[0] / h[3], h[1] / h[3], h[2] / h[3]])
}

fn curve_length(controls: &[[i64; 4]]) -> Result<f64, &'static str> {
    const N: usize = 128;
    let mut previous = curve_point(controls, 0.0)?;
    let mut length = 0.0;
    for i in 1..=N {
        let current = curve_point(controls, i as f64 / N as f64)?;
        length += distance(previous, current);
        previous = current;
    }
    Ok(length)
}

fn curve_distance(point: [f64; 3], controls: &[[i64; 4]]) -> Result<f64, &'static str> {
    const N: usize = 64;
    let mut best_t = 0.0;
    let mut best = f64::INFINITY;
    for i in 0..=N {
        let t = i as f64 / N as f64;
        let d = distance(curve_point(controls, t)?, point);
        if d < best {
            best = d;
            best_t = t;
        }
    }
    let mut lo = (best_t - 1.0 / N as f64).max(0.0);
    let mut hi = (best_t + 1.0 / N as f64).min(1.0);
    for _ in 0..32 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        if distance(curve_point(controls, m1)?, point) < distance(curve_point(controls, m2)?, point)
        {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    Ok(distance(curve_point(controls, 0.5 * (lo + hi))?, point).min(best))
}

fn shell_vertex_point(vertex: [i128; 4]) -> Option<[f64; 3]> {
    if vertex[3] == 0 {
        return None;
    }
    Some([
        vertex[0] as f64 / vertex[3] as f64,
        vertex[1] as f64 / vertex[3] as f64,
        vertex[2] as f64 / vertex[3] as f64,
    ])
}

fn kernel_edge_indices(
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    selected: &EdgeRow,
) -> Result<Vec<usize>, PluginError> {
    let (Some(a), Some(b), Some(witness)) = (selected.start, selected.end, selected.mid) else {
        return Err(bad(
            "selection",
            "selected edge needs endpoint and midpoint witnesses",
        ));
    };
    let tol = (selected.length * 1e-7).max(2e-5);
    // Preserve exact matching for rational/curved host edges when the native
    // topology has not merged them with neighboring design spans.
    let exact: Vec<_> = shell
        .edges
        .iter()
        .enumerate()
        .filter_map(|(index, edge)| {
            let midpoint = curve_point(&edge.controls, 0.5).ok()?;
            if distance(midpoint, witness) > tol {
                return None;
            }
            let p0 = homogeneous_point(*edge.controls.first()?).ok()?;
            let p1 = homogeneous_point(*edge.controls.last()?).ok()?;
            ((distance(a, p0) <= tol && distance(b, p1) <= tol)
                || (distance(a, p1) <= tol && distance(b, p0) <= tol))
                .then_some(index)
        })
        .collect();
    if let [index] = exact.as_slice() {
        return Ok(vec![*index]);
    }
    if exact.len() > 1 {
        return Err(bad(
            "selection",
            format!(
                "SolidCraft edge {} matches multiple kernel boundary edges",
                selected.index
            ),
        ));
    }
    // `model.edges` reports host curves after tessellating at 0.2% of the
    // body's size. Curved host witnesses can therefore differ from the saved
    // rational design edge. Apply that envelope only to a direct endpoint-pair
    // candidate, never to the graph search for merged chains below.
    let (lo, hi) = shell
        .vertices
        .iter()
        .filter_map(|&v| shell_vertex_point(v))
        .fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(mut lo, mut hi), p| {
                for axis in 0..3 {
                    lo[axis] = lo[axis].min(p[axis]);
                    hi[axis] = hi[axis].max(p[axis]);
                }
                (lo, hi)
            },
        );
    let body_size = (0..3)
        .map(|axis| hi[axis] - lo[axis])
        .fold(0.0_f64, f64::max);
    let tessellation_envelope = (body_size * 2e-3).max(1e-3);
    let direct: Vec<_> = shell
        .edges
        .iter()
        .enumerate()
        .filter_map(|(index, edge)| {
            let p0 = homogeneous_point(*edge.controls.first()?).ok()?;
            let p1 = homogeneous_point(*edge.controls.last()?).ok()?;
            let same_endpoints = (distance(a, p0) <= tol && distance(b, p1) <= tol)
                || (distance(a, p1) <= tol && distance(b, p0) <= tol);
            if !same_endpoints {
                return None;
            }
            let midpoint_error = curve_distance(witness, &edge.controls).ok()?;
            let length_error = (curve_length(&edge.controls).ok()? - selected.length).abs();
            (midpoint_error <= tessellation_envelope && length_error <= tessellation_envelope)
                .then_some(index)
        })
        .collect();
    match direct.as_slice() {
        [index] => return Ok(vec![*index]),
        [] => {}
        _ => {
            return Err(bad(
                "selection",
                format!(
                    "SolidCraft edge {} matches {} design edges within the host tessellation envelope",
                    selected.index,
                    direct.len()
                ),
            ));
        }
    }
    let axis = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let length = axis.iter().map(|x| x * x).sum::<f64>().sqrt();
    if length <= tol {
        return Err(bad("selection", "selected host edge is degenerate"));
    }
    let parameter = |p: [f64; 3]| {
        ((p[0] - a[0]) * axis[0] + (p[1] - a[1]) * axis[1] + (p[2] - a[2]) * axis[2])
            / (length * length)
    };
    let mut candidates = Vec::new();
    for (index, edge) in shell.edges.iter().enumerate() {
        // SolidCraft can merge several straight design spans into one host
        // edge. Match each kernel curve as a subsegment of that selected line.
        let Some(first) = edge
            .controls
            .first()
            .copied()
            .and_then(|p| homogeneous_point(p).ok())
        else {
            continue;
        };
        let Some(last) = edge
            .controls
            .last()
            .copied()
            .and_then(|p| homogeneous_point(p).ok())
        else {
            continue;
        };
        let t0 = parameter(first);
        let t1 = parameter(last);
        if t0.min(t1) < -tol / length || t0.max(t1) > 1.0 + tol / length {
            continue;
        }
        let on_line = (0..=4).all(|i| {
            curve_point(&edge.controls, i as f64 / 4.0)
                .is_ok_and(|p| segment_distance(p, a, b) <= tol)
        });
        if on_line && (t1 - t0).abs() * length > tol {
            candidates.push((index, t0.min(t1), t0.max(t1)));
        }
    }
    candidates.sort_by(|x, y| x.1.total_cmp(&y.1).then_with(|| x.2.total_cmp(&y.2)));
    let mut cursor = 0.0;
    let param_tol = tol / length;
    let mut covered = Vec::new();
    for (index, lo, hi) in candidates {
        if hi < cursor - param_tol || lo > cursor + param_tol {
            continue;
        }
        if hi > cursor + param_tol {
            covered.push(index);
            cursor = hi;
        }
        if cursor >= 1.0 - param_tol {
            break;
        }
    }
    if cursor >= 1.0 - param_tol && (length - selected.length).abs() <= tol * 4.0 {
        return Ok(covered);
    }

    // Curved host edges may combine consecutive rational design spans. Match
    // their endpoint, midpoint, and arc-length witnesses as a unique graph path.
    let nearest_vertex = |point: [f64; 3]| -> Result<usize, PluginError> {
        let found: Vec<_> = shell
            .vertices
            .iter()
            .enumerate()
            .filter_map(|(index, &vertex)| {
                shell_vertex_point(vertex)
                    .filter(|p| distance(*p, point) <= tol)
                    .map(|_| index)
            })
            .collect();
        if let [index] = found.as_slice() {
            Ok(*index)
        } else {
            Err(bad(
                "selection",
                "curved host edge endpoint does not identify one design vertex",
            ))
        }
    };
    let start = nearest_vertex(a)?;
    let end = nearest_vertex(b)?;
    let mut adjacency = vec![Vec::new(); shell.vertices.len()];
    let edge_lengths: Vec<_> = shell
        .edges
        .iter()
        .map(|edge| curve_length(&edge.controls).unwrap_or(f64::INFINITY))
        .collect();
    for (index, edge) in shell.edges.iter().enumerate() {
        for vertex in edge.vertices {
            if let Some(list) = adjacency.get_mut(vertex) {
                list.push(index);
            }
        }
    }
    let length_tol = (selected.length * 2e-6).max(1e-4);
    let mut paths = Vec::<Vec<usize>>::new();
    let mut stack = vec![(start, Vec::<usize>::new(), BTreeSet::from([start]), 0.0)];
    while let Some((vertex, path, used, path_length)) = stack.pop() {
        if vertex == end && !path.is_empty() {
            if (path_length - selected.length).abs() <= length_tol
                && path.iter().any(|&index| {
                    curve_distance(witness, &shell.edges[index].controls)
                        .is_ok_and(|d| d <= tol * 4.0)
                })
            {
                paths.push(path);
            }
            continue;
        }
        if path.len() >= 32 || path_length >= selected.length + length_tol || paths.len() > 1 {
            continue;
        }
        for &edge_index in &adjacency[vertex] {
            if path.contains(&edge_index) || !edge_lengths[edge_index].is_finite() {
                continue;
            }
            let edge = &shell.edges[edge_index];
            let next = if edge.vertices[0] == vertex {
                edge.vertices[1]
            } else {
                edge.vertices[0]
            };
            if used.contains(&next) {
                continue;
            }
            let mut next_path = path.clone();
            next_path.push(edge_index);
            let mut next_used = used.clone();
            next_used.insert(next);
            stack.push((
                next,
                next_path,
                next_used,
                path_length + edge_lengths[edge_index],
            ));
        }
    }
    if let [path] = paths.as_slice() {
        Ok(path.clone())
    } else {
        Err(bad(
            "selection",
            format!(
                "curved SolidCraft edge {} maps to {} unique design-edge chains",
                selected.index,
                paths.len()
            ),
        ))
    }
}

fn kernel_edge_selection(
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    selected: &EdgeRow,
) -> Result<solidcraft_trivariate::edge_treatment_plan::EdgeSelection, PluginError> {
    use solidcraft_trivariate::edge_treatment_plan::{EdgeReference, EdgeSelection};
    let edge_indices = kernel_edge_indices(shell, selected)?;
    let mut references = Vec::new();
    for edge_index in edge_indices {
        let owner = shell
            .faces
            .iter()
            .find_map(|face| {
                face.loop_edges
                    .iter()
                    .position(|(edge, _)| *edge == edge_index)
                    .map(|loop_edge| EdgeReference {
                        block: face.block.clone(),
                        side: face.side.clone(),
                        loop_edge,
                    })
            })
            .ok_or_else(|| {
                bad(
                    "selection",
                    "selected boundary edge has no incident design face",
                )
            })?;
        references.push(owner);
    }
    Ok(EdgeSelection::EdgeChain { edges: references })
}

fn kernel_face_selection(
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    owners: &[Option<String>],
    boundary_indices: &[u64],
    host_edges: &[EdgeRow],
) -> Result<solidcraft_trivariate::edge_treatment_plan::EdgeSelection, PluginError> {
    use solidcraft_trivariate::edge_treatment_plan::EdgeSelection;
    let selected: BTreeSet<_> = boundary_indices
        .iter()
        .map(|id| {
            let host = host_edges
                .iter()
                .find(|edge| edge.index == *id)
                .ok_or_else(|| bad("selection", "selected face boundary edge is missing"))?;
            Ok(kernel_edge_indices(shell, host)?
                .into_iter()
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .flatten()
        .collect();
    let groups = solidcraft_trivariate::host_planar_faces::design_face_groups(shell, owners)
        .map_err(|e| bad("selection", e))?;
    let matches: Vec<_> = groups
        .iter()
        .filter(|group| {
            group
                .perimeter_edges
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
                == selected
        })
        .collect();
    let mut matching_groups: Vec<_> = matches;
    if matching_groups.is_empty() {
        // Existing documents still contain the ungrouped partition-shell STEP.
        // A click on one exact member patch expands to the owner group's whole
        // perimeter, but only when the patch identifies one unique group.
        let mut patch_groups = Vec::new();
        for group in &groups {
            for &member in &group.member_faces {
                let patch_edges: BTreeSet<_> = shell.faces[member]
                    .loop_edges
                    .iter()
                    .map(|&(edge, _)| edge)
                    .collect();
                if patch_edges == selected {
                    patch_groups.push(group);
                    break;
                }
            }
        }
        matching_groups = patch_groups;
    }
    if let [group] = matching_groups.as_slice() {
        let mut references = Vec::with_capacity(group.perimeter_edges.len());
        for &edge in &group.perimeter_edges {
            let uses: Vec<_> = shell
                .faces
                .iter()
                .enumerate()
                .filter_map(|(face_index, face)| {
                    face.loop_edges
                        .iter()
                        .position(|&(candidate, _)| candidate == edge)
                        .map(|loop_edge| (face_index, loop_edge))
                })
                .collect();
            let [(face_index, loop_edge), _] = uses.as_slice() else {
                return Err(bad(
                    "selection",
                    "group perimeter edge has invalid shell incidence",
                ));
            };
            let face = &shell.faces[*face_index];
            references.push(solidcraft_trivariate::edge_treatment_plan::EdgeReference {
                block: face.block.clone(),
                side: face.side.clone(),
                loop_edge: *loop_edge,
            });
        }
        return Ok(EdgeSelection::EdgeChain { edges: references });
    }
    if matching_groups.len() > 1 {
        return Err(bad(
            "selection",
            format!(
                "selected grouped face boundary maps to {} construction faces",
                matching_groups.len()
            ),
        ));
    }

    // Preserve the existing exact feature route for single-patch design faces.
    let features: BTreeSet<_> = shell
        .faces
        .iter()
        .map(|face| face.feature.clone())
        .collect();
    let mut matches = Vec::new();
    for feature in features {
        let mut uses = HashMap::<usize, usize>::new();
        for face in shell.faces.iter().filter(|face| face.feature == feature) {
            for &(edge, _) in &face.loop_edges {
                *uses.entry(edge).or_default() += 1;
            }
        }
        let boundary: BTreeSet<_> = uses
            .into_iter()
            .filter_map(|(edge, count)| (count == 1).then_some(edge))
            .collect();
        if boundary == selected {
            matches.push(feature);
        }
    }
    let [feature] = matches.as_slice() else {
        return Err(bad(
            "selection",
            format!(
                "selected SolidCraft face boundary maps to {} kernel design faces",
                matches.len()
            ),
        ));
    };
    Ok(EdgeSelection::Face {
        feature: feature.clone(),
    })
}

/// Resolve one native face pick without broadening across adjacent coplanar
/// faces. A grouped presentation face already represents its complete source
/// construction face; its directly incident host edges are the full boundary.
fn face_boundary_edges_direct(
    selected: &[Value],
    faces: &[FaceRow],
    edges: &[EdgeRow],
    body: &str,
) -> Result<Vec<u64>, PluginError> {
    let face_by_index: HashMap<u64, &FaceRow> = faces.iter().map(|f| (f.index, f)).collect();
    let mut result = BTreeSet::new();
    for item in selected {
        let index = item.get("index").and_then(Value::as_u64).ok_or_else(|| {
            bad(
                "selection",
                "each selected face needs its model.faces index",
            )
        })?;
        let face = face_by_index.get(&index).ok_or_else(|| {
            bad(
                "selection",
                format!("face index {index} is not present on `{body}`"),
            )
        })?;
        let name = face.name.as_deref().ok_or_else(|| {
            bad(
                "selection",
                format!("face {index} on `{body}` has no host selection handle"),
            )
        })?;
        verify_face_witness(body, name, point_witness(item)?)?;
        let mut incident = 0;
        for edge in edges {
            let Some(edge_name) = edge.name.as_deref() else {
                continue;
            };
            let sides = edge_face_sides(edge_name);
            if sides.len() == 2 && sides.iter().filter(|side| **side == name).count() == 1 {
                result.insert(edge.index);
                incident += 1;
            }
        }
        if incident == 0 {
            return Err(bad(
                "selection",
                "selected design face has no host boundary edges",
            ));
        }
    }
    if result.is_empty() {
        return Err(bad(
            "selection",
            "selected design face has no resolvable boundary",
        ));
    }
    Ok(result.into_iter().collect())
}

/// SolidCraft 0.52's exact STEP-import face handle is scoped to the feature
/// and carries the ordinal of its face in the imported shell. Selection is
/// constrained to the two incident handles before witnesses verify the edge.
fn imported_face_pair(edge: &EdgeRow, feature_id: u64) -> Result<[usize; 2], PluginError> {
    let name = edge
        .name
        .as_deref()
        .ok_or_else(|| bad("selection", "selected edge has no live host handle"))?;
    let sides = edge_face_sides(name);
    let [first, second] = sides.as_slice() else {
        return Err(bad(
            "selection",
            "selected edge needs two incident import faces",
        ));
    };
    let prefix = format!("F{feature_id}:face:");
    let ordinal = |side: &str| {
        side.strip_prefix(&prefix)
            .and_then(|value| value.parse::<usize>().ok())
            .ok_or_else(|| {
                bad(
                    "selection",
                    "selected edge lacks exact STEP-import face identity",
                )
            })
    };
    let pair = [ordinal(first)?, ordinal(second)?];
    if pair[0] == pair[1] {
        return Err(bad(
            "selection",
            "selected edge has duplicated host face identity",
        ));
    }
    Ok(pair)
}

fn exact_import_edge(
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    edge: &EdgeRow,
    candidates: impl IntoIterator<Item = usize>,
) -> Result<usize, PluginError> {
    let (Some(a), Some(b), Some(mid)) = (edge.start, edge.end, edge.mid) else {
        return Err(bad(
            "selection",
            "selected edge needs endpoint and midpoint witnesses",
        ));
    };
    let quantum = solidcraft_trivariate::tolerance::QUANTUM;
    let tolerance = quantum.numerator as f64 / quantum.denominator as f64;
    let mut matches = candidates.into_iter().filter(|&index| {
        let native = &shell.edges[index];
        let (Ok(first), Ok(last), Ok(center)) = (
            homogeneous_point(native.controls[0]),
            homogeneous_point(native.controls[native.controls.len() - 1]),
            curve_point(&native.controls, 0.5),
        ) else {
            return false;
        };
        distance(mid, center) <= tolerance
            && ((distance(a, first) <= tolerance && distance(b, last) <= tolerance)
                || (distance(b, first) <= tolerance && distance(a, last) <= tolerance))
    });
    let candidate = matches.next().ok_or_else(|| {
        bad(
            "selection",
            "host witnesses disagree with the imported face pair",
        )
    })?;
    if matches.next().is_some() {
        return Err(bad(
            "selection",
            "host face pair has ambiguous edge witnesses",
        ));
    }
    Ok(candidate)
}

fn find_edge(edges: &[EdgeRow], index: u64) -> Result<&EdgeRow, PluginError> {
    edges
        .iter()
        .find(|edge| edge.index == index)
        .ok_or_else(|| {
            bad(
                "selection",
                "selected edge is absent from SolidCraft topology",
            )
        })
}

fn projected_edge(
    projection: &HostProjection,
    edge: &EdgeRow,
    feature_id: u64,
) -> Result<([String; 2], usize), PluginError> {
    let pair = imported_face_pair(edge, feature_id)?;
    let index = exact_import_edge(projection.shell(), edge, projection.incident_edges(pair))?;
    projection.edge_targets[index].clone().ok_or_else(|| {
        bad(
            "selection",
            "selected edge has no prepared vertical crease lineage",
        )
    })
}

fn edge_target(
    (adjacent_design_faces, piece_index): ([String; 2], usize),
) -> solidcraft_trivariate::edge_ops::SelectionTarget {
    solidcraft_trivariate::edge_ops::SelectionTarget::Edge {
        adjacent_design_faces,
        piece_index,
    }
}

/// A perforated cap has separate inner and outer loops. One verified host
/// segment per exterior wall selects that wall's entire semantic chain.
fn perforated_outer_selection(
    face_rows: &[KernelJson],
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    pairs: &[[usize; 2]],
) -> Option<solidcraft_trivariate::edge_ops::SelectionTarget> {
    let source = |f: usize| {
        let face = shell.faces.get(f)?;
        let lineage = face_rows
            .iter()
            .find(|r| {
                r.field("block").and_then(KernelJson::text) == Ok(&face.block)
                    && r.field("side").and_then(KernelJson::text) == Ok(&face.side)
            })?
            .field("lineage")
            .ok()?;
        let role = lineage.field("role").and_then(KernelJson::text).ok()?;
        let name = solidcraft_trivariate::edge_ops::request::design_face_name(
            lineage
                .field("operation_id")
                .and_then(KernelJson::text)
                .ok()?,
            role,
            lineage
                .field("sketch_entity_id")
                .and_then(KernelJson::text)
                .ok(),
        );
        Some((role, name))
    };
    let mut caps = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for &[a, b] in pairs {
        let (cap, wall) = match (source(a)?, source(b)?) {
            (("cap_start" | "cap_end", cap), ("lateral", wall))
            | (("lateral", wall), ("cap_start" | "cap_end", cap)) => (cap, wall),
            _ => return None,
        };
        caps.insert(cap);
        walls.insert(wall);
    }
    let [design_face] = caps.into_iter().collect::<Vec<_>>().try_into().ok()?;
    Some(
        solidcraft_trivariate::edge_ops::SelectionTarget::OuterCapEdges {
            design_face,
            lateral_faces: walls.into_iter().collect::<Vec<_>>().try_into().ok()?,
        },
    )
}

/// The adjacent import face handles supply the identity; verify the mapped
/// edge geometrically before counting it toward the cap's complete perimeter.
fn complete_cap_selection(
    model: &KernelJson,
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    edges: &[EdgeRow],
    picks: &BTreeSet<u64>,
    feature_id: u64,
) -> Result<Option<solidcraft_trivariate::edge_ops::SelectionTarget>, PluginError> {
    if picks.len() < 4 {
        return Ok(None);
    }
    let Ok(face_rows) = model.field("design_faces").and_then(KernelJson::items) else {
        return Ok(None);
    };
    let perforated = face_rows.iter().any(|r| {
        r.field("lineage")
            .and_then(|l| l.field("role"))
            .and_then(KernelJson::text)
            == Ok("through_wall")
    });
    if !perforated && picks.len() != 4 {
        return Ok(None);
    }
    let imports = picks
        .iter()
        .map(|&index| {
            let edge = find_edge(edges, index)?;
            Ok((edge, imported_face_pair(edge, feature_id)?))
        })
        .collect::<Result<Vec<_>, PluginError>>()?;
    let outer = if perforated {
        let pairs = imports.iter().map(|(_, pair)| *pair).collect::<Vec<_>>();
        let Some(target) = perforated_outer_selection(face_rows, shell, &pairs) else {
            return Ok(None);
        };
        Some(target)
    } else {
        None
    };
    let mut selected = BTreeSet::new();
    for (edge, [a, b]) in imports {
        let patch = |i: usize| {
            shell
                .faces
                .get(i)
                .ok_or_else(|| bad("selection", "imported face does not exist in native shell"))
        };
        let first = patch(a)?;
        let second = patch(b)?;
        let candidates = first
            .loop_edges
            .iter()
            .map(|(i, _)| *i)
            .filter(|i| second.loop_edges.iter().any(|(j, _)| i == j));
        selected.insert(exact_import_edge(shell, edge, candidates)?);
    }
    if outer.is_some() {
        return Ok(outer);
    }
    let Some(face) = shell.faces.iter().find(|f| {
        f.loop_edges
            .iter()
            .map(|(i, _)| *i)
            .collect::<BTreeSet<_>>()
            == selected
    }) else {
        return Ok(None);
    };
    let row = face_rows.iter().find(|r| {
        r.field("block").and_then(KernelJson::text) == Ok(face.block.as_str())
            && r.field("side").and_then(KernelJson::text) == Ok(face.side.as_str())
    });
    let Some(lineage) = row.and_then(|r| r.field("lineage").ok()) else {
        return Ok(None);
    };
    // A partition patch can have its own four-edge loop. Selecting that loop
    // must not expand the request to other patches of its design face.
    if face_rows
        .iter()
        .filter(|row| row.field("lineage").ok() == Some(lineage))
        .count()
        != 1
    {
        return Ok(None);
    }
    let role = lineage
        .field("role")
        .and_then(KernelJson::text)
        .map_err(|e| bad("selection", e))?;
    if !matches!(role, "cap_start" | "cap_end") {
        return Ok(None);
    }
    let op = lineage
        .field("operation_id")
        .and_then(KernelJson::text)
        .map_err(|e| bad("selection", e))?;
    let entity = lineage
        .field("sketch_entity_id")
        .and_then(KernelJson::text)
        .ok();
    Ok(Some(
        solidcraft_trivariate::edge_ops::SelectionTarget::Face {
            design_face: solidcraft_trivariate::edge_ops::request::design_face_name(
                op, role, entity,
            ),
        },
    ))
}

fn apply_kernel_treatment(
    feature_id: u64,
    model: &KernelJson,
    target: solidcraft_trivariate::edge_ops::SelectionTarget,
    entry: &str,
    amount: f64,
) -> Result<String, PluginError> {
    let scale = solidcraft_trivariate::tolerance::QUANTUM.denominator as i64;
    let numerator = (amount * scale as f64).round() as i64;
    if numerator <= 0 || ((numerator as f64 / scale as f64) - amount).abs() > 5e-10 {
        return Err(bad(
            if entry == "fillet" {
                "radius_mm"
            } else {
                "distance_mm"
            },
            "kernel edge treatment accepts at most six decimal places in millimetres",
        ));
    }
    use solidcraft_trivariate::edge_ops::{
        EdgeOperation, EdgeTreatmentRequest, EdgeTreatmentSelection, RationalMeasure,
        RegularityMode,
    };
    let size = RationalMeasure {
        numerator: numerator as i128,
        denominator: scale as i128,
    };
    let operation = if entry == "fillet" {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    };
    let request = EdgeTreatmentRequest {
        operand: model.clone(),
        selection: EdgeTreatmentSelection {
            target,
            include_tangent_chain: None,
        },
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    let next_model = treatment_outcome_model(
        solidcraft_trivariate::edge_ops::treat_edges(request),
        model,
        feature_id,
        entry,
        amount,
    )?;
    let step = export_treated_operand(&next_model)?;
    commands::run(
        "timeline.edit",
        &json!({"feature":feature_id,"set":{"step":step}}).to_string(),
    )?;
    Ok(json!({
        "feature_id":feature_id,"updated":true,"kernel":"trivariate","operation":entry,
        "selection":"edge","operand_history":true,"body_status":"native",
        "operand_schema":next_model.field("schema").and_then(KernelJson::text).ok()
    })
    .to_string())
}

fn treatment_outcome_model(
    outcome: solidcraft_trivariate::edge_ops::EdgeTreatmentOutcome,
    previous: &solidcraft_trivariate::json::Json,
    feature_id: u64,
    operation: &str,
    amount: f64,
) -> Result<solidcraft_trivariate::json::Json, PluginError> {
    use solidcraft_trivariate::edge_ops::EdgeTreatmentOutcome;
    match outcome {
        EdgeTreatmentOutcome::Accepted { model, .. } => Ok(model),
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            if &previous_model != previous {
                return Err(bad(
                    "model",
                    "kernel refusal did not preserve the original operand",
                ));
            }
            Err(bad(
                "selection",
                format_treatment_refusal(code, &details, feature_id, operation, amount),
            ))
        }
    }
}

fn export_treated_operand(
    model: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    let step = if embedded_edge_edit::is_operand(model) {
        HostProjection::from_operand(model)
            .and_then(|projection| projection.export_step())
            .map_err(preparation_failure)?
    } else {
        solidcraft_trivariate::step_boundary::export_step(model).map_err(|e| bad("model", e))?
    };
    embed_model_in_step(&step, model)
}

fn resolve_classified_chain(
    model: &solidcraft_trivariate::json::Json,
    shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
    selection: &solidcraft_trivariate::edge_treatment_plan::EdgeSelection,
) -> Result<ClassifiedChain, PluginError> {
    use solidcraft_trivariate::edge_treatment_plan::EdgeReference;
    use solidcraft_trivariate::edge_treatment_plan::EdgeSelection;
    let mut references = Vec::new();
    let mut pending = vec![selection];
    while let Some(item) = pending.pop() {
        match item {
            EdgeSelection::Edge {
                block,
                side,
                loop_edge,
            } => references.push(EdgeReference {
                block: block.clone(),
                side: side.clone(),
                loop_edge: *loop_edge,
            }),
            EdgeSelection::EdgeChain { edges } if !edges.is_empty() => {
                references.extend_from_slice(edges);
            }
            EdgeSelection::Group(items) if !items.is_empty() => pending.extend(items),
            EdgeSelection::Face { .. } | EdgeSelection::Point { .. } => {
                return Err(bad(
                    "selection",
                    "Select an edge on the native body. Face and vertex picks cannot identify a single treatment edge.",
                ));
            }
            _ => {
                return Err(bad(
                    "selection",
                    "The selected design edge chain is empty. Select an edge on the native body.",
                ));
            }
        }
    }
    let mut selected_edges = BTreeSet::new();
    for reference in &references {
        let matches = shell
            .faces
            .iter()
            .filter(|face| face.block == reference.block && face.side == reference.side)
            .filter_map(|face| {
                face.loop_edges
                    .get(reference.loop_edge)
                    .map(|(edge, _)| *edge)
            })
            .collect::<Vec<_>>();
        let [edge] = matches.as_slice() else {
            return Err(bad(
                "selection",
                format!(
                    "selected edge reference ({}, {}, {}) resolves to {} boundary edges",
                    reference.block,
                    reference.side,
                    reference.loop_edge,
                    matches.len()
                ),
            ));
        };
        if !selected_edges.insert(*edge) {
            return Err(bad(
                "selection",
                "selected design edge chain contains a duplicate partition edge",
            ));
        }
    }
    let chains =
        solidcraft_trivariate::edge_ops::request::classify_model(model).map_err(|failure| {
            bad(
                "selection",
                format!(
                    "native edge classification refused ({:?}): {}",
                    failure.code, failure.details.explanation
                ),
            )
        })?;
    classified_chain_match(&chains, &selected_edges).cloned()
}

fn classified_chain_match<'a>(
    chains: &'a [ClassifiedChain],
    selected_edges: &BTreeSet<usize>,
) -> Result<&'a ClassifiedChain, PluginError> {
    let matches = chains
        .iter()
        .filter(|chain| {
            let classified_edges = chain
                .partition_edges
                .iter()
                .copied()
                .collect::<BTreeSet<_>>();
            classified_edges.len() == chain.partition_edges.len()
                && classified_edges == *selected_edges
        })
        .collect::<Vec<_>>();
    if matches.is_empty() {
        return Err(bad(
            "selection",
            "The selection does not cover one complete design edge. Select one edge, or all pieces of that same edge; apply separate design edges individually.",
        ));
    }
    let [chain] = matches.as_slice() else {
        return Err(bad(
            "selection",
            format!(
                "selected partition edges match {} classified design chains; exactly one is required",
                matches.len()
            ),
        ));
    };
    Ok(chain)
}

fn format_treatment_refusal(
    code: solidcraft_trivariate::edge_ops::RefusalCode,
    details: &solidcraft_trivariate::edge_ops::RefusalDetails,
    feature_id: u64,
    operation: &str,
    amount: f64,
) -> String {
    let measured = details
        .measured_quantity
        .as_ref()
        .map_or_else(String::new, |q| {
            let value = format!("{}/{} {}", q.value.numerator, q.value.denominator, q.units);
            let limit = q.limit.map_or_else(String::new, |v| {
                format!(" (limit {}/{})", v.numerator, v.denominator)
            });
            format!("; {} = {value}{limit}", q.name)
        });
    let chains = if details.crease_chains.is_empty() {
        String::new()
    } else {
        format!("; chains: {}", details.crease_chains.join(", "))
    };
    format!(
        "trivariate {operation} refused ({code:?}): {}{measured}{chains} (feature {feature_id}, requested {amount} mm)",
        details.explanation
    )
}

#[derive(Clone)]
struct EdgeRow {
    index: u64,
    name: Option<String>,
    length: f64,
    start: Option<[f64; 3]>,
    end: Option<[f64; 3]>,
    mid: Option<[f64; 3]>,
}

#[derive(Clone)]
struct FaceRow {
    index: u64,
    name: Option<String>,
    point: Option<[f64; 3]>,
    normal: Option<[f64; 3]>,
}

fn bad(field: &str, reason: impl ToString) -> PluginError {
    invalid(field, reason)
}

fn vec3(v: &Value, field: &str) -> Result<[f64; 3], PluginError> {
    let a = v
        .as_array()
        .filter(|a| a.len() == 3)
        .ok_or_else(|| bad(field, "point must be a 3D coordinate"))?;
    let mut p = [0.0; 3];
    for (i, x) in a.iter().enumerate() {
        p[i] = x
            .as_f64()
            .filter(|v| v.is_finite())
            .ok_or_else(|| bad(field, "point coordinates must be finite numbers"))?;
    }
    Ok(p)
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn segment_distance(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ap = [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let den = ab.iter().map(|x| x * x).sum::<f64>();
    let t = if den > 0.0 {
        (ap.iter().zip(ab).map(|(x, y)| x * y).sum::<f64>() / den).clamp(0.0, 1.0)
    } else {
        0.0
    };
    distance(p, [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]])
}

fn one_body(selection: &[Value]) -> Result<String, PluginError> {
    if selection.is_empty() {
        return Err(bad("selection", "select at least one edge or face"));
    }
    let mut owner: Option<&str> = None;
    for item in selection {
        match item.get("type").and_then(Value::as_str) {
            Some("edge" | "face") => {}
            Some("external_sketch_curve" | "sketch_curve") => {
                return Err(bad(
                    "selection",
                    "A sketch curve is selected. Finish editing the sketch, then select an edge of the resulting solid. Hide the sketch if it covers that edge.",
                ));
            }
            Some("body") => {
                return Err(bad("selection", "select edges or faces, not a whole body"));
            }
            _ => return Err(bad("selection", "selection items must be edges or faces")),
        }
        let body = item
            .get("body")
            .and_then(Value::as_str)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| {
                bad(
                    "selection",
                    "each selected edge or face must name its owning body",
                )
            })?;
        if owner.is_some_and(|current| current != body) {
            return Err(bad(
                "selection",
                "select edges or faces from one body at a time",
            ));
        }
        owner = Some(body);
    }
    Ok(owner.expect("nonempty selection").to_string())
}

fn body_exists(body: &str) -> Result<(), PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let found = data
        .get("bodies")
        .and_then(Value::as_array)
        .is_some_and(|rows| {
            rows.iter()
                .any(|row| row.get("body").and_then(Value::as_str) == Some(body))
        });
    if !found {
        return Err(bad(
            "selection",
            format!("body `{body}` is not present in this design"),
        ));
    }
    Ok(())
}

fn edges(body: &str) -> Result<Vec<EdgeRow>, PluginError> {
    let raw = commands::run("model.edges", &json!({"body":body}).to_string())?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let rows = data
        .get("edges")
        .and_then(Value::as_array)
        .ok_or_else(|| bad("selection", "SolidCraft did not return the body's edges"))?;
    rows.iter()
        .map(|e| {
            Ok(EdgeRow {
                index: e.get("index").and_then(Value::as_u64).ok_or_else(|| {
                    bad("selection", "SolidCraft returned an edge without an index")
                })?,
                name: e.get("name").and_then(Value::as_str).map(str::to_string),
                length: e
                    .get("length")
                    .and_then(Value::as_f64)
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| {
                        bad(
                            "selection",
                            "SolidCraft returned an edge with invalid length",
                        )
                    })?,
                start: e
                    .get("start")
                    .filter(|v| !v.is_null())
                    .map(|v| vec3(v, "selection"))
                    .transpose()?,
                end: e
                    .get("end")
                    .filter(|v| !v.is_null())
                    .map(|v| vec3(v, "selection"))
                    .transpose()?,
                mid: e
                    .get("mid")
                    .filter(|v| !v.is_null())
                    .map(|v| vec3(v, "selection"))
                    .transpose()?,
            })
        })
        .collect()
}

fn faces(body: &str) -> Result<Vec<FaceRow>, PluginError> {
    let raw = commands::run("model.faces", &json!({"body":body}).to_string())?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let rows = data
        .get("faces")
        .and_then(Value::as_array)
        .ok_or_else(|| bad("selection", "SolidCraft did not return the body's faces"))?;
    rows.iter()
        .map(|f| {
            Ok(FaceRow {
                index: f.get("index").and_then(Value::as_u64).ok_or_else(|| {
                    bad("selection", "SolidCraft returned a face without an index")
                })?,
                name: f.get("name").and_then(Value::as_str).map(str::to_string),
                point: f
                    .get("point")
                    .filter(|v| !v.is_null())
                    .map(|v| vec3(v, "selection"))
                    .transpose()?,
                normal: f
                    .get("plane_normal")
                    .filter(|v| !v.is_null())
                    .map(|v| vec3(v, "selection"))
                    .transpose()?,
            })
        })
        .collect()
}

fn point_witness(item: &Value) -> Result<[f64; 3], PluginError> {
    vec3(
        item.get("point").ok_or_else(|| {
            bad(
                "selection",
                "each selected edge or face needs a point witness",
            )
        })?,
        "selection",
    )
}

fn verify_face_witness(body: &str, face_name: &str, point: [f64; 3]) -> Result<(), PluginError> {
    let raw = commands::run(
        "inspect.classify_points",
        &json!({"body":body,"face":face_name,"points":[point]}).to_string(),
    )?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let result = data.pointer("/results/0").ok_or_else(|| {
        bad(
            "selection",
            "SolidCraft did not classify the selected face witness",
        )
    })?;
    if result.get("class").and_then(Value::as_str) != Some("on")
        || result.get("face").and_then(Value::as_str) != Some(face_name)
    {
        return Err(bad(
            "selection",
            format!("point witness does not lie on selected face `{face_name}`"),
        ));
    }
    Ok(())
}

fn resolve_edge(
    item: &Value,
    edges: &[EdgeRow],
    faces: &[FaceRow],
    body: &str,
) -> Result<u64, PluginError> {
    let index = item.get("index").and_then(Value::as_u64).ok_or_else(|| {
        bad(
            "selection",
            "each selected edge needs its model.edges index",
        )
    })?;
    let edge = edges.iter().find(|e| e.index == index).ok_or_else(|| {
        bad(
            "selection",
            format!("edge index {index} is not present on `{body}`"),
        )
    })?;
    if let (Some(point), Some(a), Some(b)) = (
        item.get("point")
            .map(|v| vec3(v, "selection"))
            .transpose()?,
        edge.start,
        edge.end,
    ) {
        let chord = distance(a, b);
        let tolerance = (edge.length.max(chord).max(1.0) * 1e-8).max(1e-8);
        // A host edge row may contain chord metrics even for the curved
        // intersection of two blend surfaces. Only distinct transverse
        // supporting planes establish that their intersection is a line.
        let normals: Vec<_> = faces
            .iter()
            .filter(|face| {
                edge.name
                    .as_deref()
                    .zip(face.name.as_deref())
                    .is_some_and(|(edge, face)| edge_has_face(edge, face))
            })
            .filter_map(|f| f.normal)
            .collect();
        let straight = matches!(normals.as_slice(), [n, m] if
            (0..3).any(|i| (n[(i+1)%3]*m[(i+2)%3] - n[(i+2)%3]*m[(i+1)%3]).abs() > f64::EPSILON));
        if straight && segment_distance(point, a, b) > tolerance {
            return Err(bad(
                "selection",
                format!("point witness does not lie on straight edge {index} of `{body}`"),
            ));
        }
    }
    Ok(index)
}

/// A curved edge can have the same XY trace on both ends of a through-cut.
fn verify_incident_planes(
    edge: &EdgeRow,
    point: [f64; 3],
    faces: &[FaceRow],
) -> Result<(), PluginError> {
    let Some(name) = &edge.name else {
        return Ok(());
    };
    let quantum = solidcraft_trivariate::tolerance::QUANTUM;
    let tolerance = quantum.numerator as f64 / quantum.denominator as f64;
    for face in faces {
        let (Some(face_name), Some(origin), Some(normal)) = (&face.name, face.point, face.normal)
        else {
            continue;
        };
        if !edge_has_face(name, face_name) {
            continue;
        }
        let offset: f64 = (0..3).map(|i| (point[i] - origin[i]) * normal[i]).sum();
        if offset.abs() > tolerance {
            return Err(bad(
                "selection",
                format!(
                    "The picked point does not lie on the incident face {face_name} of edge {name}. Select the intended rim again."
                ),
            ));
        }
    }
    Ok(())
}

fn coplanar(a: &FaceRow, b: &FaceRow, tolerance: f64) -> bool {
    let (Some(na), Some(nb), Some(pa), Some(pb)) = (a.normal, b.normal, a.point, b.point) else {
        return false;
    };
    let dot = na.iter().zip(nb).map(|(x, y)| x * y).sum::<f64>();
    if dot < 1.0 - 1e-10 {
        return false;
    }
    let delta = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
    delta.iter().zip(na).map(|(x, n)| x * n).sum::<f64>().abs() <= tolerance
}

fn edge_has_face(name: &str, face: &str) -> bool {
    edge_face_sides(name).contains(&face)
}

fn edge_face_sides(name: &str) -> Vec<&str> {
    let mut depth = 0usize;
    name.split(|ch| match ch {
        '(' => {
            depth += 1;
            false
        }
        ')' => {
            depth = depth.saturating_sub(1);
            false
        }
        '|' => depth == 0,
        _ => false,
    })
    .map(|part| {
        part.rsplit_once('~')
            .filter(|(_, suffix)| !suffix.is_empty() && suffix.bytes().all(|c| c.is_ascii_digit()))
            .map_or(part, |(base, _)| base)
    })
    .collect()
}

type BodyMetrics = solidcraft_trivariate::stock_corner::BodyMetrics;

fn find_named<'a>(value: &'a Value, name: &str) -> Option<&'a Value> {
    if value.get("name").and_then(Value::as_str) == Some(name) {
        return Some(value);
    }
    match value {
        Value::Array(rows) => rows.iter().find_map(|row| find_named(row, name)),
        Value::Object(rows) => rows.values().find_map(|row| find_named(row, name)),
        _ => None,
    }
}

fn body_metrics(body: &str) -> Result<BodyMetrics, PluginError> {
    let raw = commands::run("inspect.measure", &json!({"bodies":[body]}).to_string())?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let row = find_named(&data, body)
        .ok_or_else(|| bad("selection", "SolidCraft did not measure the selected body"))?;
    // Current host releases wrap measurements in `outcome`; accepting both shapes keeps the
    // plugin compatible with the established solidcraft-cli and the embedded host adapter.
    let measured = row.get("outcome").unwrap_or(row);
    let bounds = measured.get("bbox").ok_or_else(|| {
        bad(
            "selection",
            "SolidCraft did not return selected-body bounds",
        )
    })?;
    let min = vec3(
        bounds
            .get("min")
            .ok_or_else(|| bad("selection", "missing bbox minimum"))?,
        "selection",
    )?;
    let max = vec3(
        bounds
            .get("max")
            .ok_or_else(|| bad("selection", "missing bbox maximum"))?,
        "selection",
    )?;
    let volume = measured
        .get("volume_mm3")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or_else(|| bad("selection", "selected body is not a measured closed solid"))?;
    let closed = measured
        .get("closed")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let shells = measured
        .pointer("/kernel/shells")
        .and_then(Value::as_u64)
        .unwrap_or(0) as usize;
    if !closed || shells != 1 || (0..3).any(|i| max[i] <= min[i]) {
        return Err(bad(
            "selection",
            "analytic fillet requires a closed body with finite bounds",
        ));
    }
    Ok(BodyMetrics {
        volume,
        closed,
        shell_count: shells,
        bounds: (min, max),
    })
}

fn local_corner_cut(
    body: &str,
    plan: &solidcraft_trivariate::stock_corner::StockCornerPlan,
    before: BodyMetrics,
    field: &str,
) -> Result<String, PluginError> {
    use solidcraft_trivariate::stock_corner::SketchSegment;
    let sketch_raw = commands::run(
        "sketch.create",
        &json!({
            "name":"SCT Local Corner Treatment",
            "plane":{"origin":plan.origin,"x_dir":plan.x_dir,"y_dir":plan.y_dir}
        })
        .to_string(),
    )?;
    let sketch: Value = serde_json::from_str(&sketch_raw).map_err(|e| bad(field, e))?;
    let sketch_id = sketch
        .get("sketch")
        .and_then(Value::as_u64)
        .ok_or_else(|| bad(field, "host did not return the temporary sketch feature id"))?;
    let built = (|| -> Result<String, PluginError> {
        let mut i = 0;
        while i < plan.profile_segments.len() {
            match &plan.profile_segments[i] {
                SketchSegment::Line { start, end } => {
                    let mut points = vec![*start, *end];
                    i += 1;
                    while let Some(SketchSegment::Line { start, end }) =
                        plan.profile_segments.get(i)
                    {
                        let previous = points.last().copied().expect("at least one point");
                        if previous != *start {
                            return Err(bad(
                                "selection",
                                "core profile has disconnected line segments",
                            ));
                        }
                        points.push(*end);
                        i += 1;
                    }
                    commands::run(
                        "sketch.line",
                        &json!({"points":points,"closed":false}).to_string(),
                    )?;
                }
                SketchSegment::Arc {
                    center,
                    start,
                    end,
                    clockwise,
                } => {
                    commands::run(
                        "sketch.arc.center_point",
                        &json!({"center":center,"start":start,"end":end,"clockwise":clockwise})
                            .to_string(),
                    )?;
                    i += 1;
                }
            }
        }
        commands::run("sketch.finish", "{}")?;
        commands::run("solid.extrude", &json!({"sketch":sketch_id,"distance":plan.tool_length,"direction":"positive","operation":"cut","targets":[body]}).to_string())
    })();
    let reply = match built {
        Ok(reply) => reply,
        Err(error) => {
            let _ = commands::run("timeline.delete", &json!({"feature":sketch_id}).to_string());
            return Err(error);
        }
    };
    let after = match body_metrics(body) {
        Ok(m) => m,
        Err(error) => {
            let _ = commands::run("timeline.delete", &json!({"feature":sketch_id}).to_string());
            return Err(error);
        }
    };
    if let Err(reason) = solidcraft_trivariate::stock_corner::validate_result(before, after, plan) {
        let _ = commands::run("timeline.delete", &json!({"feature":sketch_id}).to_string());
        return Err(bad("selection", reason));
    }
    Ok(reply)
}

fn face_boundary_edges(
    selected: &[Value],
    faces: &[FaceRow],
    edges: &[EdgeRow],
    body: &str,
) -> Result<Vec<u64>, PluginError> {
    let face_by_index: HashMap<u64, &FaceRow> = faces.iter().map(|f| (f.index, f)).collect();
    let name_to_face: HashMap<&str, &FaceRow> = faces
        .iter()
        .filter_map(|f| f.name.as_deref().map(|n| (n, f)))
        .collect();
    let mut group = BTreeSet::<String>::new();
    let mut todo = Vec::new();
    for item in selected {
        let index = item.get("index").and_then(Value::as_u64).ok_or_else(|| {
            bad(
                "selection",
                "each selected face needs its model.faces index",
            )
        })?;
        let face = face_by_index.get(&index).ok_or_else(|| {
            bad(
                "selection",
                format!("face index {index} is not present on `{body}`"),
            )
        })?;
        let name = face.name.as_deref().ok_or_else(|| {
            bad(
                "selection",
                format!("face {index} on `{body}` has no persistent name"),
            )
        })?;
        let p = point_witness(item)?;
        verify_face_witness(body, name, p)?;
        if group.insert(name.to_string()) {
            todo.push(name.to_string());
        }
    }
    let local_scale = edges.iter().map(|e| e.length).fold(0.0, f64::max);
    let tol = (local_scale * 1e-8).max(1e-9);
    while let Some(name) = todo.pop() {
        let Some(face) = name_to_face.get(name.as_str()) else {
            continue;
        };
        for edge in edges {
            let Some(edge_name) = edge.name.as_deref() else {
                continue;
            };
            if !edge_has_face(edge_name, &name) {
                continue;
            }
            // Coplanar faces sharing a named edge represent one selected planar region; omit
            // their internal partition seam from the native fillet/chamfer edge set.
            for other in faces {
                let Some(other_name) = other.name.as_deref() else {
                    continue;
                };
                if other_name != name
                    && edge_has_face(edge_name, other_name)
                    && coplanar(face, other, tol)
                    && group.insert(other_name.to_string())
                {
                    todo.push(other_name.to_string());
                }
            }
        }
    }
    let selected_faces = faces
        .iter()
        .filter(|f| f.name.as_ref().is_some_and(|n| group.contains(n)))
        .count();
    if selected_faces == faces.len() {
        return Err(bad(
            "selection",
            "select a face boundary, not the whole body",
        ));
    }
    let mut result = BTreeSet::new();
    for e in edges {
        let Some(name) = e.name.as_deref() else {
            continue;
        };
        let sides = edge_face_sides(name);
        let in_group = sides.iter().filter(|n| group.contains(**n)).count();
        if sides.len() == 2 && in_group == 1 {
            result.insert(e.index);
        }
    }
    if result.is_empty() {
        return Err(bad(
            "selection",
            "selected face has no resolvable boundary edges",
        ));
    }
    if result.len() == edges.len() {
        return Err(bad(
            "selection",
            "selected faces resolve to the whole body boundary",
        ));
    }
    Ok(result.into_iter().collect())
}

/// Convert host-owned selection and topology records into the geometry core's input.
/// Missing B-Rep witnesses make the local sweep ineligible, so the caller can preserve the
/// host's ordinary feature path.
fn stock_corner_plan(
    body: &str,
    selected_index: u64,
    edges: &[EdgeRow],
    metrics: BodyMetrics,
    amount: f64,
    chamfer: bool,
) -> Result<solidcraft_trivariate::stock_corner::StockCornerPlan, &'static str> {
    use solidcraft_trivariate::stock_corner::{Edge, Face, Input, Treatment, analyze};

    let selected = edges
        .iter()
        .find(|edge| edge.index == selected_index)
        .ok_or("selected edge is absent")?;
    let (Some(start), Some(end), Some(name)) =
        (selected.start, selected.end, selected.name.as_deref())
    else {
        return Err("selected edge lacks its B-Rep endpoints or adjacent face names");
    };
    let sides = edge_face_sides(name);
    if sides.len() != 2 || sides[0] == sides[1] {
        return Err("selected edge does not identify two distinct adjacent faces");
    }
    let face_rows = faces(body).map_err(|_| "could not read adjacent faces")?;
    let host_face = |side: &str| {
        face_rows
            .iter()
            .find(|face| face.name.as_deref() == Some(side))
    };
    let to_face = |face: &FaceRow| -> Result<Face, &'static str> {
        Ok(Face {
            normal: face.normal.ok_or("adjacent face has no plane normal")?,
            point: face.point.ok_or("adjacent face has no plane point")?,
        })
    };
    let adjacent_faces = [
        to_face(host_face(sides[0]).ok_or("first adjacent face is absent")?)?,
        to_face(host_face(sides[1]).ok_or("second adjacent face is absent")?)?,
    ];
    let mut support_trims = Vec::new();
    for edge in edges.iter().filter(|edge| edge.index != selected_index) {
        let Some(edge_name) = edge.name.as_deref() else {
            continue;
        };
        if !sides.iter().any(|side| edge_has_face(edge_name, side)) {
            continue;
        }
        let (Some(start), Some(end)) = (edge.start, edge.end) else {
            return Err("a support trim is missing endpoints");
        };
        support_trims.push(Edge {
            length: edge.length,
            start,
            end,
            mid: edge.mid,
        });
    }
    let input = Input {
        body: metrics,
        selected: Edge {
            length: selected.length,
            start,
            end,
            mid: selected.mid,
        },
        adjacent_faces,
        support_trims,
    };
    let treatment = if chamfer {
        Treatment::EqualDistanceChamfer(amount)
    } else {
        Treatment::Radius(amount)
    };
    analyze(&input, treatment)
}

pub(super) fn apply(entry: &str, params: &Value) -> Result<String, PluginError> {
    let field = if entry == "fillet" {
        "radius_mm"
    } else {
        "distance_mm"
    };
    let amount = params
        .get(field)
        .map(|v| {
            v.as_f64()
                .ok_or_else(|| bad(field, "must be a positive finite number of millimetres"))
        })
        .transpose()?
        .unwrap_or(0.25);
    if !amount.is_finite() || amount <= 0.0 {
        return Err(bad(
            field,
            "must be a positive finite number of millimetres",
        ));
    }
    let selection = params
        .get("selection")
        .and_then(Value::as_array)
        .ok_or_else(|| bad("selection", "expected a nonempty selection array"))?;
    let body = one_body(selection)?;
    body_exists(&body)?;
    let edges = edges(&body)?;
    let (face_items, edge_items): (Vec<_>, Vec<_>) = selection
        .iter()
        .cloned()
        .partition(|item| item["type"] == "face");
    let host_faces = faces(&body)?;
    let mut selected_edges: BTreeSet<_> = edge_items
        .iter()
        .map(|item| resolve_edge(item, &edges, &host_faces, &body))
        .collect::<Result<_, _>>()?;
    let operand = treatment_operand(params, |consent| trivariate_operand(&body, consent))?;
    if let BodyOperand::Native(NativeImport {
        feature_id,
        model,
        projection,
    }) = operand
    {
        if !face_items.is_empty() && !edge_items.is_empty() {
            return Err(bad(
                "selection",
                "A face and an edge are selected together. Clear the selection and pick one edge on the native body.",
            ));
        }
        if let Some(projection) = projection {
            if !face_items.is_empty() {
                return Err(bad(
                    "selection",
                    "A face is selected. Pick a vertical edge or the contact between an existing treatment and its original wall.",
                ));
            }
            let targets = selected_edges
                .iter()
                .map(|&index| projected_edge(&projection, find_edge(&edges, index)?, feature_id))
                .collect::<Result<BTreeSet<_>, _>>()?;
            if targets.len() != 1 {
                return Err(bad(
                    "selection",
                    "Select one vertical design edge at a time. A replacement can use either contact of the current treatment.",
                ));
            }
            let target = targets
                .into_iter()
                .next()
                .expect("one validated design edge");
            return apply_kernel_treatment(feature_id, &model, edge_target(target), entry, amount);
        }
        let geometry =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&model)
                .map_err(|e| bad("model", e))?;
        use solidcraft_trivariate::edge_treatment_plan::EdgeSelection;
        let shell = solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model)
            .map_err(|e| bad("model", e))?;
        let face_owners =
            solidcraft_trivariate::host_face_owners::approved_face_owners(&model, &shell)
                .map_err(|e| bad("model", e))?;
        let approved_groups =
            solidcraft_trivariate::host_planar_faces::design_face_groups(&shell, &face_owners)
                .map_err(|e| bad("model", e))?;
        let origin_z = solidcraft_trivariate::edge_treatment_complex::frame_origin_z_mm(&geometry)
            .map_err(|e| bad("model", e))?;
        let mut local_edges = edges.clone();
        if origin_z != 0 {
            for edge in &mut local_edges {
                for p in [&mut edge.start, &mut edge.end, &mut edge.mid]
                    .into_iter()
                    .flatten()
                {
                    p[2] -= origin_z as f64;
                }
            }
        }
        if face_items.is_empty() && face_owners.iter().all(Option::is_none) {
            // With ungrouped STEP output, host face ordinals index this shell.
            if let Some(perimeter) =
                complete_cap_selection(&model, &shell, &local_edges, &selected_edges, feature_id)?
            {
                return apply_kernel_treatment(feature_id, &model, perimeter, entry, amount);
            }
        }
        let mut targets = Vec::new();
        for index in &selected_edges {
            let edge = local_edges
                .iter()
                .find(|edge| edge.index == *index)
                .ok_or_else(|| {
                    bad(
                        "selection",
                        "selected edge is absent from SolidCraft topology",
                    )
                })?;
            let kernel_edges = kernel_edge_indices(&shell, edge)?;
            for kernel_edge in kernel_edges {
                if approved_groups.iter().any(|group| {
                    let members: BTreeSet<_> = group.member_faces.iter().copied().collect();
                    !group.perimeter_edges.contains(&kernel_edge)
                        && shell
                            .faces
                            .iter()
                            .enumerate()
                            .filter(|(face_index, face)| {
                                members.contains(face_index)
                                    && face
                                        .loop_edges
                                        .iter()
                                        .any(|&(candidate, _)| candidate == kernel_edge)
                            })
                            .count()
                            > 1
                }) {
                    return Err(bad(
                        "selection",
                        "selected edge is an internal partition seam of one design face",
                    ));
                }
            }
            targets.push(kernel_edge_selection(&shell, edge)?);
        }
        for face in &face_items {
            let boundary =
                face_boundary_edges_direct(std::slice::from_ref(face), &host_faces, &edges, &body)?;
            let target = kernel_face_selection(&shell, &face_owners, &boundary, &local_edges)?;
            if !targets.contains(&target) {
                targets.push(target);
            }
        }
        let target = if targets.len() == 1 {
            targets.pop().expect("one resolved target")
        } else {
            EdgeSelection::Group(targets)
        };
        let chain = resolve_classified_chain(&model, &shell, &target)?;
        let target = (chain.adjacent_design_faces, chain.piece_index);
        if chain.class == EdgeClass::V && model.field("solidcraft_operand").is_err() {
            if selected_edges.is_empty() {
                return Err(bad(
                    "selection",
                    "A face is selected. Pick the vertical edge between the two walls to apply the treatment.",
                ));
            }
            let (prepared, _) = embedded_edge_edit::prepare_operand(&model, &Default::default())
                .map_err(preparation_failure)?;
            for &index in &selected_edges {
                let edge = find_edge(&edges, index)?;
                let [first, second] = imported_face_pair(edge, feature_id)?;
                let uses = |face: usize, edge| {
                    shell.faces.get(face).is_some_and(|patch| {
                        patch.loop_edges.iter().any(|&(index, _)| index == edge)
                    })
                };
                exact_import_edge(
                    &shell,
                    find_edge(&local_edges, index)?,
                    chain
                        .partition_edges
                        .iter()
                        .copied()
                        .filter(|&edge| uses(first, edge) && uses(second, edge)),
                )?;
            }
            return apply_kernel_treatment(
                feature_id,
                &prepared,
                edge_target(target),
                entry,
                amount,
            );
        }
        return apply_kernel_treatment(feature_id, &model, edge_target(target), entry, amount);
    }
    if !face_items.is_empty() {
        selected_edges.extend(face_boundary_edges(
            &face_items,
            &host_faces,
            &edges,
            &body,
        )?);
    }
    if !edge_items.is_empty() {
        for item in &edge_items {
            let index = resolve_edge(item, &edges, &host_faces, &body)?;
            let edge = find_edge(&edges, index)?;
            let point = point_witness(item)?;
            verify_incident_planes(edge, point, &host_faces)?;
        }
    }
    let commands_edges: Vec<Value> = selected_edges
        .iter()
        .map(|index| json!({"body":body,"index":index}))
        .collect();
    let command = if entry == "fillet" {
        "solid.fillet"
    } else {
        "solid.chamfer"
    };
    let tangent_chain = params
        .get("tangent_chain")
        .and_then(Value::as_bool)
        .unwrap_or(solidcraft_trivariate::stock_corner::DEFAULT_TANGENT_CHAIN);
    let mut args = json!({"body":body,"edges":commands_edges,"tangent_chain":tangent_chain});
    if entry == "fillet" {
        args["radius"] = json!(amount);
        args["fit"] = json!("exact");
    } else {
        args["distance"] = json!(amount);
    }
    if matches!(operand, BodyOperand::HostTreatment) {
        let reply = commands::run(command, &args.to_string())?;
        let mut result: Value = serde_json::from_str(&reply).unwrap_or(Value::String(reply));
        if !result.is_object() {
            result = json!({"result": result});
        }
        result["body_status"] = json!("host only");
        result["kernel"] = json!("solidcraft");
        return Ok(result.to_string());
    }
    if selected_edges.len() == 1
        && selection.len() == 1
        && selection[0].get("type").and_then(Value::as_str) == Some("edge")
    {
        // The core analyzes the actual adjacent planes and emits the local section. Use the
        // swept profile only when those planes contain a nearby trim; regular cases continue
        // through the host's native edge operation.
        if let Ok(before) = body_metrics(&body) {
            if let Ok(plan) = stock_corner_plan(
                &body,
                *selected_edges.first().expect("one selected edge"),
                &edges,
                before,
                amount,
                entry == "chamfer",
            ) {
                if plan.nearby_support_trim {
                    return local_corner_cut(&body, &plan, before, field);
                }
            }
        }
    }
    commands::run(command, &args.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_explicit_host_choice_overrides_a_single_native_import() {
        let native = |_: bool| {
            Ok(BodyOperand::Native(NativeImport {
                feature_id: 1,
                model: KernelJson::Null,
                projection: None,
            }))
        };
        for params in [
            json!({}),
            json!({"use_solidcraft":false}),
            json!({"allow_host_blend":true}),
        ] {
            assert!(matches!(
                treatment_operand(&params, native),
                Ok(BodyOperand::Native(_))
            ));
        }
        assert!(matches!(
            treatment_operand(&json!({"use_solidcraft":true}), native),
            Ok(BodyOperand::HostTreatment)
        ));
    }

    #[test]
    fn host_blends_on_derived_imports_require_explicit_consent() {
        assert!(matches!(
            mixed_body_route(true, false),
            Err(PluginError::InvalidInput(e)) if e.reason.contains("enable") && e.reason.contains("host only")
        ));
        assert!(matches!(
            mixed_body_route(true, true),
            Ok(BodyOperand::HostTreatment)
        ));
        for consent in [false, true] {
            assert!(matches!(
                mixed_body_route(false, consent),
                Ok(BodyOperand::Host)
            ));
        }
        let sketch_pick = json!({"type": "external_sketch_curve", "sketch": 2, "id": "s1"});
        assert!(matches!(
            one_body(&[sketch_pick]),
            Err(PluginError::InvalidInput(e)) if e.reason.contains("edge of the resulting solid")
        ));
    }

    #[test]
    fn only_a_current_host_blend_tip_keeps_the_body_on_the_host_path() {
        let timeline = json!({"script":{"commands":[
            {"params":{"feature":{"id":4,"type":"fillet","suppressed":false}}},
            {"params":{"feature":{"id":5,"type":"chamfer","suppressed":true}}},
            {"params":{"feature":{"id":6,"type":"combine","suppressed":false}}}
        ]}});
        assert!(host_blend_tip(&[json!({"id":4})], &timeline));
        for id in [5, 6, 12] {
            assert!(!host_blend_tip(
                &[json!({"id":4}), json!({"id":id})],
                &timeline
            ));
        }
    }

    fn lineaged_prism() -> solidcraft_trivariate::json::Json {
        let recipe = solidcraft_trivariate::json::parse(
            r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[20,0],[20,12],[0,12]],"entity_ids":["a","b","c","d"]},"operations":[],"height_mm":6}"#,
        )
        .unwrap();
        solidcraft_trivariate::interchange::build(&recipe).unwrap()
    }

    #[test]
    fn split_outer_loop_selection_excludes_the_through_hole() {
        use solidcraft_trivariate::edge_ops::{SelectionTarget, request::design_face_name};
        use solidcraft_trivariate::face_profile_extrusion::{
            FaceProfileExtrusion, apply_treated_stock_cut,
        };
        let profile = FaceProfileExtrusion {
            spans: [
                [[6., 6.], [6., 8.], [9., 9.], [11., 9.]],
                [[11., 9.], [14., 9.], [15., 5.], [12., 4.]],
                [[12., 4.], [10., 3.], [6., 4.], [6., 6.]],
            ]
            .into_iter()
            .map(|s| s.map(|[x, y]| [x, y, 1.]).to_vec())
            .collect(),
            bounds: [[0., 20.], [0., 12.]],
            thickness: 6.,
            depth: 8.,
            operation: "cut".into(),
            frame: [[0., 0., 6.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            tolerance: 1e-6,
        };
        use solidcraft_trivariate::edge_ops::*;
        let EdgeTreatmentOutcome::Accepted { model: rounded, .. } =
            treat_edges(EdgeTreatmentRequest {
                operand: lineaged_prism(),
                selection: EdgeTreatmentSelection {
                    target: SelectionTarget::Face {
                        design_face: design_face_name("stock-op", "cap_end", None),
                    },
                    include_tangent_chain: None,
                },
                operation: EdgeOperation::Fillet {
                    radius_mm: RationalMeasure {
                        numerator: 1,
                        denominator: 2,
                    },
                },
                regularity: RegularityMode::Geometric,
                approximation_override_mm: None,
            })
        else {
            panic!("source cap fillet was refused")
        };
        let model =
            apply_treated_stock_cut(&rounded, &profile, "hole", &vec!["spline".into(); 3]).unwrap();
        let faces = model.field("design_faces").unwrap().items().unwrap();
        let shell =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model).unwrap();
        let mut rows = vec![];
        let mut exterior = BTreeSet::new();
        let mut inner = BTreeSet::new();
        for (i, native) in shell.edges.iter().enumerate() {
            let adjacent = shell
                .faces
                .iter()
                .enumerate()
                .filter(|(_, f)| f.loop_edges.iter().any(|(e, _)| *e == i))
                .collect::<Vec<_>>();
            let role = |idx: usize| {
                let f = adjacent[idx].1;
                faces
                    .iter()
                    .find(|r| {
                        r.field("block").and_then(KernelJson::text) == Ok(&f.block)
                            && r.field("side").and_then(KernelJson::text) == Ok(&f.side)
                    })
                    .unwrap()
                    .field("lineage")
                    .unwrap()
                    .field("role")
                    .unwrap()
                    .text()
                    .unwrap()
            };
            let roles = [role(0), role(1)];
            if !roles.contains(&"cap_start") {
                continue;
            }
            if roles.contains(&"lateral") {
                exterior.insert(i as u64);
            } else if roles.contains(&"through_wall") {
                inner.insert(i as u64);
            } else {
                continue;
            }
            rows.push(EdgeRow {
                index: i as u64,
                name: Some(format!(
                    "F1:face:{}|F1:face:{}",
                    adjacent[0].0, adjacent[1].0
                )),
                start: Some(homogeneous_point(native.controls[0]).unwrap()),
                end: Some(homogeneous_point(*native.controls.last().unwrap()).unwrap()),
                mid: Some(curve_point(&native.controls, 0.5).unwrap()),
                length: 0.,
            });
        }
        assert!(exterior.len() > 4);
        assert!(inner.len() >= 4);
        assert_eq!(
            complete_cap_selection(&model, &shell, &rows, &exterior, 1).unwrap(),
            Some(SelectionTarget::OuterCapEdges {
                design_face: design_face_name("stock-op", "cap_start", None),
                lateral_faces: ["a", "b", "c", "d"].map(|s| design_face_name(
                    "stock-op",
                    "lateral",
                    Some(s)
                )),
            })
        );
        let mixed = exterior.union(&inner).copied().collect();
        assert_eq!(
            complete_cap_selection(&model, &shell, &rows, &mixed, 1).unwrap(),
            None
        );
        let first = *exterior.first().unwrap();
        rows.iter_mut().find(|r| r.index == first).unwrap().mid = Some([0.; 3]);
        assert!(complete_cap_selection(&model, &shell, &rows, &exterior, 1).is_err());
    }

    #[test]
    fn four_verified_perimeter_handles_resolve_the_same_cap() {
        use solidcraft_trivariate::edge_ops::*;
        let model = lineaged_prism();
        let top = request::design_face_name("stock-op", "cap_end", None);
        let req = EdgeTreatmentRequest {
            operand: model.clone(),
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Face { design_face: top },
                include_tangent_chain: None,
            },
            operation: EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 1,
                    denominator: 1,
                },
            },
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        };
        let EdgeTreatmentOutcome::Accepted { model: treated, .. } = treat_edges(req) else {
            panic!("source cap fillet was refused");
        };
        for (model, side, role) in [(model, "w1", "cap_end"), (treated, "w0", "cap_start")] {
            let shell =
                solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model)
                    .unwrap();
            let cap = shell.faces.iter().find(|f| f.side == side).unwrap();
            let mut rows = Vec::new();
            for &(edge, _) in &cap.loop_edges {
                let adjacent = shell
                    .faces
                    .iter()
                    .enumerate()
                    .filter(|(_, f)| f.loop_edges.iter().any(|(i, _)| *i == edge))
                    .map(|(i, _)| format!("F1:face:{i}"))
                    .collect::<Vec<_>>()
                    .join("|");
                let controls = &shell.edges[edge].controls;
                let row = EdgeRow {
                    index: rows.len() as u64,
                    name: Some(adjacent),
                    start: Some(homogeneous_point(controls[0]).unwrap()),
                    end: Some(homogeneous_point(*controls.last().unwrap()).unwrap()),
                    mid: Some(curve_point(controls, 0.5).unwrap()),
                    length: 0.0,
                };
                rows.push(row);
            }
            let picks = rows.iter().map(|r| r.index).collect();
            let expected = solidcraft_trivariate::edge_ops::SelectionTarget::Face {
                design_face: solidcraft_trivariate::edge_ops::request::design_face_name(
                    "stock-op", role, None,
                ),
            };
            assert_eq!(
                complete_cap_selection(&model, &shell, &rows, &picks, 1).unwrap(),
                Some(expected)
            );
            rows[0].mid = rows[1].mid;
            assert!(complete_cap_selection(&model, &shell, &rows, &picks, 1).is_err());
        }
    }

    fn references_for_edges(
        shell: &solidcraft_trivariate::boundary_shell::BoundaryShell,
        indices: &[usize],
    ) -> Vec<solidcraft_trivariate::edge_treatment_plan::EdgeReference> {
        indices
            .iter()
            .map(|&edge| {
                shell
                    .faces
                    .iter()
                    .find_map(|face| {
                        face.loop_edges
                            .iter()
                            .position(|(candidate, _)| *candidate == edge)
                            .map(|loop_edge| {
                                solidcraft_trivariate::edge_treatment_plan::EdgeReference {
                                    block: face.block.clone(),
                                    side: face.side.clone(),
                                    loop_edge,
                                }
                            })
                    })
                    .unwrap()
            })
            .collect()
    }

    #[test]
    fn selected_partition_references_resolve_only_to_their_exact_classified_chain() {
        let model = lineaged_prism();
        let shell =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model).unwrap();
        let chain = solidcraft_trivariate::edge_ops::request::classify_model(&model)
            .unwrap()
            .into_iter()
            .next()
            .unwrap();
        let selection = solidcraft_trivariate::edge_treatment_plan::EdgeSelection::EdgeChain {
            edges: references_for_edges(&shell, &chain.partition_edges),
        };
        assert_eq!(
            resolve_classified_chain(&model, &shell, &selection).unwrap(),
            chain
        );
    }

    #[test]
    fn grouped_picks_must_cover_the_same_complete_design_edge() {
        use solidcraft_trivariate::edge_treatment_plan::EdgeSelection;
        let recipe = solidcraft_trivariate::json::parse(include_str!(
            "../../../tests/references/embedded_perforated_plate.recipe.json"
        ))
        .unwrap();
        let model = solidcraft_trivariate::interchange::build(&recipe).unwrap();
        let shell =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model).unwrap();
        let chains = solidcraft_trivariate::edge_ops::request::classify_model(&model).unwrap();
        let chain = chains
            .iter()
            .find(|chain| chain.partition_edges.len() > 1)
            .unwrap();
        let mut picks = references_for_edges(&shell, &chain.partition_edges)
            .into_iter()
            .map(|reference| EdgeSelection::EdgeChain {
                edges: vec![reference],
            })
            .collect::<Vec<_>>();
        let group = |picks: &[EdgeSelection]| EdgeSelection::Group(picks.to_vec());
        assert_eq!(
            resolve_classified_chain(&model, &shell, &group(&picks)).unwrap(),
            *chain
        );
        let other = chains.iter().find(|candidate| *candidate != chain).unwrap();
        picks.push(EdgeSelection::EdgeChain {
            edges: references_for_edges(&shell, &other.partition_edges),
        });
        let error = resolve_classified_chain(&model, &shell, &group(&picks)).unwrap_err();
        assert!(error.to_string().contains("one complete design edge"));
    }

    #[test]
    fn one_partition_edge_can_be_selected_as_a_single_edge_reference() {
        use solidcraft_trivariate::edge_treatment_plan::EdgeSelection;
        let model = lineaged_prism();
        let shell =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model).unwrap();
        let chain = solidcraft_trivariate::edge_ops::request::classify_model(&model)
            .unwrap()
            .into_iter()
            .find(|chain| chain.partition_edges.len() == 1)
            .expect("the generated prism has single-segment design chains");
        let reference = references_for_edges(&shell, &chain.partition_edges).remove(0);
        let selection = EdgeSelection::Edge {
            block: reference.block,
            side: reference.side,
            loop_edge: reference.loop_edge,
        };
        assert_eq!(
            resolve_classified_chain(&model, &shell, &selection).unwrap(),
            chain
        );
    }

    #[test]
    fn exact_import_handles_are_scoped_to_the_selected_feature() {
        let edge = |name: &str| EdgeRow {
            index: 0,
            name: Some(name.into()),
            length: 1.0,
            start: None,
            end: None,
            mid: None,
        };
        assert_eq!(
            imported_face_pair(&edge("F7:face:2|F7:face:3~1"), 7).unwrap(),
            [2, 3]
        );
        assert!(imported_face_pair(&edge("F7:face:2|F8:face:3"), 7).is_err());
        assert!(imported_face_pair(&edge("F7:face:2|F7:face:2"), 7).is_err());
        assert!(imported_face_pair(&edge("left|right"), 7).is_err());
    }

    #[test]
    fn ambiguous_classified_chain_match_is_refused() {
        let model = lineaged_prism();
        let chain = solidcraft_trivariate::edge_ops::request::classify_model(&model)
            .unwrap()
            .into_iter()
            .next()
            .unwrap();
        let selected = chain.partition_edges.iter().copied().collect();
        let error = classified_chain_match(&[chain.clone(), chain], &selected)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("match 2 classified design chains"),
            "{error}"
        );
    }

    #[test]
    fn typed_kernel_refusal_does_not_produce_a_publishable_model() {
        use solidcraft_trivariate::edge_ops::{EdgeTreatmentOutcome, RefusalCode, RefusalDetails};
        let previous = lineaged_prism();
        let result = treatment_outcome_model(
            EdgeTreatmentOutcome::Refused {
                code: RefusalCode::SectionPlannerRefused,
                details: RefusalDetails {
                    crease_chains: vec!["edge-chain".into()],
                    measured_quantity: None,
                    explanation: "volume construction is not qualified".into(),
                },
                previous_model: previous.clone(),
            },
            &previous,
            9,
            "fillet",
            0.25,
        );
        let error = result.unwrap_err().to_string();
        assert!(error.contains("SectionPlannerRefused"), "{error}");
        assert!(
            error.contains("volume construction is not qualified"),
            "{error}"
        );
        assert!(error.contains("feature 9"), "{error}");
    }

    #[test]
    fn accepted_kernel_model_exports_with_embedded_operand() {
        use solidcraft_trivariate::edge_ops::{ConstructionReport, EdgeTreatmentOutcome};
        let model = lineaged_prism();
        let outcome = treatment_outcome_model(
            EdgeTreatmentOutcome::Accepted {
                model: model.clone(),
                report: ConstructionReport::default(),
            },
            &model,
            9,
            "chamfer",
            0.25,
        )
        .unwrap();
        let step = export_treated_operand(&outcome).unwrap();
        assert!(step.contains(MODEL_MARKER));
        assert!(step.contains("DATA;"));
        assert!(step_embedded_model(&step).unwrap().unwrap() == model);
    }

    #[test]
    fn empty_groups_and_duplicate_partition_selections_are_refused() {
        use solidcraft_trivariate::edge_treatment_plan::{EdgeReference, EdgeSelection};
        let model = lineaged_prism();
        let shell =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_shell(&model).unwrap();
        let group = EdgeSelection::Group(vec![EdgeSelection::EdgeChain { edges: Vec::new() }]);
        assert!(
            resolve_classified_chain(&model, &shell, &group)
                .unwrap_err()
                .to_string()
                .contains("design edge chain is empty")
        );

        let reference = EdgeReference {
            block: shell.faces[0].block.clone(),
            side: shell.faces[0].side.clone(),
            loop_edge: 0,
        };
        let duplicate = EdgeSelection::EdgeChain {
            edges: vec![reference.clone(), reference],
        };
        assert!(
            resolve_classified_chain(&model, &shell, &duplicate)
                .unwrap_err()
                .to_string()
                .contains("duplicate partition edge")
        );
    }

    #[test]
    fn real_matched_bracket_edges_resolve_to_unique_design_chains() {
        let source = include_str!("../tests/fixtures/ribbon-matched-edges.json");
        let rows: Value = serde_json::from_str(source).unwrap();
        let edges: Vec<EdgeRow> = rows[0]["edges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| EdgeRow {
                index: e["index"].as_u64().unwrap(),
                name: e["name"].as_str().map(str::to_string),
                length: e["length"].as_f64().unwrap(),
                start: Some(vec3(&e["start"], "test").unwrap()),
                end: Some(vec3(&e["end"], "test").unwrap()),
                mid: Some(vec3(&e["mid"], "test").unwrap()),
            })
            .collect();
        let model_source = include_str!("../../../tests/references/filleted-bracket.model.json");
        let model = solidcraft_trivariate::json::parse(model_source).unwrap();
        let shell = solidcraft_trivariate::boundary_shell::boundary_shell(&model).unwrap();
        assert_eq!(edges.len(), 212);
        let mut mapped = 0;
        let mut curved = 0;
        let mut failures = Vec::new();
        for edge in edges {
            if let (Some(a), Some(b)) = (edge.start, edge.end) {
                if edge.length - distance(a, b) > 1e-5 {
                    curved += 1;
                }
            }
            match kernel_edge_indices(&shell, &edge) {
                Ok(chain) if !chain.is_empty() => mapped += 1,
                Ok(_) => failures.push((edge.index, "empty chain".to_string())),
                Err(error) => failures.push((edge.index, error.to_string())),
            }
        }
        assert_eq!(curved, 24);
        assert_eq!(mapped, 212, "unmapped host edges: {failures:?}");
        assert!(failures.is_empty());
    }

    #[test]
    fn tessellated_edge_matching_rejects_duplicate_design_candidates_with_host_index() {
        let source = include_str!("../tests/fixtures/ribbon-matched-edges.json");
        let rows: Value = serde_json::from_str(source).unwrap();
        let row = rows[0]["edges"]
            .as_array()
            .unwrap()
            .iter()
            .find(|e| e["index"] == 152)
            .unwrap();
        let selected = EdgeRow {
            index: 152,
            name: row["name"].as_str().map(str::to_string),
            length: row["length"].as_f64().unwrap(),
            start: Some(vec3(&row["start"], "test").unwrap()),
            end: Some(vec3(&row["end"], "test").unwrap()),
            mid: Some(vec3(&row["mid"], "test").unwrap()),
        };
        let model_source = include_str!("../../../tests/references/filleted-bracket.model.json");
        let model = solidcraft_trivariate::json::parse(model_source).unwrap();
        let mut shell = solidcraft_trivariate::boundary_shell::boundary_shell(&model).unwrap();
        let design_edge = kernel_edge_indices(&shell, &selected).unwrap()[0];
        let candidate = &shell.edges[design_edge];
        shell
            .edges
            .push(solidcraft_trivariate::boundary_shell::ShellEdge {
                vertices: candidate.vertices,
                controls: candidate.controls.clone(),
            });
        let error = kernel_edge_indices(&shell, &selected)
            .unwrap_err()
            .to_string();
        assert!(error.contains("edge 152"), "{error}");
        assert!(error.contains("2 design edges"), "{error}");
    }

    #[test]
    fn host_edge_spanning_three_design_segments_resolves_as_one_chain() {
        let source = include_str!("../../../tests/references/filleted-bracket.model.json");
        let model = solidcraft_trivariate::json::parse(source).unwrap();
        let shell = solidcraft_trivariate::boundary_shell::boundary_shell(&model).unwrap();
        let selected = EdgeRow {
            index: 1,
            name: None,
            length: 40.0,
            start: Some([14.0, 0.0, 0.0]),
            end: Some([14.0, 0.0, 40.0]),
            mid: Some([14.0, 0.0, 20.0]),
        };
        let indices = kernel_edge_indices(&shell, &selected).unwrap();
        assert_eq!(indices.len(), 3);
        let lengths: f64 = indices
            .iter()
            .map(|&index| {
                let edge = &shell.edges[index];
                let a = homogeneous_point(*edge.controls.first().unwrap()).unwrap();
                let b = homogeneous_point(*edge.controls.last().unwrap()).unwrap();
                distance(a, b)
            })
            .sum();
        assert!((lengths - selected.length).abs() < 1e-10);
        let selection = kernel_edge_selection(&shell, &selected).unwrap();
        let solidcraft_trivariate::edge_treatment_plan::EdgeSelection::EdgeChain { edges } =
            selection
        else {
            panic!("host edge spanning kernel segments must preserve its full chain")
        };
        assert_eq!(edges.len(), 3);
        let selection = solidcraft_trivariate::edge_treatment_plan::EdgeSelection::EdgeChain {
            edges: edges.clone(),
        };
        let plan =
            solidcraft_trivariate::edge_selection::resolve_model_selection(&model, selection)
                .unwrap();
        assert_eq!(plan.edges.len(), 3);
    }

    #[test]
    fn host_edge_spanning_curved_design_spans_uses_length_and_midpoint_witnesses() {
        let source = include_str!("../../../tests/references/filleted-bracket.model.json");
        let model = solidcraft_trivariate::json::parse(source).unwrap();
        let shell = solidcraft_trivariate::boundary_shell::boundary_shell(&model).unwrap();
        let mut resolved = false;
        'pairs: for (i, first) in shell.edges.iter().enumerate() {
            if first.controls.len() <= 2 {
                continue;
            }
            for (j, second) in shell.edges.iter().enumerate().skip(i + 1) {
                if second.controls.len() <= 2 {
                    continue;
                }
                let Some(shared) = first
                    .vertices
                    .iter()
                    .find(|&&vertex| second.vertices.contains(&vertex))
                    .copied()
                else {
                    continue;
                };
                let start_vertex = first.vertices[usize::from(first.vertices[0] == shared)];
                let end_vertex = second.vertices[usize::from(second.vertices[0] == shared)];
                if start_vertex == end_vertex {
                    continue;
                }
                let Some(start) = shell_vertex_point(shell.vertices[start_vertex]) else {
                    continue;
                };
                let Some(end) = shell_vertex_point(shell.vertices[end_vertex]) else {
                    continue;
                };
                let Ok(mid) = curve_point(&first.controls, 0.5) else {
                    continue;
                };
                let selected = EdgeRow {
                    index: u64::MAX,
                    name: None,
                    length: curve_length(&first.controls).unwrap()
                        + curve_length(&second.controls).unwrap(),
                    start: Some(start),
                    end: Some(end),
                    mid: Some(mid),
                };
                if kernel_edge_indices(&shell, &selected).is_ok_and(|indices| indices == vec![i, j])
                {
                    resolved = true;
                    break 'pairs;
                }
            }
        }
        assert!(resolved, "expected a unique two-span rational edge chain");
    }

    #[test]
    fn rejects_empty_body_mixed_owner_and_malformed_selections() {
        assert!(
            one_body(&[])
                .unwrap_err()
                .to_string()
                .contains("select at least one")
        );
        let whole = json!([{"type":"body","body":"B"}]);
        assert!(
            one_body(whole.as_array().unwrap())
                .unwrap_err()
                .to_string()
                .contains("not a whole body")
        );
        let mixed = json!([{"type":"edge","body":"A"},{"type":"face","body":"B"}]);
        assert!(
            one_body(mixed.as_array().unwrap())
                .unwrap_err()
                .to_string()
                .contains("one body")
        );
    }
    #[test]
    fn point_witness_must_match_sparse_edge_index() {
        let edges = [EdgeRow {
            index: 115,
            name: Some("A|B".into()),
            length: 2.0,
            start: Some([0.0, 0.0, 0.0]),
            end: Some([2.0, 0.0, 0.0]),
            mid: Some([1.0, 0.0, 0.0]),
        }];
        let item = json!({"type":"edge","body":"B","index":115,"point":[0.5,0.0,0.0]});
        let faces = [("A", [1., 0., 0.]), ("B", [0., 1., 0.])].map(|(name, normal)| FaceRow {
            index: 0,
            name: Some(name.into()),
            point: None,
            normal: Some(normal),
        });
        assert_eq!(resolve_edge(&item, &edges, &faces, "B").unwrap(), 115);
        let bad = json!({"type":"edge","body":"B","index":115,"point":[0.5,2.0,0.0]});
        assert!(resolve_edge(&bad, &edges, &faces, "B").is_err());
    }

    #[test]
    fn curved_blend_intersection_accepts_pick_off_its_reported_chord() {
        let edges = [EdgeRow {
            index: 1,
            name: Some("blend(A|B)|blend(B|C)".into()),
            length: 2.,
            start: Some([0., 0., 0.]),
            mid: Some([1., 0., 0.]),
            end: Some([2., 0., 0.]),
        }];
        let faces = ["blend(A|B)", "blend(B|C)"].map(|name| FaceRow {
            index: 0,
            name: Some(name.into()),
            normal: None,
            point: None,
        });
        let pick = json!({"index":1, "point":[1.,0.1,0.]});
        assert_eq!(resolve_edge(&pick, &edges, &faces, "B").unwrap(), 1);
    }

    #[test]
    fn face_pair_names_keep_duplicate_sides_and_numbered_pieces() {
        assert_eq!(
            edge_face_sides("F3:blend(A|B)|F4:blend(C|D)~2"),
            vec!["F3:blend(A|B)", "F4:blend(C|D)"]
        );
        assert_eq!(edge_face_sides("F1|F2~12"), vec!["F1", "F2"]);
        assert_eq!(edge_face_sides("F1|F1"), vec!["F1", "F1"]);
        assert!(coplanar(
            &FaceRow {
                index: 0,
                name: None,
                point: Some([0.0, 0.0, 0.0]),
                normal: Some([0.0, 0.0, 1.0])
            },
            &FaceRow {
                index: 1,
                name: None,
                point: Some([10000.0, 0.0, 0.0]),
                normal: Some([0.0, 0.0, 1.0])
            },
            1e-8
        ));
        assert!(!coplanar(
            &FaceRow {
                index: 0,
                name: None,
                point: Some([0.0, 0.0, 0.0]),
                normal: Some([0.0, 0.0, 1.0])
            },
            &FaceRow {
                index: 1,
                name: None,
                point: Some([0.0, 0.0, 1e-5]),
                normal: Some([0.0, 0.0, -1.0])
            },
            1e-8
        ));
    }

    #[test]
    fn embedded_operand_survives_step_roundtrip_and_is_inside_data_independent_history() {
        let step =
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=THING();\nENDSEC;\nEND-ISO-10303-21;\n";
        let model =
            solidcraft_trivariate::json::parse(r#"{"schema":"test","value":[1,2,3]}"#).unwrap();
        let stored = embed_model_in_step(step, &model).unwrap();
        assert_eq!(step_data(&stored), step_data(step));
        assert_eq!(step_embedded_model(&stored).unwrap(), Some(model));
    }

    #[test]
    fn invalid_embedded_operand_is_rejected() {
        let step = "HEADER;\n/* SOLIDCRAFT_TRIVARIATE_MODEL_V1_PART:1/1:0g */\nDATA;\n";
        assert!(step_embedded_model(step).is_err());
    }

    #[test]
    fn embedded_operand_uses_bounded_independent_step_comments() {
        let step =
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=THING();\nENDSEC;\nEND-ISO-10303-21;\n";
        let large = format!("{{\"payload\":\"{}\"}}", "x".repeat(2048));
        let model = solidcraft_trivariate::json::parse(&large).unwrap();
        let stored = embed_model_in_step(step, &model).unwrap();
        let comments: Vec<_> = stored
            .match_indices(MODEL_MARKER)
            .map(|(start, _)| {
                let end = stored[start..].find(" */").unwrap() + start + 3;
                &stored[start..end]
            })
            .collect();
        assert!(comments.len() > 1);
        assert!(comments.iter().all(|comment| comment.len() <= 900));
        assert_eq!(step_data(&stored), step_data(step));
        assert_eq!(step_embedded_model(&stored).unwrap(), Some(model));
    }
}
