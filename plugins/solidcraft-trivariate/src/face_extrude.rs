//! Resolve a real face attachment, construct the extrusion in its local frame,
//! and commit the result in the host's single plugin transaction.
use super::*;
use solidcraft_trivariate::face_profile_extrusion::{self, FaceProfileExtrusion};

type V = [f64; 3];
type Frame = [V; 4];
const PROFILE_QUANTUM_MM: f64 = solidcraft_trivariate::tolerance::QUANTUM.numerator as f64
    / solidcraft_trivariate::tolerance::QUANTUM.denominator as f64;

fn cmd(name: &str, args: Value) -> Result<Value, PluginError> {
    let reply = commands::run(name, &args.to_string())?;
    let result: Value = serde_json::from_str(&reply).map_err(|e| invalid(name, e))?;
    if let Some(err) = result.get("error").filter(|err| !err.is_null()) {
        return Err(invalid(name, err));
    }
    Ok(result)
}

fn xyz(v: &Value) -> Result<V, PluginError> {
    serde_json::from_value(v.clone())
        .map_err(|_| invalid("plane", "missing sketch-frame coordinates"))
}
fn dot(a: V, b: V) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn minus(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}

fn checked_frame(o: V, x: V, y: V) -> Result<Frame, PluginError> {
    if (dot(x, x) - 1.).abs() > 1e-9 || (dot(y, y) - 1.).abs() > 1e-9 || dot(x, y).abs() > 1e-9 {
        return Err(invalid("plane", "sketch frame is not orthonormal"));
    }
    Ok([o, x, y, cross(x, y)])
}

// SolidCraft 0.52 stores flipped and offset planes as wrappers around a base
// plane. Resolve the authored reference; never guess support from nearby geometry.
fn resolve_plane(plane: &Value, depth: usize) -> Result<(Frame, bool), PluginError> {
    if depth > 8 {
        return Err(invalid("plane", "plane reference nesting is too deep"));
    }
    match plane["type"].as_str() {
        Some("face") => {
            let p = &plane["plane"];
            let f = checked_frame(xyz(&p["origin"])?, xyz(&p["x_dir"])?, xyz(&p["y_dir"])?)?;
            Ok((f, true))
        }
        Some("origin") => {
            let (x, y) = match plane["name"].as_str() {
                Some("XY") => ([1., 0., 0.], [0., 1., 0.]),
                Some("XZ") => ([1., 0., 0.], [0., 0., -1.]),
                Some("YZ") => ([0., 1., 0.], [0., 0., 1.]),
                _ => return Err(invalid("plane", "unknown origin plane")),
            };
            Ok((checked_frame([0.; 3], x, y)?, false))
        }
        Some("custom") => {
            let p = &plane["plane"];
            let f = checked_frame(xyz(&p["origin"])?, xyz(&p["x_dir"])?, xyz(&p["y_dir"])?)?;
            Ok((f, false))
        }
        Some("flipped") => {
            let (mut f, attached) = resolve_plane(&plane["base"], depth + 1)?;
            f[2] = f[2].map(|v| -v);
            f[3] = f[3].map(|v| -v);
            Ok((f, attached))
        }
        Some("offset") => {
            let (mut f, attached) = resolve_plane(&plane["base"], depth + 1)?;
            let distance = plane["distance"]
                .as_str()
                .and_then(|s| s.parse::<f64>().ok())
                .or_else(|| plane["distance"].as_f64())
                .filter(|d| d.is_finite())
                .ok_or_else(|| invalid("plane", "offset plane has no finite distance"))?;
            for i in 0..3 {
                f[0][i] += distance * f[3][i];
            }
            Ok((f, attached))
        }
        _ => Err(invalid(
            "plane",
            "select an origin plane or an attached planar face",
        )),
    }
}

fn face_reference(plane: &Value, depth: usize) -> Option<&Value> {
    if depth > 8 {
        return None;
    }
    if plane["type"] == "face" {
        Some(plane)
    } else {
        face_reference(plane.get("base")?, depth + 1)
    }
}

fn host_face_identity_name(face: &Value) -> Result<Option<String>, PluginError> {
    let anchored = face.pointer("/anchor/target/name").and_then(Value::as_str);
    let direct = face.get("name").and_then(Value::as_str);
    match (anchored, direct) {
        (Some(a), Some(b)) if a != b => Err(invalid(
            "face",
            "the persistent entry-face anchor and face reference name disagree",
        )),
        (Some(name), _) | (_, Some(name)) => Ok(Some(name.to_owned())),
        (None, None) => Ok(None),
    }
}

fn one_selected_body(value: &Value) -> Option<&str> {
    let selection = match value {
        Value::Array(rows) if rows.len() == 1 => &rows[0],
        Value::Object(_) => value,
        _ => return None,
    };
    (selection["type"] == "body")
        .then(|| selection["name"].as_str())
        .flatten()
}

fn resolve_attached_cut_target(
    anchor_body: &str,
    requested_target: Option<&str>,
    authenticated_pocket_replacement: bool,
) -> Result<String, PluginError> {
    if anchor_body.is_empty() {
        return Err(invalid(
            "face",
            "attached cut plane has no persistent source body",
        ));
    }
    if let Some(requested) = requested_target {
        if requested != anchor_body && !authenticated_pocket_replacement {
            return Err(invalid(
                "target_body",
                "selected body differs from the sketch anchor and does not contain its authenticated native blind pocket",
            ));
        }
        return Ok(requested.to_owned());
    }
    Ok(anchor_body.to_owned())
}

fn flip(frame: &mut Frame, spans: &mut [Vec<V>]) {
    for p in spans.iter_mut().flatten() {
        p[1] = -p[1];
    }
    frame[2] = frame[2].map(|v| -v);
    frame[3] = frame[3].map(|v| -v);
}

// Six outward planes, one at each bound, each with its full rectangular
// area; the selected support must be the upper face in the local frame.
fn box_section(faces: &[Value], f: &Frame) -> Option<([[f64; 2]; 2], f64)> {
    if faces.len() != 6 {
        return None;
    }
    let mut bounds = [[f64::NAN; 2]; 3];
    let mut sides = Vec::new();
    for face in faces {
        let normal = xyz(&face["plane_normal"]).ok()?;
        let axis = (0..3).find(|&i| (dot(normal, f[i + 1]).abs() - 1.).abs() < 1e-12)?;
        let end = usize::from(dot(normal, f[axis + 1]) > 0.);
        if bounds[axis][end].is_finite() {
            return None;
        }
        bounds[axis][end] = dot(minus(xyz(&face["centroid"]).ok()?, f[0]), f[axis + 1]);
        sides.push((axis, face["area"].as_f64()?));
    }
    let size = bounds.map(|[lo, hi]| hi - lo);
    if size.iter().any(|d| !d.is_finite() || *d <= 0.) || bounds[2][1].abs() > 1e-8 {
        return None;
    }
    for (i, area) in sides {
        let expected = size[(i + 1) % 3] * size[(i + 2) % 3];
        if (area - expected).abs() > expected * 1e-9 {
            return None;
        }
    }
    Some(([bounds[0], bounds[1]], size[2]))
}

// The four authored straight edges must cover the four distinct rectangle sides.
// The native stock partition subsequently checks the whole inner control hull.
fn rectangular_perforation(spans: &[Vec<V>]) -> Option<([[f64; 2]; 2], Vec<Vec<V>>)> {
    let (edges, hole): (Vec<_>, Vec<_>) = spans.iter().partition(|s| s.len() == 2);
    if edges.len() != 4 || hole.is_empty() {
        return None;
    }
    let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for edge in &edges {
        for h in edge.iter() {
            for axis in 0..2 {
                let pos = h[axis] / h[2];
                bounds[axis][0] = bounds[axis][0].min(pos);
                bounds[axis][1] = bounds[axis][1].max(pos);
            }
        }
    }
    if bounds.iter().any(|b| b[0] >= b[1]) {
        return None;
    }
    let corner = |h: V| {
        let x = bounds[0].iter().position(|p| *p == h[0] / h[2])?;
        let y = bounds[1].iter().position(|p| *p == h[1] / h[2])?;
        Some(2 * y + x)
    };
    let mut sides = Vec::new();
    for e in edges {
        let (a, b) = (corner(e[0])?, corner(e[1])?);
        sides.push((a.min(b), a.max(b)));
    }
    sides.sort_unstable();
    if sides != [(0, 1), (0, 2), (1, 3), (2, 3)] {
        return None;
    }
    Some((bounds, hole.into_iter().cloned().collect()))
}

fn model_body_for(id: u64) -> Result<String, PluginError> {
    let data = cmd("model.body_features", json!({}))?;
    let names: Vec<_> = data["bodies"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|row| {
            row["features"]
                .as_array()
                .is_some_and(|fs| fs.iter().any(|f| f["id"] == id))
        })
        .filter_map(|row| row["body"].as_str())
        .collect();
    match names.as_slice() {
        [name] => Ok(name.to_string()),
        _ => Err(invalid("body", "cannot resolve one result body")),
    }
}

fn volume(body: &str) -> Result<f64, PluginError> {
    let m = cmd("inspect.measure", json!({"bodies":[body]}))?;
    m["bodies"]
        .as_array()
        .filter(|b| b.len() == 1)
        .and_then(|b| {
            (b[0]["closed"] == true)
                .then(|| b[0]["volume_mm3"].as_f64())
                .flatten()
        })
        .ok_or_else(|| invalid("body", "expected a single closed material body"))
}

fn cut_volume_is_admissible(initial: f64, final_volume: f64, pocket_replacement: bool) -> bool {
    final_volume < initial || (pocket_replacement && final_volume > initial)
}

/// Express the authenticated root prism's control hull in the sketch frame.
/// The kernel verifies that the proposed rectangle describes the root exactly.
fn treated_stock_section(
    stock: &solidcraft_trivariate::json::Json,
    frame: &Frame,
) -> Result<Option<([[f64; 2]; 2], f64)>, PluginError> {
    let bad_model = |e| invalid("model", e);
    let root = stock
        .field("solidcraft_operand")
        .and_then(|h| h.field("root_model"))
        .map_err(bad_model)?;
    let blocks = root
        .field("blocks")
        .and_then(|v| v.items())
        .map_err(bad_model)?;
    let [base] = blocks else {
        return Ok(None);
    };
    let origin_z = solidcraft_trivariate::edge_treatment_complex::frame_origin_z_mm(root)
        .map_err(bad_model)?;
    let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for point in base
        .field("controls")
        .and_then(|v| v.items())
        .map_err(bad_model)?
    {
        let [x, y, z, w] = point.items().map_err(bad_model)? else {
            return Err(bad_model("invalid stock control point"));
        };
        let w = w.number::<i64>().map_err(bad_model)? as f64;
        let xyz = [
            x.number::<i64>().map_err(bad_model)? as f64 / w,
            y.number::<i64>().map_err(bad_model)? as f64 / w,
            z.number::<i64>().map_err(bad_model)? as f64 / w + origin_z as f64,
        ];
        for (axis, range) in bounds.iter_mut().enumerate() {
            let v = dot(minus(xyz, frame[0]), frame[axis + 1]);
            range[0] = range[0].min(v);
            range[1] = range[1].max(v);
        }
    }
    let [[xmin, xmax], [ymin, ymax], [bottom, top]] = bounds;
    if top != 0. || bottom >= top || xmin >= xmax || ymin >= ymax {
        return Ok(None);
    }
    Ok(Some(([[xmin, xmax], [ymin, ymax]], top - bottom)))
}

fn publish_treated_stock_cut(
    target: &str,
    initial_volume: f64,
    sketch_id: u64,
    result: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    let step = solidcraft_trivariate::edge_treatment_complex::export_host_operand_step(result)
        .map_err(|e| invalid("native cut", e))?;
    publish_cut_step(target, initial_volume, sketch_id, &step, result, false)
}

/// Insert the cut result as a new import after the driving sketch (whose
/// attachment keeps referring to the original feature) and remove the
/// previous body. The host cannot edit an import that a sketch is attached to.
fn publish_cut_step(
    target: &str,
    initial_volume: f64,
    sketch_id: u64,
    step: &str,
    result: &solidcraft_trivariate::json::Json,
    pocket_replacement: bool,
) -> Result<String, PluginError> {
    // Append after the driving sketch; its attachment continues to refer to
    // the original feature. The new imported solid carries the replayable cut.
    let inserted: Value = serde_json::from_str(&insert_step_content_with_model(step, result)?)
        .map_err(|e| invalid("import", e))?;
    let id = inserted["feature_id"]
        .as_u64()
        .ok_or_else(|| invalid("import", "missing imported result"))?;
    let body = model_body_for(id)?;
    let final_volume = volume(&body)?;
    if body == target {
        return Err(invalid(
            "native cut",
            "the native cut result must use a distinct import body",
        ));
    }
    if !cut_volume_is_admissible(initial_volume, final_volume, pocket_replacement) {
        return Err(invalid(
            "native cut",
            "the new solid must be smaller than the current body",
        ));
    }
    cmd(
        "solid.remove",
        json!({"bodies":[target],"name":"Replace extrusion stock"}),
    )?;
    let body = model_body_for(id)?;
    Ok(
        json!({"sketch":sketch_id,"operation":"cut","trivariate_scope":"result",
              "body_status":"native","feature_id":id,"body":body,"volume_mm3":final_volume})
        .to_string(),
    )
}

#[derive(Debug, PartialEq, Eq)]
enum StockRoute {
    VerifyPrism,
    ReplayTreatedStock,
    /// Through-cut from a cap of a prepared native operand; its edge
    /// treatments are rebuilt by the kernel.
    EmbeddedThroughCut,
}

/// Select the constructor from the authenticated current operand, before
/// considering host bounding planes or the historical root.
fn stock_route(
    stock: &solidcraft_trivariate::json::Json,
    operation: &str,
    sketch_id: u64,
    support: Option<&str>,
    depth: f64,
) -> Result<StockRoute, PluginError> {
    if solidcraft_trivariate::embedded_edge_edit::is_operand(stock) {
        if operation == "cut" && support.is_some() {
            return Ok(StockRoute::EmbeddedThroughCut);
        }
        let support = support
            .map(|face| format!(" attached to {face}"))
            .unwrap_or_default();
        return Err(invalid(
            "native extrusion",
            format!(
                "NativeProfileOnEditedParentsUnsupported: sketch F{sketch_id}{support}. The kernel cannot yet apply this {depth} mm {operation} to the current persistent NURBS parents while preserving their existing treatments."
            ),
        ));
    }
    Ok(if stock.field("solidcraft_operand").is_ok() {
        StockRoute::ReplayTreatedStock
    } else {
        StockRoute::VerifyPrism
    })
}

/// The standalone profile builder is valid for a new body only. Existing
/// targets require a construction that includes the entire remaining stock.
fn build_native_profile(
    operation: &str,
    spans: Vec<Vec<V>>,
    frame: Frame,
    depth: f64,
    section: Option<([[f64; 2]; 2], f64)>,
) -> Result<solidcraft_trivariate::json::Json, PluginError> {
    let (operation, bounds, thickness, frame, spans) = if operation == "new" {
        if let Some((bounds, inner)) = rectangular_perforation(&spans) {
            let mut top = frame;
            top[0] = std::array::from_fn(|k| frame[0][k] + depth * frame[3][k]);
            ("cut", bounds, depth, top, inner)
        } else {
            let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for point in spans.iter().flatten() {
                for axis in 0..2 {
                    let x = point[axis] / point[2];
                    bounds[axis][0] = bounds[axis][0].min(x - 1.);
                    bounds[axis][1] = bounds[axis][1].max(x + 1.);
                }
            }
            ("tool", bounds, depth, frame, spans)
        }
    } else {
        let (bounds, thickness) = section.ok_or_else(|| {
            invalid("native extrusion", format!(
                "The trivariate kernel cannot construct the complete {operation} result: the selected stock is outside the verified rectangular-prism construction."
            ))
        })?;
        (operation, bounds, thickness, frame, spans)
    };
    face_profile_extrusion::build(&FaceProfileExtrusion {
        spans,
        bounds,
        thickness,
        depth,
        operation: operation.into(),
        frame,
        tolerance: PROFILE_QUANTUM_MM,
    })
    .map_err(|reason| {
        invalid(
            "native extrusion",
            format!("Complete trivariate result unavailable: {reason}"),
        )
    })
}

fn selected_sketch<'a>(timeline: &'a Value, params: &Value) -> Result<&'a Value, PluginError> {
    let requested = params
        .get("source_feature_id")
        .and_then(Value::as_u64)
        .unwrap_or(0);
    let sketch = timeline
        .pointer("/script/commands")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .rev()
        .filter_map(|step| step.pointer("/params/feature"))
        .find(|f| {
            f["type"] == "sketch"
                && f["suppressed"] != true
                && !f["name"]
                    .as_str()
                    .is_some_and(|n| n.starts_with("SCT Partition "))
                && (requested == 0 || f["id"] == requested)
        })
        .ok_or_else(|| invalid("sketch", "no matching finished sketch"))?;
    Ok(sketch)
}

fn revolved(
    sketch: &Value,
    params: &Value,
) -> Result<(solidcraft_trivariate::json::Json, String, String), PluginError> {
    if sketch["plane"]["type"] != "origin" || sketch["plane"]["name"] != "XY" {
        return Err(invalid("sketch", "Revolution requires an origin XY sketch"));
    }
    let id = sketch["id"]
        .as_u64()
        .ok_or_else(|| invalid("sketch", "missing sketch id"))?;
    let (spans, ids) =
        face_spline::spans_with_entities(&sketch["sketch"]).map_err(|e| invalid("contour", e))?;
    let ids = ids.ok_or_else(|| invalid("contour", "missing source curve ids"))?;
    let recipe = solidcraft_trivariate::section_patches::section_recipe_from_spans(
        &spans,
        &ids,
        1.,
        &format!("sketch{id}"),
    )
    .map_err(|e| invalid("contour", e))?;
    let axis = match params["axis"].as_str() {
        Some("X") => 0,
        Some("Y") => 1,
        _ => return Err(invalid("axis", "choose X or Y")),
    };
    let angle =
        serde_json::from_value(params["angle_deg"].clone()).map_err(|e| invalid("angle_deg", e))?;
    let offset = params["offset_mm"]
        .as_i64()
        .ok_or_else(|| invalid("offset_mm", "expected whole millimetres"))?;
    let (body, error) = solidcraft_trivariate::revolution::revolve(
        &recipe,
        axis,
        offset
            .to_string()
            .parse()
            .map_err(|_| invalid("offset_mm", "invalid offset"))?,
        angle,
    )
    .map_err(|e| {
        invalid(
            "contour",
            if e == "revolution_axis_clearance" {
                "The section may meet the axis along an edge but cannot cross it"
            } else if e.starts_with("revolution_axis_")
                || e == "revolution_requires_radial_ends"
                || e == "revolution_requires_full_axis_edge"
            {
                "Use a straight edge on the axis with perpendicular end edges"
            } else {
                e
            },
        )
    })?;
    let step = body
        .export_step_split_edges()
        .map_err(|e| invalid("body", e))?;
    Ok((body.to_json(), step, error.to_string()))
}

pub(super) fn revolve(params: &Value) -> Result<String, PluginError> {
    let timeline = export_timeline()?;
    let (model, step, bound) = revolved(selected_sketch(&timeline, params)?, params)?;
    let result = insert_step_content_with_model(&step, &model)?;
    let mut report: Value =
        serde_json::from_str(&result).map_err(|e| invalid("timeline.add", e))?;
    report["body_status"] = json!("native");
    report["trim_error_bound_mm"] = json!(bound);
    Ok(report.to_string())
}

fn extent(params: &Value, attached: bool) -> Result<(&'static str, f64, f64), PluginError> {
    let requested_operation = params
        .get("operation")
        .and_then(Value::as_str)
        .unwrap_or("auto");
    let requested_operation = match requested_operation {
        "remove" => "cut",
        other => other,
    };
    let operation = match requested_operation {
        "auto" if attached => "add",
        "auto" | "new" => "new",
        "add" => "add",
        "cut" => "cut",
        _ => {
            return Err(invalid("operation", "choose auto, new, add, or remove"));
        }
    };
    let depth = params
        .get("height_mm")
        .and_then(Value::as_f64)
        .unwrap_or(12.);
    if !depth.is_finite() || depth <= 0. || depth > 4096. {
        return Err(invalid(
            "height_mm",
            "depth must be positive and at most 4096 mm",
        ));
    }
    let direction = params["direction"].as_str().unwrap_or("positive");
    let offset = params["start_offset_mm"].as_f64().unwrap_or(0.);
    if operation != "new" && (direction != "positive" || offset != 0.) {
        return Err(invalid(
            "direction",
            "Décalage et directions multiples disponibles pour un nouveau corps uniquement.",
        ));
    }
    let (start, length) = match direction {
        "positive" => (0., depth),
        "negative" => (-depth, depth),
        "symmetric" => (-depth / 2., depth),
        "two_sides" => {
            let second = params["depth2_mm"].as_f64().unwrap_or(1.);
            if second <= 0. || !second.is_finite() {
                return Err(invalid("depth2_mm", "Profondeur opposée invalide."));
            }
            (-second, depth + second)
        }
        _ => return Err(invalid("direction", "Direction inconnue.")),
    };
    if length > 4096. || !offset.is_finite() {
        return Err(invalid("height_mm", "Étendue invalide."));
    }
    Ok((operation, length, start + offset))
}

fn place(recipe: &solidcraft_trivariate::json::Json, start: f64) -> Result<String, PluginError> {
    let body = solidcraft_trivariate::section_patches::placed_section(recipe, start)
        .map_err(|e| invalid("start_offset_mm", e))?;
    let step = body
        .export_step_split_edges()
        .map_err(|e| invalid("body", e))?;
    insert_step_content_with_model(&step, &body.to_json())
}

pub(super) fn preview(params: &Value) -> Result<String, PluginError> {
    // Timeline export is file-gated in a scratch design. Let SolidCraft
    // resolve the sketch, including the default last sketch.
    let (op, depth, start) = extent(params, false)?;
    let op = if params["operation"] == "auto" || params["operation"].is_null() {
        "auto"
    } else if op == "add" {
        "join"
    } else {
        op
    };
    let mut args = json!({"operation":op,"distance":if op=="cut" {-depth} else {depth}});
    if op == "cut" && params["through_all"] == true {
        args["through_all"] = json!(true);
        args["direction"] = json!("negative");
        args["distance"] = json!(depth);
    }
    if start != 0. {
        args["start_offset"] = json!(start);
    }
    if let Some(id) = params["source_feature_id"].as_u64().filter(|id| *id > 0) {
        args["sketch"] = json!(id);
    }
    if op != "new" {
        if let Some(body) = one_selected_body(&params["target_body"]) {
            args["body"] = json!(body);
        }
    }
    commands::scratch("extrude", &args)
}

pub(super) fn run(params: &Value) -> Result<String, PluginError> {
    let timeline = export_timeline()?;
    let sketch = selected_sketch(&timeline, params)?;
    let id = sketch["id"]
        .as_u64()
        .ok_or_else(|| invalid("sketch", "missing sketch id"))?;
    let plane = &sketch["plane"];
    let attached = face_reference(plane, 0).is_some();
    let (operation, depth, start) = extent(params, attached)?;
    if start != 0. && plane["name"] == "XY" && !attached && depth.fract() == 0. && depth <= 64. {
        let input = solidcraft_trivariate::json::parse(&timeline.to_string())
            .map_err(|e| invalid("timeline", e))?;
        let source = u32::try_from(id).map_err(|_| invalid("sketch", "id overflow"))?;
        if let Ok(recipe) = solidcraft_trivariate::solidcraft_polygon::source_sketch_recipe(
            &input,
            source,
            depth as i32,
        ) {
            return place(&recipe, start);
        }
    }
    // Retain the exact existing polygon path when it admits this input.
    if start == 0.
        && operation == "new"
        && plane["name"] == "XY"
        && depth.fract() == 0.
        && depth <= 64.
    {
        let input = solidcraft_trivariate::json::parse(&timeline.to_string())
            .map_err(|e| invalid("timeline", e))?;
        let source = u32::try_from(id).map_err(|_| invalid("sketch", "id overflow"))?;
        if let Ok(result) = super::extrude_sketch(&input, source, depth as i32) {
            return Ok(result);
        }
    }
    let (mut frame, resolved_attached) = resolve_plane(plane, 0)?;
    if attached != resolved_attached {
        return Err(invalid(
            "plane",
            "sketch attachment could not be resolved from its plane reference",
        ));
    }
    // A cut of a native feature (S4.2): the kernel's local through cut, a
    // native topology edit committed as a new import (no host Boolean).
    if operation == "cut" {
        let face_reference = if attached {
            Some(face_reference(plane, 0).ok_or_else(|| {
                invalid("face", "attached plane has no persistent face reference")
            })?)
        } else {
            None
        };
        let host_entry_face = face_reference
            .map(|reference| {
                serde_json::to_string(reference).map_err(|e| {
                    invalid(
                        "face",
                        format!("could not preserve the entry-face anchor: {e}"),
                    )
                })
            })
            .transpose()?;
        let host_face_name = face_reference
            .map(host_face_identity_name)
            .transpose()?
            .flatten();
        let cut_target = if let Some(reference) = face_reference {
            let anchor_body = reference
                .pointer("/anchor/target/body")
                .and_then(Value::as_str)
                .ok_or_else(|| invalid("face", "persistent face anchor has no source body"))?;
            let requested = params.get("target_body").and_then(one_selected_body);
            let authenticated_replacement = match (requested, host_entry_face.as_deref()) {
                (Some(target), Some(anchor))
                    if target != anchor_body
                        && ribbon::existing_blind_pocket_matches_sketch(
                            target,
                            &sketch["sketch"],
                            id,
                            anchor,
                        )? =>
                {
                    true
                }
                _ => false,
            };
            Some(resolve_attached_cut_target(
                anchor_body,
                requested,
                authenticated_replacement,
            )?)
        } else {
            params
                .get("target_body")
                .and_then(one_selected_body)
                .map(str::to_owned)
        };
        if let Some(target) = cut_target {
            let initial_volume = volume(&target)?;
            if let Some((step, report)) = ribbon::native_through_cut(
                &target,
                &sketch["sketch"],
                id,
                frame,
                depth,
                params["through_all"] == true,
                host_entry_face,
                host_face_name,
            )? {
                let reference = ribbon::step_embedded_model(&step)?
                    .ok_or_else(|| invalid("native cut", "the new revision has no reference"))?;
                let pocket_replacement = (report["operation"] == "blind_pocket"
                    || report["operation"] == "transverse_profile_cut")
                    && report["treatment"] == "replaced";
                let published = publish_cut_step(
                    &target,
                    initial_volume,
                    id,
                    &step,
                    &reference,
                    pocket_replacement,
                )?;
                let mut out: Value =
                    serde_json::from_str(&published).map_err(|e| invalid("native cut", e))?;
                if let (Value::Object(out), Value::Object(report)) = (&mut out, report) {
                    out.extend(report);
                }
                return Ok(out.to_string());
            }
            ribbon::ensure_host_cut_fallback_allowed(&target)?;
        }
        if params["through_all"] == true {
            return Err(invalid(
                "through_all",
                "Sélectionnez une face d’extrémité du corps natif.",
            ));
        }
    }
    let (mut spans, entity_ids) =
        face_spline::spans_with_entities(&sketch["sketch"]).map_err(|e| invalid("contour", e))?;
    // A new body from an origin XY sketch whose curves carry ids: ring
    // planner with the curve ids as entity lineage; the general builder
    // below only when it refuses.
    let mut ring_refusal = None;
    if operation == "new" && !attached && plane["name"] == "XY" {
        if let Some(ids) = &entity_ids {
            match solidcraft_trivariate::section_patches::section_recipe_from_spans(
                &spans,
                ids,
                depth,
                &format!("sketch{id}"),
            ) {
                Ok(recipe) if start != 0. => return place(&recipe, start),
                Ok(recipe) => match super::insert_section_history(&recipe)? {
                    Ok(result) => return Ok(result.to_string()),
                    Err(e) => ring_refusal = Some(e),
                },
                Err(e) => ring_refusal = Some(e),
            }
        }
    }
    let mut section = None;
    let mut support_name = None;
    let mut target = "";
    let mut initial_volume = 0.;
    if attached {
        let reference = face_reference(plane, 0)
            .ok_or_else(|| invalid("face", "attached plane has no persistent face reference"))?;
        let anchor = &reference["anchor"];
        target = anchor
            .pointer("/target/body")
            .and_then(Value::as_str)
            .ok_or_else(|| invalid("face", "missing owner"))?;
        if anchor
            .pointer("/path")
            .and_then(Value::as_array)
            .is_some_and(|p| !p.is_empty())
        {
            return Err(invalid(
                "face",
                "placed component sketches require a world transform",
            ));
        }
        let faces = cmd("model.faces", json!({"body":target}))?;
        let rows = faces["faces"]
            .as_array()
            .ok_or_else(|| invalid("face", "missing face table"))?;
        let named = |name: &str| rows.iter().find(|row| row["name"] == name);
        let support = anchor
            .pointer("/target/name")
            .and_then(Value::as_str)
            .and_then(named)
            .or_else(|| reference["name"].as_str().and_then(named))
            .ok_or_else(|| invalid("face", "support face no longer exists"))?;
        support_name = support["name"].as_str().map(str::to_owned);
        let normal = xyz(&support["plane_normal"])?;
        let sign = dot(frame[3], normal);
        if (sign.abs() - 1.).abs() > 1e-8
            || dot(
                minus(
                    xyz(&support["centroid"])?,
                    xyz(&reference["plane"]["origin"])?,
                ),
                normal,
            )
            .abs()
                > 1e-7
        {
            return Err(invalid(
                "face",
                "attachment frame differs from the current face",
            ));
        }
        if sign < 0. && operation != "new" {
            flip(&mut frame, &mut spans);
        }
        initial_volume = volume(target)?;
        section = box_section(rows, &frame);
    }
    if operation != "new" {
        let requested_target = params.get("target_body").and_then(one_selected_body);
        if attached {
            if requested_target.is_some_and(|chosen| chosen != target) {
                return Err(invalid(
                    "target_body",
                    "selected target differs from the sketch's attached body",
                ));
            }
        } else {
            target = requested_target.ok_or_else(|| invalid("target_body", "Add/Remove from an origin plane requires one explicitly selected SolidCraft body"))?;
            initial_volume = volume(target)?;
        }
    }
    // Resolve a content-addressed section before trying legacy operands.
    // Both routes must prove the whole stock before replacing it.
    let native_section = if operation == "add" {
        ribbon::authenticated_section_stock(target)?
    } else {
        None
    };
    if let Some(feature) = native_section {
        let (bounds, thickness) = section.ok_or_else(|| {
            invalid(
                "native extrusion",
                "A boss requires an unmodified rectangular stock face.",
            )
        })?;
        face_profile_extrusion::verify_section_enclosure(&feature, frame, bounds, thickness)
            .map_err(|e| invalid("native extrusion", e))?;
    } else if operation != "new" {
        let stock = ribbon::authenticated_native_model(target)?;
        match stock_route(&stock, operation, id, support_name.as_deref(), depth)? {
            StockRoute::VerifyPrism => {
                if let Some((bounds, thickness)) = section {
                    face_profile_extrusion::verify_stock_enclosure(
                        &stock, frame, bounds, thickness,
                    )
                    .map_err(|e| invalid("native extrusion", e))?;
                }
            }
            StockRoute::EmbeddedThroughCut => {
                let ids = entity_ids.ok_or_else(|| {
                    invalid(
                        "contour",
                        "native cut requires a stable sketch entity ID for every span",
                    )
                })?;
                let cut_id = format!("F{id}-cut");
                let cut = solidcraft_trivariate::embedded_edge_edit::CapThroughCut {
                    spans: &spans,
                    frame,
                    depth_mm: depth,
                    entity_ids: &ids,
                    cut_id: &cut_id,
                };
                let next = solidcraft_trivariate::embedded_edge_edit::cut_through_cap(&stock, &cut)
                    .map_err(|failure| {
                        invalid(
                            "native cut",
                            format!(
                                "{:?}: sketch F{id}: {}",
                                failure.code, failure.details.explanation
                            ),
                        )
                    })?;
                let step = ribbon::native_operand_step(&next)?;
                return publish_cut_step(target, initial_volume, id, &step, &next, false);
            }
            StockRoute::ReplayTreatedStock => {
                if operation != "cut" || !attached {
                    return Err(invalid(
                        "native extrusion",
                        "NativeTreatedStockProfileUnsupported: the native construction on this edited stock requires a through-cut from an attached face.",
                    ));
                }
                let (bounds, thickness) = treated_stock_section(&stock, &frame)?.ok_or_else(||
                    invalid("native cut", "NativeTreatedStockProfileUnsupported: the kernel cannot construct a through-cut in this frame on the edited stock."))?;
                if depth < thickness {
                    return Err(invalid(
                        "native cut",
                        format!(
                            "NativeTreatedStockProfileUnsupported: this edited stock requires a through-cut of {thickness} mm. A blind cut of {depth} mm is not implemented for this operand."
                        ),
                    ));
                }
                let recipe = FaceProfileExtrusion {
                    spans,
                    bounds,
                    thickness,
                    depth,
                    operation: "cut".into(),
                    frame,
                    tolerance: PROFILE_QUANTUM_MM,
                };
                let ids = entity_ids.ok_or_else(|| {
                    invalid(
                        "contour",
                        "native cut requires a stable sketch entity ID for every span",
                    )
                })?;
                let result = face_profile_extrusion::apply_treated_stock_cut(
                    &stock,
                    &recipe,
                    &format!("F{id}/cut"),
                    &ids,
                )
                .map_err(|e| invalid("native cut", e))?;
                return publish_treated_stock_cut(target, initial_volume, id, &result);
            }
        }
    }
    for i in 0..3 {
        frame[0][i] += start * frame[3][i];
    }
    let model = build_native_profile(operation, spans, frame, depth, section)?;
    // The STEP exporter replays the source recipe and verifies boundary incidence.
    let step = solidcraft_trivariate::step_boundary::export_step(&model)
        .map_err(|e| invalid("boundary", e))?;
    let inserted: Value = serde_json::from_str(&insert_step_content_with_model(&step, &model)?)
        .map_err(|e| invalid("import", e))?;
    let imported = inserted["feature_id"]
        .as_u64()
        .ok_or_else(|| invalid("import", "missing result feature"))?;
    let body = model_body_for(imported)?;
    let final_volume = volume(&body)?;
    if operation != "new"
        && ((operation == "cut" && final_volume >= initial_volume)
            || (operation == "add" && final_volume <= initial_volume))
    {
        return Err(invalid(
            "boolean",
            "the extrusion did not change material in the requested direction",
        ));
    }
    if operation != "new" {
        if body == target {
            return Err(invalid(
                "native extrusion",
                "new result must have its own import feature",
            ));
        }
        cmd(
            "solid.remove",
            json!({"bodies":[target],"name":"Replace extrusion stock"}),
        )?;
    }
    let body = model_body_for(imported)?;
    let file = format!("face-{id}-{operation}-{imported}.result.model.json");
    files::write_file(GRANT, &file, model.to_string().as_bytes())?;
    Ok(
        json!({"sketch":id,"operation":operation,"trivariate_scope":"result","body_status":"native",
              "feature_id":imported,"model":file,"body":body,"volume_mm3":final_volume,
              "planner":"legacy","ring_planner_refusal":ring_refusal})
        .to_string(),
    )
}

#[cfg(test)]
mod tests {
    #[test]
    fn revolve_sketch_snapshot() {
        let timeline: Value = serde_json::from_str(include_str!(
            "../../../tests/references/solidcraft_sketch_bracket.timeline.json"
        ))
        .unwrap();
        let sketch = &timeline["commands"][0]["params"]["feature"];
        let params = json!({"axis":"Y","angle_deg":270,"offset_mm":-10});
        let (model, step, bound) = revolved(sketch, &params).unwrap();
        assert_eq!(bound, "0");
        let marked = super::super::ribbon::embed_model_in_step(&step, &model).unwrap();
        assert_eq!(
            super::super::ribbon::step_embedded_model(&marked)
                .unwrap()
                .unwrap(),
            model
        );
        super::super::commands::verify_solid(&marked).unwrap();
        assert!(
            super::super::commands::verify_solid(&marked.replacen(
                "\nDATA;\n",
                "\nDATA;\n#999999 = CARTESIAN_POINT('',(0.,0.,0.));\n",
                1
            ))
            .is_err()
        );
    }

    use super::*;

    #[test]
    fn cut_volume_guard_allows_growth_only_for_pocket_replacements() {
        assert!(cut_volume_is_admissible(100., 90., false));
        assert!(!cut_volume_is_admissible(100., 100., false));
        assert!(!cut_volume_is_admissible(100., 110., false));
        assert!(cut_volume_is_admissible(100., 90., true));
        assert!(cut_volume_is_admissible(100., 110., true));
        assert!(!cut_volume_is_admissible(100., 100., true));
    }

    #[test]
    fn attached_face_identity_uses_anchor_or_reference_name_without_guessing() {
        let anchored = json!({"anchor":{"target":{"name":"F3:face:2"}}});
        let direct = json!({"name":"F3:face:2"});
        let matching = json!({"name":"F3:face:2","anchor":{"target":{"name":"F3:face:2"}}});
        let conflicting = json!({"name":"F3:face:3","anchor":{"target":{"name":"F3:face:2"}}});

        assert_eq!(
            host_face_identity_name(&anchored).unwrap().as_deref(),
            Some("F3:face:2")
        );
        assert_eq!(
            host_face_identity_name(&direct).unwrap().as_deref(),
            Some("F3:face:2")
        );
        assert_eq!(
            host_face_identity_name(&matching).unwrap().as_deref(),
            Some("F3:face:2")
        );
        assert!(host_face_identity_name(&conflicting).is_err());
    }

    #[test]
    fn attached_cut_target_mismatch_requires_authenticated_blind_pocket() {
        assert_eq!(
            resolve_attached_cut_target("source", None, false).unwrap(),
            "source"
        );
        assert_eq!(
            resolve_attached_cut_target("source", Some("source"), false).unwrap(),
            "source"
        );
        assert!(resolve_attached_cut_target("source", Some("other"), false).is_err());
        assert_eq!(
            resolve_attached_cut_target("source", Some("current-pocket"), true).unwrap(),
            "current-pocket"
        );
    }

    /// Diagnostic: the homogeneous spans the cut entry extracts from an
    /// exported sketch feature (`SKETCH_FEATURE_JSON`).
    #[test]
    #[ignore = "diagnostic"]
    fn print_sketch_spans() {
        let path = std::env::var("SKETCH_FEATURE_JSON").unwrap();
        let feature: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let (spans, ids) = face_spline::spans_with_entities(&feature["sketch"]).unwrap();
        println!("{}", json!({"spans": spans, "ids": ids}));
    }
    /// Edited persistent parents: a cut from an attached face goes to the
    /// kernel's cap through-cut (which checks the cap, the depth and the
    /// rebuilt treatments); an added boss is still refused before any
    /// rectangular stock reconstruction.
    #[test]
    fn edited_parents_route_cuts_to_the_kernel_and_refuse_bosses() {
        let embedded = solidcraft_trivariate::json::parse(
            r#"{"schema":"embedded_nurbs_operand_v1","source_model":{"solidcraft_operand":{}}}"#,
        )
        .unwrap();
        assert_eq!(
            stock_route(&embedded, "cut", 5, Some("F3:face:18"), 1.0).unwrap(),
            StockRoute::EmbeddedThroughCut
        );
        let error = stock_route(&embedded, "add", 5, Some("F3:face:18"), 1.0).unwrap_err();
        assert!(matches!(error, PluginError::InvalidInput(e)
            if e.reason.contains("NativeProfileOnEditedParentsUnsupported")
            && e.reason.contains("sketch F5 attached to F3:face:18")
            && e.reason.contains("1 mm add")));
        let error = stock_route(&embedded, "cut", 5, None, 1.0).unwrap_err();
        assert!(matches!(error, PluginError::InvalidInput(e)
            if e.reason.contains("NativeProfileOnEditedParentsUnsupported")));
    }

    #[test]
    fn historical_stock_always_uses_the_current_geometry_cut_constructor() {
        let legacy =
            solidcraft_trivariate::json::parse(r#"{"solidcraft_operand":{"root_model":{}}}"#)
                .unwrap();
        assert_eq!(
            stock_route(&legacy, "cut", 1, None, 1.0).unwrap(),
            StockRoute::ReplayTreatedStock
        );
        let pristine = solidcraft_trivariate::json::parse(r#"{"blocks":[]}"#).unwrap();
        assert_eq!(
            stock_route(&pristine, "cut", 1, None, 1.0).unwrap(),
            StockRoute::VerifyPrism
        );
    }

    #[test]
    fn partial_add_and_cut_require_a_complete_native_stock_result() {
        let frame = checked_frame([0.; 3], [1., 0., 0.], [0., 1., 0.]).unwrap();
        for operation in ["add", "cut"] {
            let err = build_native_profile(operation, vec![], frame, 1., None).unwrap_err();
            assert!(matches!(err, PluginError::InvalidInput(e)
                if e.reason.contains(&format!("complete {operation} result"))));
        }
    }

    #[test]
    fn supported_partial_cut_and_boss_replay_as_complete_native_results() {
        let corners = [[3., 2., 1.], [7., 2., 1.], [7., 6., 1.], [3., 6., 1.]];
        let spans: Vec<_> = (0..4)
            .map(|i| vec![corners[i], corners[(i + 1) % 4]])
            .collect();
        let frame = checked_frame([0., 0., 6.], [1., 0., 0.], [0., 1., 0.]).unwrap();
        for operation in ["cut", "add"] {
            let model = build_native_profile(
                operation,
                spans.clone(),
                frame,
                2.,
                Some(([[0., 10.], [0., 8.]], 6.)),
            )
            .unwrap();
            let recipe = model.field("source_recipe").unwrap();
            assert_eq!(
                recipe.field("operation").unwrap().text().unwrap(),
                operation
            );
            assert_eq!(
                solidcraft_trivariate::interchange::build(recipe).unwrap(),
                model
            );
            assert_eq!(
                solidcraft_trivariate::step_boundary::export_step(&model)
                    .unwrap()
                    .matches("MANIFOLD_SOLID_BREP(")
                    .count(),
                1
            );
        }
    }

    #[test]
    fn native_stock_enclosure_rejects_a_pocket_with_the_same_outer_bounds() {
        let spans = |x0, x1, y0, y1| {
            let corners = [[x0, y0, 1.], [x1, y0, 1.], [x1, y1, 1.], [x0, y1, 1.]];
            (0..4)
                .map(|i| vec![corners[i], corners[(i + 1) % 4]])
                .collect()
        };
        let bottom = checked_frame([0.; 3], [1., 0., 0.], [0., 1., 0.]).unwrap();
        let top = checked_frame([0., 0., 6.], [1., 0., 0.], [0., 1., 0.]).unwrap();
        let bounds = [[0., 10.], [0., 8.]];
        let box_model =
            build_native_profile("new", spans(0., 10., 0., 8.), bottom, 6., None).unwrap();
        face_profile_extrusion::verify_stock_enclosure(&box_model, top, bounds, 6.).unwrap();
        let pocket =
            build_native_profile("cut", spans(3., 7., 2., 6.), top, 2., Some((bounds, 6.)))
                .unwrap();
        assert_eq!(
            face_profile_extrusion::verify_stock_enclosure(&pocket, top, bounds, 6.),
            Err("native stock has a boundary patch outside the six prism faces")
        );
    }

    #[test]
    fn rejected_profile_keeps_the_native_construction_reason() {
        let frame = checked_frame([0.; 3], [1., 0., 0.], [0., 1., 0.]).unwrap();
        let err = build_native_profile("cut", vec![], frame, 1., Some(([[0., 0.], [0., 4.]], 4.)))
            .unwrap_err();
        assert!(matches!(err, PluginError::InvalidInput(e)
            if e.reason.contains("invalid_face_profile_extrusion_parameters")));
    }

    #[test]
    fn treated_stock_bounds_come_from_the_root_in_the_sketch_frame() {
        let controls: Vec<_> = [-3, 7]
            .into_iter()
            .flat_map(|x| {
                [2, 8]
                    .into_iter()
                    .flat_map(move |y| [0, 5].into_iter().map(move |z| [2 * x, 2 * y, 2 * z, 2]))
            })
            .collect();
        let data = json!({"solidcraft_operand":{"root_model":{"blocks":[{"controls":controls}]}}});
        let stock = solidcraft_trivariate::json::parse(&data.to_string()).unwrap();
        let frame = checked_frame([7., 2., 5.], [0., 1., 0.], [-1., 0., 0.]).unwrap();
        assert_eq!(
            treated_stock_section(&stock, &frame).unwrap(),
            Some(([[0., 6.], [0., 10.]], 5.))
        );
    }
}
