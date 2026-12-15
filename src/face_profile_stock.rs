//! Complete a curved tool partition to the six planes of a rectangular stock.
use crate::bracket::BracketBlock;
#[path = "face_profile_rectangle.rs"]
mod rectangle;
use crate::face_profile_extrusion::{lift_sections, FaceProfileExtrusion, SectionPatch};

fn xy(p: [i64; 3]) -> [f64; 2] {
    [p[0] as f64 / p[2] as f64, p[1] as f64 / p[2] as f64]
}

/// Positive homogeneous weights turn each rectangular half-plane test into a
/// scalar Bernstein polynomial. Subdivision tightens the enclosing hull
/// without changing the boundary curve or its source parameter interval.
pub(super) fn prove_enclosure(
    ring: &[SectionPatch],
    bounds: [[f64; 2]; 2],
) -> Result<(), &'static str> {
    use crate::exact::bezier::split;
    use num_rational::BigRational as Q;
    use num_traits::Zero;

    fn positive(row: &[[Q; 1]], budget: usize) -> bool {
        if row.iter().all(|p| p[0] > Q::zero()) {
            return true;
        }
        if budget == 0
            || row.first().unwrap()[0] <= Q::zero()
            || row.last().unwrap()[0] <= Q::zero()
        {
            return false;
        }
        let (left, right) = split(row, &Q::new(1.into(), 2.into()));
        positive(&left, budget - 1) && positive(&right, budget - 1)
    }

    for patch in ring {
        let side = usize::from(patch.source_side_upper);
        for (axis, range) in bounds.iter().enumerate() {
            for (end, &limit) in range.iter().enumerate() {
                let b = Q::from_float(limit).ok_or("invalid support rectangle")?;
                let row: Vec<_> = patch.controls[side..]
                    .iter()
                    .step_by(2)
                    .map(|p| {
                        let d = Q::from_integer(p[axis].into()) - &b * Q::from_integer(p[2].into());
                        [if end == 0 { d } else { -d }]
                    })
                    .collect();
                if !positive(&row, 16) {
                    return Err("profile_control_hull_must_be_strictly_inside_stock_face");
                }
            }
        }
    }
    Ok(())
}

fn direction(p: [f64; 2], center: [f64; 2]) -> [f64; 2] {
    let d = [p[0] - center[0], p[1] - center[1]];
    let length = d[0].hypot(d[1]);
    [d[0] / length, d[1] / length]
}

// Match the four corners to distinct curve vertices in cyclic order. Minimize
// angular displacement about the mean boundary vertex, then divide each side
// according to chord length. Final acceptance tests the maps themselves.
fn perimeter(
    ring: &[SectionPatch],
    bounds: [[f64; 2]; 2],
    radial: bool,
) -> Result<Vec<[f64; 2]>, &'static str> {
    let n = ring.len();
    if !(4..=1024).contains(&n) {
        return Err("rectangular enclosure needs 4 to 1024 boundary spans");
    }
    let pts: Vec<_> = ring.iter().map(|p| xy(p.controls[0])).collect();
    let [[x0, x1], [y0, y1]] = bounds;
    let corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let center = std::array::from_fn(|k| pts.iter().map(|p| p[k]).sum::<f64>() / n as f64);
    let dirs = pts
        .iter()
        .map(|&p| direction(p, center))
        .collect::<Vec<_>>();
    let cost = |i: usize, j: usize| {
        let a = direction(corners[j], center);
        let b = dirs[i % n];
        1. - (a[0] * b[0] + a[1] * b[1])
    };
    let mut best = f64::INFINITY;
    let mut winner = [0; 4];
    for start in 0..n {
        let mut states = [(f64::INFINITY, [0; 4]); 4];
        states[0] = (cost(start, 0), [start; 4]);
        for k in start + 1..start + n {
            for corner in (1..=3).rev() {
                let (prev, mut ids) = states[corner - 1];
                let score = prev + cost(k, corner);
                if score < states[corner].0 {
                    ids[corner] = k;
                    states[corner] = (score, ids);
                }
            }
        }
        if states[3].0 < best {
            (best, winner) = states[3];
        }
    }
    if !best.is_finite() {
        return Err("cannot find an ordered rectangular enclosure");
    }
    let mut out = vec![[0.; 2]; n];
    let length = |i: usize| {
        let a = pts[i % n];
        let b = pts[(i + 1) % n];
        (a[0] - b[0]).hypot(a[1] - b[1])
    };
    for j in 0..4 {
        let start = winner[j];
        let end = if j == 3 { winner[0] + n } else { winner[j + 1] };
        let total = (start..end).map(length).sum::<f64>();
        if total <= 0. {
            return Err("zero-length interval on support rectangle");
        }
        let mut dist = 0.;
        for i in start..end {
            let t = dist / total;
            out[i % n] = std::array::from_fn(|k| {
                corners[j][k] + t * (corners[(j + 1) % 4][k] - corners[j][k])
            });
            dist += length(i);
        }
    }
    Ok(if radial {
        rectangle::improve(ring, corners, out)
    } else {
        out
    })
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}

fn enclosing_patch(
    source: &SectionPatch,
    a: [f64; 2],
    b: [f64; 2],
) -> Result<SectionPatch, &'static str> {
    const SCALE: i128 = 1_000_000_000;
    let d = source.degree as i128;
    let curve = source.controls.iter().step_by(2).collect::<Vec<_>>();
    // Give both ends of a radial edge the same homogeneous scale as its
    // matching tool endpoint. Degree-elevate the straight outside edge exactly.
    let point = |v: [f64; 2], w: i64| {
        [
            ((v[0] * SCALE as f64).round() as i128) * i128::from(w),
            ((v[1] * SCALE as f64).round() as i128) * i128::from(w),
            SCALE * i128::from(w),
        ]
    };
    let l = point(a, curve[0][2]);
    let r = point(b, curve[curve.len() - 1][2]);
    let mut net = Vec::<[i128; 3]>::new();
    for (i, h) in curve.iter().enumerate() {
        net.push(std::array::from_fn(|k| {
            (d - i as i128) * l[k] + i as i128 * r[k]
        }));
        net.push(h.map(|v| i128::from(v) * SCALE * d));
    }
    let g = net.iter().flatten().copied().fold(0, gcd).max(1);
    let controls = net
        .into_iter()
        .map(|h| {
            let [x, y, w] = h.map(|v| i64::try_from(v / g));
            Ok([
                x.map_err(|_| "stock coordinate overflow")?,
                y.map_err(|_| "stock coordinate overflow")?,
                w.map_err(|_| "stock weight overflow")?,
            ])
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    Ok(SectionPatch {
        degree: source.degree,
        controls,
        source_entity_id: source.source_entity_id.clone(),
        source_side_upper: true,
        source_orientation_reversed: source.source_orientation_reversed,
        source_half_upper: source.source_half_upper,
    })
}

pub(crate) fn layers(
    r: &FaceProfileExtrusion,
    core: &[SectionPatch],
    ring: &[SectionPatch],
    radial: bool,
) -> Result<(Vec<BracketBlock>, Vec<(Option<String>, bool)>), &'static str> {
    let tool: Vec<_> = core.iter().chain(ring.iter()).cloned().collect();
    let points = perimeter(ring, r.bounds, radial)?;
    let outside = ring
        .iter()
        .enumerate()
        .map(|(i, p)| enclosing_patch(p, points[i], points[(i + 1) % points.len()]))
        .collect::<Result<Vec<_>, _>>()?;
    let mut blocks = Vec::new();
    let mut sources = Vec::new();
    let mut row = |start: f64, end: f64, inner: bool, outer: bool| -> Result<(), &'static str> {
        if end <= start {
            return Ok(());
        }
        let mut f = r.frame;
        f[0] = std::array::from_fn(|k| f[0][k] + start * f[3][k]);
        for patches in [
            inner.then_some(tool.as_slice()),
            outer.then_some(outside.as_slice()),
        ]
        .into_iter()
        .flatten()
        {
            for mut block in lift_sections(patches, end - start, f, false)? {
                block.id = format!("face_stock_{}", blocks.len());
                blocks.push(block);
            }
            sources.extend(
                patches
                    .iter()
                    .map(|p| (p.source_entity_id.clone(), p.source_side_upper)),
            );
        }
        Ok(())
    };
    match r.operation.as_str() {
        "add" => {
            row(-r.thickness, 0., true, true)?;
            row(0., r.depth, true, false)?;
        }
        "cut" => {
            let bottom = (-r.depth).max(-r.thickness);
            row(-r.thickness, bottom, true, true)?;
            row(bottom, 0., false, true)?;
        }
        _ => return Err("unsupported face stock operation"),
    }
    Ok((blocks, sources))
}

/// Check a proposed enclosing prism against the current audited native
/// boundary before replacing any material. A single closed, embedded shell
/// on the boundary of the prism covers that boundary: its image is both open
/// (invariance of domain) and closed in the connected prism boundary.
pub fn verify_stock_enclosure(
    stock: &crate::json::Json,
    frame: [[f64; 3]; 4],
    bounds: [[f64; 2]; 2],
    thickness: f64,
) -> Result<(), &'static str> {
    let shell = crate::edge_treatment_complex::audited_operand_shell(stock)?;
    let origin_z = crate::edge_treatment_complex::frame_origin_z_mm(stock)?;
    check_prism_shell(&shell, origin_z, frame, bounds, thickness)
}

/// A replayed section already stores its controls in the world frame.
/// Check every patch of the ungrouped shell, including internal cavities.
pub fn verify_section_enclosure(
    stock: &crate::section_patches::NativeFeature,
    frame: [[f64; 3]; 4],
    bounds: [[f64; 2]; 2],
    thickness: f64,
) -> Result<(), String> {
    let (shell, _) = stock.body().boundary_view()?;
    check_prism_shell(&shell, 0, frame, bounds, thickness).map_err(str::to_owned)
}

fn check_prism_shell(
    shell: &crate::boundary_shell::BoundaryShell,
    origin_z: i64,
    frame: [[f64; 3]; 4],
    bounds: [[f64; 2]; 2],
    thickness: f64,
) -> Result<(), &'static str> {
    use crate::exact::{
        bezier::Q,
        vector::{cross3_q, dot3_q},
    };
    use num_traits::Zero;

    if shell.exterior_count != 1 || shell.components.len() != 1 {
        return Err("native stock has multiple shells or cavities");
    }
    // The same quantization and lift as the stock layers produced by this builder.
    let controls = [bounds[0][0], bounds[0][1]]
        .into_iter()
        .flat_map(|x| bounds[1].map(|y| [x, y, 1.]))
        .collect::<Vec<_>>();
    let section = SectionPatch {
        degree: 1,
        controls: crate::face_profile_extrusion::normalize_row(&controls)?,
        source_entity_id: None,
        source_side_upper: false,
        source_orientation_reversed: false,
        source_half_upper: false,
    };
    let mut bottom = frame;
    bottom[0] = std::array::from_fn(|i| frame[0][i] - thickness * frame[3][i]);
    let corners = crate::face_profile_frame::lift(&section, thickness, bottom)?;
    let euclidean =
        |p: &[i64; 4]| -> [Q; 3] { std::array::from_fn(|i| Q::new(p[i].into(), p[3].into())) };
    let origin = euclidean(&corners[0]);
    let local = |p: &[i64; 4]| {
        let q = euclidean(p);
        std::array::from_fn(|i| &q[i] - &origin[i])
    };
    let axes = [local(&corners[4]), local(&corners[2]), local(&corners[1])];
    let normals: [_; 3] = std::array::from_fn(|i| cross3_q(&axes[(i + 1) % 3], &axes[(i + 2) % 3]));
    let det = dot3_q(&normals[0], &axes[0]);
    if det <= Q::zero() {
        return Err("native stock enclosure frame is degenerate or reversed");
    }
    let mut seen = 0u8;
    for face in &shell.faces {
        let mut common = 0b111111u8;
        for control in &face.controls {
            let mut p = local(control);
            p[2] += Q::from_integer(origin_z.into());
            let mut sides = 0;
            for (i, n) in normals.iter().enumerate() {
                let v = dot3_q(n, &p);
                if v < Q::zero() || v > det {
                    return Err("native stock extends outside the proposed prism");
                }
                if v.is_zero() {
                    sides |= 1 << (2 * i);
                }
                if v == det {
                    sides |= 2 << (2 * i);
                }
            }
            common &= sides;
        }
        if common.count_ones() != 1 {
            return Err("native stock has a boundary patch outside the six prism faces");
        }
        seen |= common;
    }
    if seen != 0b111111 {
        return Err("native stock does not cover the six prism faces");
    }
    Ok(())
}
