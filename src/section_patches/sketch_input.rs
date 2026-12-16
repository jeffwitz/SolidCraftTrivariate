//! Section recipe of a host sketch extruded from its plane: the sketch's
//! Bézier spans (with their curve ids) become a `sketch_layers_v2` recipe
//! for the ring planner.
//!
//! - Straight spans and rational spans: every homogeneous control is
//!   rounded to `QUANTUM` relative to the first weight of its span (exact on
//!   the quantized input).
//! - Curved polynomial spans (equal weights): certified approximation
//!   (AGENTS §4). Controls are rounded to the dyadic grid `2^-GRID_BITS` mm;
//!   by the convex hull property the curve moves by at most the largest
//!   control displacement, `sqrt(2) 2^-(GRID_BITS + 1)` mm, which is checked
//!   against `APPROX`. Dyadic denominators keep the exact parent nets of the
//!   ring planner within the native integer format (nanometre denominators
//!   overflow once conforming knots restrict the curve).

use crate::exact::bezier::Q;
use crate::json::{object, Json};
use num_integer::Integer;
use num_traits::{Signed, Zero};

type Result<T> = std::result::Result<T, &'static str>;
type Row = Vec<[i64; 3]>;

/// Dyadic grid of curved polynomial spans: `2^-10` mm.
const GRID_BITS: i32 = 10;

fn grid_coordinate(value: f64) -> Result<i64> {
    if !value.is_finite() || value.abs() > (i64::MAX / 4) as f64 {
        return Err("sketch_input_coordinate_overflow");
    }
    Ok(value.round() as i64)
}

/// One span: quantized controls, divided by their common factor.
fn quantize(span: &[[f64; 3]]) -> Result<Row> {
    let q = crate::tolerance::QUANTUM;
    let polynomial_curve = span.len() > 2 && span.iter().all(|h| h[2] == span[0][2]);
    let scale = if polynomial_curve {
        let bound = std::f64::consts::SQRT_2 * 2f64.powi(-(GRID_BITS + 1));
        if bound > crate::tolerance::approx_mm() {
            return Err("sketch_input_grid_exceeds_approx");
        }
        2f64.powi(GRID_BITS)
    } else {
        q.denominator as f64 / q.numerator as f64
    };
    let w0 = span.first().ok_or("sketch_input_empty_span")?[2];
    if !(w0.is_finite() && w0 > 0.0) {
        return Err("sketch_input_nonpositive_weight");
    }
    let mut row = span
        .iter()
        .map(|h| {
            let v = h.map(|c| c / w0 * scale);
            Ok([
                grid_coordinate(v[0])?,
                grid_coordinate(v[1])?,
                grid_coordinate(v[2])?,
            ])
        })
        .collect::<Result<Row>>()?;
    if row.iter().any(|h| h[2] <= 0) {
        return Err("sketch_input_nonpositive_weight");
    }
    let g = row.iter().flatten().fold(0i64, |g, &v| g.gcd(&v));
    if g > 1 {
        for h in &mut row {
            *h = h.map(|v| v / g);
        }
    }
    Ok(row)
}

/// Convert a counterclockwise circular quarter arc on the host input grid.
/// The tangent intersection and the projective weights (1, 1, 2) describe
/// the exact circle without introducing a square root into the controls.
pub fn sketch_quarter_arc(
    centre: [f64; 2],
    start: [f64; 2],
    end: [f64; 2],
) -> Result<Vec<[f64; 3]>> {
    let mut spans = sketch_arc_spans(centre, start, end)?;
    if spans.len() != 1 {
        return Err("sketch_arc_requires_counterclockwise_quarter_turn");
    }
    Ok(spans.remove(0))
}

/// Split a non-closed counterclockwise sweep into exact rational quarters.
/// Test the endpoints on the quantized grid, without rounding an angle.
pub fn sketch_arc_spans(
    centre: [f64; 2],
    start: [f64; 2],
    end: [f64; 2],
) -> Result<Vec<Vec<[f64; 3]>>> {
    let scale =
        crate::tolerance::QUANTUM.denominator as f64 / crate::tolerance::QUANTUM.numerator as f64;
    let point = |p: [f64; 2]| -> Result<[i64; 2]> {
        Ok([
            grid_coordinate(p[0] * scale)?,
            grid_coordinate(p[1] * scale)?,
        ])
    };
    // Intermediate tangency controls can exceed the input coordinate
    // budget even when both supplied endpoints fit it.
    let c = point(centre)?.map(i128::from);
    let a = point(start)?.map(i128::from);
    let b = point(end)?.map(i128::from);
    let mut u = [0, 1].map(|i| a[i] - c[i]);
    let control = |p: [i128; 2], w: f64| [p[0] as f64 / scale * w, p[1] as f64 / scale * w, w];
    let mut spans = Vec::new();
    if a != c && a != b {
        for _ in 0..3 {
            let v = [-u[1], u[0]];
            let at = |d: [i128; 2]| [0, 1].map(|i| c[i] + d[i]);
            let next = at(v);
            let mid = [0, 1].map(|i| u[i] + v[i]);
            spans.push(vec![
                control(at(u), 1.),
                control(at(mid), 1.),
                control(next, 2.),
            ]);
            if next == b {
                return Ok(spans);
            }
            u = v;
        }
    }
    Err("sketch_arc_requires_counterclockwise_quarter_turn")
}

fn affine(h: &[i64; 3]) -> [Q; 2] {
    let w = Q::from_integer(h[2].into());
    [0, 1].map(|k| Q::from_integer(h[k].into()) / &w)
}

fn reversed(row: &Row) -> Row {
    row.iter().rev().copied().collect()
}

/// Closed loops of spans chained by exactly equal end points (a span may be
/// reversed); each loop keeps the curve id of every span.
fn loops(rows: Vec<(Row, String)>) -> Result<Vec<Vec<(Row, String)>>> {
    let mut left = rows;
    let mut out = Vec::new();
    while !left.is_empty() {
        let mut chain = vec![left.remove(0)];
        loop {
            let end = affine(chain.last().unwrap().0.last().unwrap());
            if end == affine(&chain[0].0[0]) {
                break;
            }
            let next = left
                .iter()
                .position(|(r, _)| affine(&r[0]) == end || affine(r.last().unwrap()) == end);
            let Some(k) = next else {
                return Err("sketch_input_open_loop");
            };
            let (row, id) = left.remove(k);
            let row = if affine(&row[0]) == end {
                row
            } else {
                reversed(&row)
            };
            chain.push((row, id));
        }
        out.push(chain);
    }
    Ok(out)
}

/// Twice the signed area of the polygon of the loop's span ends.
fn area2(chain: &[(Row, String)]) -> Q {
    let points: Vec<[Q; 2]> = chain.iter().map(|(r, _)| affine(&r[0])).collect();
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (&points[i], &points[(i + 1) % n]);
            &a[0] * &b[1] - &a[1] * &b[0]
        })
        .fold(Q::zero(), |s, v| s + v)
}

fn entity(id: String, row: &Row) -> Json {
    let degree = row.len() - 1;
    let n = |v: i64| Json::Number(v.to_string());
    object([
        ("id", Json::String(id)),
        ("degree", n(degree as i64)),
        (
            "knots",
            Json::Array(
                (0..2 * (degree + 1))
                    .map(|i| n(i64::from(i > degree)))
                    .collect(),
            ),
        ),
        (
            "controls",
            Json::Array(row.iter().map(|h| Json::Array(h.map(n).to_vec())).collect()),
        ),
    ])
}

/// A loop as a contour: one entity per span, named by its curve id (with
/// `#k` when the curve has several spans in the loop), starting at a curve
/// boundary.
fn contour(id: String, chain: &[(Row, String)]) -> Json {
    let n = chain.len();
    let start = (0..n)
        .find(|&i| chain[(i + n - 1) % n].1 != chain[i].1)
        .unwrap_or(0);
    let ordered: Vec<&(Row, String)> = (0..n).map(|k| &chain[(start + k) % n]).collect();
    let mut entities = Vec::new();
    let mut k = 0;
    for (i, (row, curve)) in ordered.iter().enumerate() {
        let count = ordered.iter().filter(|(_, c)| c == curve).count();
        let name = if count == 1 {
            curve.clone()
        } else {
            if i == 0 || ordered[i - 1].1 != *curve {
                k = 0;
            }
            k += 1;
            format!("{curve}#{k}")
        };
        entities.push(entity(name, row));
    }
    object([
        ("id", Json::String(id)),
        ("nurbs_entities", Json::Array(entities)),
    ])
}

/// The recipe of the sketch spans (homogeneous `(x w, y w, w)` in sketch
/// millimetres, one curve id per span) extruded by `height_mm` from the
/// sketch plane: the loop of largest area is the outline, the others are
/// through holes. `name` prefixes the contour and operation ids.
pub fn section_recipe_from_spans(
    spans: &[Vec<[f64; 3]>],
    curve_ids: &[String],
    height_mm: f64,
    name: &str,
) -> Result<Json> {
    if spans.len() != curve_ids.len() || spans.is_empty() {
        return Err("sketch_input_entity_count_mismatch");
    }
    let q = crate::tolerance::QUANTUM;
    let height = (height_mm * q.denominator as f64 / q.numerator as f64).round();
    if !(height.is_finite() && height >= 1.0 && height < 1e15) {
        return Err("sketch_input_invalid_height");
    }
    let rows = spans
        .iter()
        .zip(curve_ids)
        .map(|(s, id)| Ok((quantize(s)?, id.clone())))
        .collect::<Result<Vec<_>>>()?;
    let mut chains = loops(rows)?;
    let outer = (0..chains.len())
        .max_by(|&a, &b| area2(&chains[a]).abs().cmp(&area2(&chains[b]).abs()))
        .ok_or("sketch_input_no_loop")?;
    let outer = chains.remove(outer);
    let operations = chains
        .iter()
        .enumerate()
        .map(|(k, chain)| {
            let Json::Object(mut fields) = contour(format!("{name}-hole{}", k + 1), chain) else {
                unreachable!()
            };
            fields.insert("operation".into(), Json::String("remove".into()));
            fields.insert(
                "operation_id".into(),
                Json::String(format!("{name}-hole{}-op", k + 1)),
            );
            fields.insert(
                "z_interval_mm".into(),
                Json::Array(vec![
                    Json::Number("0".into()),
                    Json::Number(format!("{}e-{}", height as i64, exponent(q.denominator)?)),
                ]),
            );
            Ok(Json::Object(fields))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(object([
        ("family", Json::String("sketch_layers_v2".into())),
        ("base_operation_id", Json::String(format!("{name}-op"))),
        ("outer", contour(format!("{name}-outline"), &outer)),
        ("operations", Json::Array(operations)),
        (
            "height_mm",
            Json::Number(format!("{}e-{}", height as i64, exponent(q.denominator)?)),
        ),
    ]))
}

/// A finite or through cut from one closed section loop, in the stock's XY
/// coordinates. Axial endpoints are integers on the host quantization grid.
pub(super) fn profile_cut_operation(
    spans: &[Vec<[f64; 3]>],
    ids: &[String],
    name: &str,
    height: f64,
    depth: f64,
    upper: bool,
) -> Result<Json> {
    if name.is_empty()
        || ids.iter().any(String::is_empty)
        || spans.len() != ids.len()
        || spans.is_empty()
        || spans.iter().any(|s| s.len() < 2)
    {
        return Err("profile_cut_invalid_sketch");
    }
    let scale = crate::tolerance::QUANTUM.denominator;
    let ticks = |mm: f64| -> Result<i64> {
        let x = (mm * scale as f64 / crate::tolerance::QUANTUM.numerator as f64).round();
        if !x.is_finite() || !(1.0..1e15).contains(&x) {
            return Err("profile_cut_invalid_depth");
        }
        Ok(x as i64)
    };
    let h = ticks(height)?;
    let d = ticks(depth)?.min(h);
    let extent = if upper { [h - d, h] } else { [0, d] };
    let Json::Object(mut op) = closed_profile_from_spans(spans, ids, name)? else {
        unreachable!()
    };
    let e = exponent(scale)?;
    op.insert("operation".into(), Json::String("remove".into()));
    op.insert("operation_id".into(), Json::String(format!("{name}-op")));
    op.insert(
        "z_interval_mm".into(),
        Json::Array(extent.map(|v| Json::Number(format!("{v}e-{e}"))).to_vec()),
    );
    Ok(Json::Object(op))
}

/// Decimal exponent of a power-of-ten quantum denominator.
pub(super) fn exponent(denominator: i128) -> Result<u32> {
    let mut d = denominator;
    let mut e = 0;
    while d > 1 && d % 10 == 0 {
        d /= 10;
        e += 1;
    }
    if d != 1 {
        return Err("sketch_input_quantum_not_decimal");
    }
    Ok(e)
}

/// Convert one authored closed sketch loop into the exact persisted section contour.
pub fn closed_profile_from_spans(
    spans: &[Vec<[f64; 3]>],
    ids: &[String],
    name: &str,
) -> Result<Json> {
    if name.is_empty()
        || spans.is_empty()
        || ids.iter().any(String::is_empty)
        || spans.len() != ids.len()
        || spans.iter().any(|s| s.len() < 2)
    {
        return Err("profile_cut_invalid_sketch");
    }
    let rows = spans
        .iter()
        .zip(ids)
        .map(|(s, id)| Ok((quantize(s)?, id.clone())))
        .collect::<Result<Vec<_>>>()?;
    let chains = loops(rows)?;
    let [chain] = chains.as_slice() else {
        return Err("profile_cut_needs_one_closed_contour");
    };
    Ok(contour(name.to_owned(), chain))
}

/// Place a fresh XY section at a signed start elevation. A rigid translation
/// preserves the determinant, interface maps and material coverage. This is
/// a static import, never an edit of an existing history.
pub fn placed_section(recipe: &Json, start_mm: f64) -> Result<crate::nurbs_body::NurbsBody> {
    let q = crate::tolerance::QUANTUM;
    let ticks = grid_coordinate(start_mm * q.denominator as f64 / q.numerator as f64)?;
    let dz = Q::new(
        (i128::from(ticks) * q.numerator).into(),
        q.denominator.into(),
    );
    let mut body = super::native_body_rings(recipe)?;
    if !body.embedded_edges.is_empty() {
        return Err("placed_section_embedded_edges");
    }
    for parent in &mut body.parents {
        let net = parent
            .controls
            .iter()
            .map(|p| {
                let mut h = p.map(|x| Q::from_integer(x.into()));
                h[2] = &h[2] + &dz * &h[3];
                h
            })
            .collect::<Vec<_>>();
        parent.controls = crate::exact::vector::encode_homogeneous_q(&net)?;
    }
    body.validate_interface_orientation()?;
    Ok(body)
}
