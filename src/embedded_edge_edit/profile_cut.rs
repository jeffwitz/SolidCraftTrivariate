//! Through-cuts from a cap face of a prepared native operand.
//!
//! A closed planar profile drawn on the top or bottom cap of a sketch-layer
//! body and cut through its whole height is a new `remove` operation of the
//! section recipe. The source is rebuilt with that operation, prepared with
//! the operand's policy, and every recorded edge treatment is replayed on the
//! new parents (`history::rebase`). Treatments are addressed by design-face
//! pairs, which the new operation does not rename. Host coordinates are
//! quantized to `QUANTUM`, and joints that are tangent within `QUANTUM` are
//! made exactly tangent; the construction is exact on that input.

use super::*;
use crate::{json::object, tolerance::QUANTUM};

/// A closed profile in a sketch frame, as rational Bézier spans with
/// homogeneous `(x w, y w, w)` controls in sketch millimetres.
pub struct CapThroughCut<'a> {
    pub spans: &'a [Vec<[f64; 3]>],
    /// `[origin, x axis, y axis, outward normal of the support face]`.
    pub frame: [[f64; 3]; 4],
    pub depth_mm: f64,
    /// Stable host entity identity of each span (one per span).
    pub entity_ids: &'a [String],
    /// Identity of the new recipe operation (unique in the section).
    pub cut_id: &'a str,
}

const SOURCE_FIELDS: [&str; 4] = ["base_operation_id", "outer", "operations", "height_mm"];

fn refuse(code: RefusalCode, message: &str) -> RequestFailure {
    error(code, message)
}

fn quantum(value: f64) -> Result<i64> {
    let scaled = value * QUANTUM.denominator as f64 / QUANTUM.numerator as f64;
    if !scaled.is_finite() || scaled.abs() >= i64::MAX as f64 / 4.0 {
        return Err(refuse(
            RefusalCode::ArithmeticOverflow,
            "profile coordinate outside the quantized range",
        ));
    }
    Ok(scaled.round() as i64)
}

/// A world control: exact affine point and weight, from the quantized
/// homogeneous host triple.
#[derive(Clone)]
struct Control {
    point: [Q; 2],
    weight: Q,
}

type Q = num_rational::BigRational;

fn rational(numerator: i64) -> Q {
    Q::new(
        (numerator as i128 * QUANTUM.numerator as i128).into(),
        (QUANTUM.denominator as i128).into(),
    )
}

/// World controls of one span: the frame applied to the host homogeneous
/// triples, each component quantized to `QUANTUM`.
fn world_controls(span: &[[f64; 3]], frame: &[[f64; 3]; 4]) -> Result<Vec<Control>> {
    let [origin, x, y, _] = frame;
    span.iter()
        .map(|&[u, v, w]| {
            let h = [0, 1].map(|k| w * origin[k] + u * x[k] + v * y[k]);
            let (hx, hy, hw) = (quantum(h[0])?, quantum(h[1])?, quantum(w)?);
            if hw <= 0 {
                return Err(refuse(
                    RefusalCode::UnsupportedEdgeClass,
                    "profile weights must be positive",
                ));
            }
            let weight = rational(hw);
            Ok(Control {
                point: [rational(hx) / &weight, rational(hy) / &weight],
                weight,
            })
        })
        .collect()
}

/// Restore exact tangency at the joints that the host curve has within one
/// quantum: quantizing both sides of a G1 joint independently leaves a
/// spurious crease, which the kernel would treat as a sharp edge.
///
/// Only joints between polynomial spans of degree at least 3 with unit
/// weights are changed (their inner controls are not shared and lie on the
/// quantum grid). The tangent slope is replaced by the simplest rational
/// within `APPROX / (2 L)` of the host slope (`L` the longer tangent arm),
/// giving a small primitive grid vector `v`; the two inner controls move to
/// `P - a v` and `P + b v` with integers `a, b >= 1`. Each moves by at most
/// `APPROX / 2 + |v| / 2`, and the curve by no more than its controls.
fn restore_tangency(spans: &mut [Vec<Control>]) {
    // Grid units per millimetre.
    let unit = Q::new(
        (QUANTUM.denominator as i128).into(),
        (QUANTUM.numerator as i128).into(),
    );
    let one = Q::from_integer(1.into());
    let grid = |c: &Control| -> Option<[i128; 2]> {
        if c.weight != one {
            return None;
        }
        let x = &c.point[0] * &unit;
        let y = &c.point[1] * &unit;
        (x.is_integer() && y.is_integer())
            .then(|| [x, y].map(|q| i128::try_from(q.to_integer()).unwrap_or(i128::MAX)))
    };
    let approx = (crate::tolerance::APPROX.numerator * QUANTUM.denominator) as f64
        / (crate::tolerance::APPROX.denominator * QUANTUM.numerator) as f64;
    let n = spans.len();
    for i in 0..n {
        let next = (i + 1) % n;
        let (before, after) = (spans[i].len(), spans[next].len());
        if before < 4 || after < 4 {
            continue;
        }
        let (Some(p), Some(c), Some(d)) = (
            grid(&spans[next][0]),
            grid(&spans[i][before - 2]),
            grid(&spans[next][1]),
        ) else {
            continue;
        };
        let e = [p[0] - c[0], p[1] - c[1]];
        let f = [d[0] - p[0], d[1] - p[1]];
        let cross = e[0] * f[1] - e[1] * f[0];
        let dot = e[0] * f[0] + e[1] * f[1];
        let (le, lf) = (
            ((e[0] * e[0] + e[1] * e[1]) as f64).sqrt(),
            ((f[0] * f[0] + f[1] * f[1]) as f64).sqrt(),
        );
        // Tangent within one quantum (distance of d from the line c P).
        if cross == 0 || dot <= 0 || (cross as f64).abs() > le {
            continue;
        }
        let direction = [
            e[0] as f64 / le + f[0] as f64 / lf,
            e[1] as f64 / le + f[1] as f64 / lf,
        ];
        let (major, minor) = if direction[0].abs() >= direction[1].abs() {
            (0, 1)
        } else {
            (1, 0)
        };
        let slope = direction[minor] / direction[major];
        let window = approx / (2.0 * le.max(lf));
        let bound = |v: f64| Q::from_float(v);
        let (Some(lo), Some(hi)) = (bound(slope - window), bound(slope + window)) else {
            continue;
        };
        let Some(r) = crate::exact::simplest_rational_between(&lo, &hi) else {
            continue;
        };
        let (Ok(num), Ok(den)) = (i128::try_from(r.numer()), i128::try_from(r.denom())) else {
            continue;
        };
        let sign = if direction[major] < 0.0 { -1 } else { 1 };
        let mut v = [0i128; 2];
        v[major] = sign * den;
        v[minor] = sign * num;
        let v2 = v[0] * v[0] + v[1] * v[1];
        let a = ((e[0] * v[0] + e[1] * v[1]) as f64 / v2 as f64)
            .round()
            .max(1.0) as i128;
        let b = ((f[0] * v[0] + f[1] * v[1]) as f64 / v2 as f64)
            .round()
            .max(1.0) as i128;
        let point =
            |x: i128, y: i128| -> [Q; 2] { [x, y].map(|k| Q::new(k.into(), 1.into()) / &unit) };
        spans[i][before - 2].point = point(p[0] - a * v[0], p[1] - a * v[1]);
        spans[next][1].point = point(p[0] + b * v[0], p[1] + b * v[1]);
    }
}

/// One clamped Bézier entity with integer homogeneous controls.
fn entity(span: &[Control]) -> Result<Json> {
    use num_integer::Integer;
    let homogeneous: Vec<[Q; 3]> = span
        .iter()
        .map(|c| {
            [
                &c.point[0] * &c.weight,
                &c.point[1] * &c.weight,
                c.weight.clone(),
            ]
        })
        .collect();
    let scale = homogeneous
        .iter()
        .flatten()
        .fold(num_bigint::BigInt::from(1), |l, q| l.lcm(q.denom()));
    let controls = homogeneous
        .iter()
        .map(|h| {
            let values = h
                .iter()
                .map(|q| {
                    i64::try_from((q * Q::from_integer(scale.clone())).to_integer())
                        .map(|v| Json::Number(v.to_string()))
                        .map_err(|_| {
                            refuse(
                                RefusalCode::ArithmeticOverflow,
                                "profile controls exceed the stored integer range",
                            )
                        })
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(Json::Array(values))
        })
        .collect::<Result<Vec<_>>>()?;
    let degree = span.len() - 1;
    let knots = (0..2 * span.len())
        .map(|i| Json::Number(usize::from(i > degree).to_string()))
        .collect();
    Ok(object([
        ("degree", Json::Number(degree.to_string())),
        ("knots", Json::Array(knots)),
        ("controls", Json::Array(controls)),
    ]))
}

/// The cap plane and the depth admit a cut through the whole height.
fn check_frame(cut: &CapThroughCut, height: i64) -> Result<()> {
    let unit = quantum(1.0)?;
    let [origin, _, _, normal] = &cut.frame;
    let n = [
        quantum(normal[0])?,
        quantum(normal[1])?,
        quantum(normal[2])?,
    ];
    let z = quantum(origin[2])?;
    let cap =
        (n[0] == 0 && n[1] == 0) && ((n[2] == unit && z == height) || (n[2] == -unit && z == 0));
    if !cap {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "a native cut on this body must start on its top or bottom cap",
        ));
    }
    if quantum(cut.depth_mm)? < height {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "only a through-cut of the whole height is implemented on this body",
        ));
    }
    Ok(())
}

fn source_recipe(source: &Json, operation: Json, cut_id: &str) -> Result<Json> {
    let invalid = |e: &'static str| refuse(RefusalCode::OperandNotNative, e);
    let mut fields = BTreeMap::new();
    fields.insert("family".to_owned(), Json::String("sketch_layers_v2".into()));
    for key in SOURCE_FIELDS {
        fields.insert(key.to_owned(), source.field(key).map_err(invalid)?.clone());
    }
    let Some(Json::Array(operations)) = fields.get_mut("operations") else {
        return Err(invalid("section operations are missing"));
    };
    if operations
        .iter()
        .any(|op| op.field("id").and_then(Json::text) == Ok(cut_id))
    {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "this sketch already cut the body",
        ));
    }
    operations.push(operation);
    Ok(Json::Object(fields))
}

/// Cut a closed profile through a prepared sketch-layer operand from one of
/// its caps and replay its edge treatments. The input is unchanged on refusal.
pub fn cut_through_cap(model: &Json, cut: &CapThroughCut) -> Result<Json> {
    if !is_operand(model) {
        return Err(refuse(
            RefusalCode::OperandNotNative,
            "not a prepared native operand",
        ));
    }
    let source = model
        .field("source_model")
        .map_err(|e| refuse(RefusalCode::OperandNotNative, e))?;
    if source.field("schema").and_then(Json::text) != Ok("sketch_layers_v2") {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "only sketch-layer sections accept a native through-cut",
        ));
    }
    let height_mm: i64 = source
        .field("height_mm")
        .and_then(Json::number)
        .map_err(|e| refuse(RefusalCode::OperandNotNative, e))?;
    let height = quantum(height_mm as f64)?;
    check_frame(cut, height)?;
    if cut.spans.is_empty() || cut.entity_ids.len() != cut.spans.len() {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "the profile needs one stable entity identity per span",
        ));
    }
    if cut.spans.iter().any(|span| span.len() < 2) {
        return Err(refuse(
            RefusalCode::UnsupportedEdgeClass,
            "degenerate profile span",
        ));
    }
    let mut controls = cut
        .spans
        .iter()
        .map(|span| world_controls(span, &cut.frame))
        .collect::<Result<Vec<_>>>()?;
    restore_tangency(&mut controls);
    let mut entities = Vec::with_capacity(cut.spans.len());
    let mut counts = BTreeMap::<&str, usize>::new();
    for (span, name) in controls.iter().zip(cut.entity_ids) {
        let index = counts.entry(name).or_default();
        let Json::Object(mut fields) = entity(span)? else {
            unreachable!("entity returns an object");
        };
        fields.insert(
            "id".into(),
            Json::String(format!("{}-{name}-{index}", cut.cut_id)),
        );
        *index += 1;
        entities.push(Json::Object(fields));
    }
    let operation = object([
        ("id", Json::String(cut.cut_id.into())),
        ("operation_id", Json::String(format!("{}-op", cut.cut_id))),
        ("operation", Json::String("remove".into())),
        (
            "z_interval_mm",
            Json::Array(vec![
                Json::Number("0".into()),
                Json::Number(height_mm.to_string()),
            ]),
        ),
        ("nurbs_entities", Json::Array(entities)),
    ]);
    let recipe = source_recipe(source, operation, cut.cut_id)?;
    let rebuilt = crate::interchange::build(&recipe).map_err(|e| {
        refuse(
            RefusalCode::InteractionWithFeature,
            &format!("the profile is not admissible in this section: {e}"),
        )
    })?;
    history::rebase(model, &rebuilt)
}
