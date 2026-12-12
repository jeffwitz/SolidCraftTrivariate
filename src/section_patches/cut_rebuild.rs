//! Section-path inputs of a native definition that contains through cuts
//! (owner decision D10: reported rebuild of a cut that cannot be built
//! locally, only when its independence from the earlier treatments is
//! proven).
//!
//! Each through cut becomes a full-height `remove` operation of the recipe
//! (its exact circle as one rational quadratic NURBS entity, the cut's
//! contour, operation and entity ids, so its wall keeps the cut's semantic
//! identity), and each cap treatment a `CapTreatment` in request order.
//!
//! **Order.** The section path applies the recipe holes before every cap
//! treatment, so a cut that comes after some treatments is built before
//! them. That is the same solid only when the cut and those treatments do
//! not interact: a cap treatment of contour `G` with setback `s` reshapes
//! material only within distance `s` of `G` (plus `APPROX` when the
//! treatment surface of `G` is a certified approximation), and the cut
//! removes its full-height cylinder. If the closed disk of the cut is at a
//! positive distance from that band, each operation removes the same
//! material whether the other was applied before or not, so both orders
//! give the same solid. This is proven exactly for every treatment that
//! precedes the cut: every Bézier piece of the treated contour is strictly
//! outside the disk of radius `r + s (+ APPROX)` (Bernstein sign
//! certificate, `jacobian::circle_clearance`). Treatments after the cut keep
//! their requested order. Every contour is also proven strictly outside the
//! disk of radius `r` (the cut meets no wall); the native editor already
//! found an interior point of the material in the disk, so the disk lies in
//! the material.
//!
//! Refusals: `through_cut_meets_contour`, `through_cut_meets_treatment`,
//! `through_cut_independence_inconclusive`.

use super::caps::{sizes, CapTreatment};
use super::geometry::{exact_circle, H};
use super::jacobian::{circle_clearance, Clearance};
use super::native_history::{NativeRequest, ThroughCutRequest};
use crate::exact::bezier::Q;
use crate::json::{object, Json};
use num_integer::Integer;
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// A contour of the rebuilt recipe: its id and Bézier pieces.
struct Contour {
    id: String,
    pieces: Vec<Vec<H>>,
    /// Its treatment surface would be a certified approximation (a curved
    /// piece that is not an exact circular arc).
    approximated: bool,
}

fn contour(id: String, pieces: Vec<Vec<H>>) -> Contour {
    let approximated = pieces
        .iter()
        .any(|p| p.len() > 2 && exact_circle(p).is_none() && !straight(p));
    Contour {
        id,
        pieces,
        approximated,
    }
}

fn straight(piece: &[H]) -> bool {
    let a = super::geometry::affine(&piece[0]);
    let b = super::geometry::affine(piece.last().expect("piece"));
    let d = crate::exact::planar::sub(&b, &a);
    piece.iter().all(|h| {
        crate::exact::planar::cross2(
            &d,
            &crate::exact::planar::sub(&super::geometry::affine(h), &a),
        )
        .is_zero()
    })
}

/// The exact circle of a cut as four arcs with symmetric weights
/// `(1, cos(a/2), 1)`: the arc ends are the circle points at the doubled
/// angles of the rational half-angle vectors `(1, 0)`, `(3/5, 4/5)`,
/// `(0, 1)`, `(-4/5, 3/5)` (arcs of about 106 and 74 degrees), so every
/// weight is rational and every joint has weight 1 (the section planner
/// gauges each patch around its corners; unequal joint weights would need
/// a linear weight factor whose placement changes with the treated sides).
fn circle_arcs(centre: &[Q; 2], radius: &Q) -> Vec<Vec<H>> {
    let q = |n: i64, d: i64| Q::new(n.into(), d.into());
    let halves = [
        [q(1, 1), q(0, 1)],
        [q(3, 5), q(4, 5)],
        [q(0, 1), q(1, 1)],
        [q(-4, 5), q(3, 5)],
    ];
    let point = |h: &[Q; 2]| -> H {
        let (c, s) = (&h[0], &h[1]);
        [
            &centre[0] + radius * (c * c - s * s),
            &centre[1] + radius * q(2, 1) * s * c,
            Q::one(),
        ]
    };
    (0..4)
        .map(|k| {
            let a = &halves[k];
            // The last arc ends at the first point (half-angle vector
            // negated: the same circle point).
            let b = if k == 3 {
                [-halves[0][0].clone(), -halves[0][1].clone()]
            } else {
                halves[k + 1].clone()
            };
            let cd = &a[0] * &b[0] + &a[1] * &b[1];
            let cm = &a[0] * &b[0] - &a[1] * &b[1];
            let sm = &a[1] * &b[0] + &a[0] * &b[1];
            let middle = [
                &centre[0] * &cd + radius * cm,
                &centre[1] * &cd + radius * sm,
                cd,
            ];
            vec![point(a), middle, point(&b)]
        })
        .collect()
}

/// The recipe operation of a cut: one degree-2 NURBS entity with the four
/// quarter arcs (C0 joints, integer homogeneous controls in millimetres).
fn cut_operation(request: &ThroughCutRequest, height: &Json) -> Result<Json> {
    let arcs = circle_arcs(&request.cut.centre, &request.cut.radius);
    let mut controls: Vec<H> = Vec::new();
    for arc in &arcs {
        let skip = usize::from(!controls.is_empty());
        controls.extend(arc[skip..].iter().cloned());
    }
    let scale = controls
        .iter()
        .flatten()
        .fold(num_bigint::BigInt::one(), |l, q| l.lcm(q.denom()));
    let n = |v: i64| Json::Number(v.to_string());
    let rows = controls
        .iter()
        .map(|h| {
            let values = h
                .iter()
                .map(|q| {
                    i64::try_from((q * Q::from_integer(scale.clone())).to_integer())
                        .map(n)
                        .map_err(|_| "through_cut_rebuild_coefficients_exceed_storage")
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(Json::Array(values))
        })
        .collect::<Result<Vec<_>>>()?;
    let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(n).to_vec();
    let entity = object([
        ("id", Json::String(request.cut.entity.clone())),
        ("degree", n(2)),
        ("knots", Json::Array(knots)),
        ("controls", Json::Array(rows)),
    ]);
    Ok(object([
        ("id", Json::String(request.cut.contour.clone())),
        ("operation", Json::String("remove".into())),
        (
            "operation_id",
            Json::String(request.cut.operation_id.clone()),
        ),
        (
            "z_interval_mm",
            Json::Array(vec![Json::Number("0".into()), height.clone()]),
        ),
        ("nurbs_entities", Json::Array(vec![entity])),
    ]))
}

fn proven_outside(pieces: &[Vec<H>], centre: &[Q; 2], radius: &Q) -> Result<bool> {
    for piece in pieces {
        match circle_clearance(piece, centre, radius) {
            Clearance::Outside => {}
            Clearance::Meets => return Ok(false),
            Clearance::Inconclusive => return Err("through_cut_independence_inconclusive"),
        }
    }
    Ok(true)
}

/// The recipe with every cut of `requests` as a hole and the cap treatments
/// in request order, each cut proven independent of the treatments before
/// it. `contour_of` gives the recipe contour of a wall design feature.
pub(super) fn section_inputs(
    recipe: &Json,
    requests: &[NativeRequest],
    contour_of: impl Fn(&str) -> Result<String>,
) -> Result<(Json, Vec<CapTreatment>)> {
    let sketch = crate::curved_skeleton::parse_section(recipe)?;
    let pieces = |l: &crate::curved_skeleton::Loop| -> Vec<Vec<H>> {
        l.spans.iter().map(|s| s.controls.clone()).collect()
    };
    let mut contours = vec![contour(
        sketch.outer.recipe_id.clone(),
        pieces(&sketch.outer),
    )];
    contours.extend(
        sketch
            .operations
            .iter()
            .map(|op| contour(op.contour.recipe_id.clone(), pieces(&op.contour))),
    );
    let height = recipe.field("height_mm")?.clone();
    let mut operations = recipe.field("operations")?.items()?.to_vec();
    let mut caps = Vec::new();
    // Largest setback of the treatments so far, per contour id.
    let mut bands: Vec<(String, Q)> = Vec::new();
    for request in requests {
        if matches!(request,super::NativeOperation::CapTreatment{entities,..} if !entities.is_empty())
        {
            return Err("partial_cap_section_rebuild_unsupported");
        }
        if let Some((selection, operation)) = request.cap() {
            let contour = contour_of(&selection.wall_feature)?;
            let [a, b] = sizes(operation)?;
            let s = if a > b { a } else { b };
            match bands.iter_mut().find(|(c, _)| *c == contour) {
                Some((_, band)) if *band < s => *band = s,
                Some(_) => {}
                None => bands.push((contour.clone(), s)),
            }
            caps.push(CapTreatment {
                contour,
                upper: selection.upper,
                operation,
            });
            continue;
        }
        let cut = request.cut().ok_or("through_cut_rebuild_unknown_request")?;
        let (centre, radius) = (&cut.cut.centre, &cut.cut.radius);
        let approx = Q::new(
            crate::tolerance::APPROX.numerator.into(),
            crate::tolerance::APPROX.denominator.into(),
        );
        for c in &contours {
            if !proven_outside(&c.pieces, centre, radius)? {
                return Err("through_cut_meets_contour");
            }
            if let Some((_, band)) = bands.iter().find(|(id, _)| *id == c.id) {
                let mut reach = radius + band;
                if c.approximated {
                    reach += &approx;
                }
                if !proven_outside(&c.pieces, centre, &reach)? {
                    return Err("through_cut_meets_treatment");
                }
            }
        }
        operations.push(cut_operation(cut, &height)?);
        contours.push(Contour {
            id: cut.cut.contour.clone(),
            pieces: circle_arcs(centre, radius),
            approximated: false,
        });
    }
    let Json::Object(mut fields) = recipe.clone() else {
        return Err("through_cut_rebuild_recipe_not_object");
    };
    fields.insert("operations".into(), Json::Array(operations));
    Ok((Json::Object(fields), caps))
}

/// Whether a request list contains a through cut.
pub(super) fn has_cut(requests: &[NativeRequest]) -> bool {
    requests.iter().any(|r| r.cut().is_some())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each quarter arc lies exactly on the circle.
    #[test]
    fn quarter_arcs_are_exact_circles() {
        let c = [Q::new(7.into(), 3.into()), Q::new((-5).into(), 1024.into())];
        let r = Q::new(13.into(), 8.into());
        for arc in circle_arcs(&c, &r) {
            let (centre, radius) = exact_circle(&arc).expect("circle");
            assert_eq!(centre, c);
            assert_eq!(radius, r);
        }
    }
}
