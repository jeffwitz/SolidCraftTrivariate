//! Vertical edge treatments as section operations (owner decision B,
//! `docs/plans/2026-12-05-few-patch-edge-treatments.md`).
//!
//! A fillet or a chamfer of a vertical design edge replaces the corner of
//! the section contour between two consecutive straight sketch entities by
//! the exact profile of `local_edge_span_profile`; the two entities are
//! shortened to the exact contacts. The contour is written as NURBS
//! entities, so the result is again a `sketch_layers_v2` recipe that the
//! few-patch planner re-plans with its usual rules.

use crate::edge_ops::EdgeOperation;
use crate::json::{object, Json};
use crate::local_edge_span_profile::{
    construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
    ProfileOperation, ProfileRefusal, RationalLength, TangentSegment, Vector2,
};
use num_integer::Integer;

type Result<T> = std::result::Result<T, &'static str>;
type Homogeneous = [i128; 3];

/// The corner between entity `first` (ending there) and entity `second`
/// (starting there) of the contour whose recipe loop id is `contour`.
pub struct VertexTreatment<'a> {
    pub contour: &'a str,
    pub first: &'a str,
    pub second: &'a str,
    pub operation: EdgeOperation,
}

struct Entity {
    id: String,
    controls: Vec<Homogeneous>,
    /// Lineage record of a treated vertex profile, kept on rewrite.
    corner_treatment: Option<Json>,
}

fn number(v: &Json) -> Result<i128> {
    v.number::<i128>()
}

/// The contour as entities (a polygon becomes degree-1 entities).
fn entities(contour: &Json) -> Result<Vec<Entity>> {
    if let Ok(list) = contour.field("nurbs_entities") {
        return list
            .items()?
            .iter()
            .map(|e| {
                let degree: usize = e.field("degree")?.number()?;
                let knots = e.field("knots")?.items()?;
                // Only single-span (clamped Bézier) entities are rewritten.
                if knots.len() != 2 * (degree + 1) {
                    return Err("section_treatment_multi_span_entity");
                }
                let controls = e
                    .field("controls")?
                    .items()?
                    .iter()
                    .map(|c| {
                        let c = c.items()?;
                        Ok([number(&c[0])?, number(&c[1])?, number(&c[2])?])
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(Entity {
                    id: e.field("id")?.text()?.to_owned(),
                    controls,
                    corner_treatment: e.field("corner_treatment").ok().cloned(),
                })
            })
            .collect();
    }
    let vertices = contour.field("vertices")?.items()?;
    let ids = contour.field("entity_ids")?.items()?;
    let n = vertices.len();
    (0..n)
        .map(|i| {
            let point = |k: usize| -> Result<Homogeneous> {
                let p = vertices[k % n].items()?;
                Ok([number(&p[0])?, number(&p[1])?, 1])
            };
            Ok(Entity {
                id: ids[i].text()?.to_owned(),
                controls: vec![point(i)?, point(i + 1)?],
                corner_treatment: None,
            })
        })
        .collect()
}

fn primitive(h: Homogeneous) -> Homogeneous {
    let g = h[0].gcd(&h[1]).gcd(&h[2]);
    let g = if h[2] < 0 { -g } else { g };
    h.map(|v| v / g)
}

fn same_point(a: &Homogeneous, b: &Homogeneous) -> bool {
    primitive(*a) == primitive(*b)
}

/// Integer affine point of a homogeneous control, if it is one.
fn integer_point(h: &Homogeneous) -> Option<Point2> {
    (h[0] % h[2] == 0 && h[1] % h[2] == 0).then(|| Point2 {
        x: h[0] / h[2],
        y: h[1] / h[2],
    })
}

/// Primitive integer direction from the corner towards `h`.
fn direction(corner: Point2, h: &Homogeneous) -> Result<Vector2> {
    let x = h[0] - corner.x * h[2];
    let y = h[1] - corner.y * h[2];
    let g = x.gcd(&y);
    if g == 0 {
        return Err("section_treatment_degenerate_edge");
    }
    let s = if h[2] < 0 { -g } else { g };
    Ok(Vector2 { x: x / s, y: y / s })
}

/// A straight entity: every control is collinear with its ends.
fn straight(e: &Entity) -> bool {
    let (a, b) = (e.controls[0], *e.controls.last().unwrap());
    e.controls.iter().all(|c| {
        // det([a; b; c]) == 0 in homogeneous coordinates.
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
            == 0
    })
}

/// `t` in `(0, 1)` for which `point = (1 - t) a + t b` on a segment.
fn strictly_inside(a: &Homogeneous, b: &Homogeneous, point: &Homogeneous) -> bool {
    use num_rational::Ratio;
    let affine = |h: &Homogeneous| [Ratio::new(h[0], h[2]), Ratio::new(h[1], h[2])];
    let (a, b, p) = (affine(a), affine(b), affine(point));
    let d = [b[0] - a[0], b[1] - a[1]];
    let v = [p[0] - a[0], p[1] - a[1]];
    let dot = v[0] * d[0] + v[1] * d[1];
    let len = d[0] * d[0] + d[1] * d[1];
    v[0] * d[1] == v[1] * d[0] && dot > Ratio::from_integer(0) && dot < len
}

/// A straight segment with one common weight, so that its parameter is
/// linear (both ends share the denominator of their affine coordinates).
fn segment(a: &Homogeneous, b: &Homogeneous) -> [Homogeneous; 2] {
    let (a, b) = (primitive(*a), primitive(*b));
    let w = a[2].lcm(&b[2]);
    [a.map(|v| v * (w / a[2])), b.map(|v| v * (w / b[2]))]
}

fn entity_json(id: &str, controls: &[Homogeneous], corner_treatment: Option<Json>) -> Result<Json> {
    let degree = controls.len() - 1;
    let g = controls.iter().flatten().fold(0i128, |g, v| g.gcd(v));
    let rows = controls
        .iter()
        .map(|h| {
            let values = h
                .iter()
                .map(|v| {
                    i64::try_from(v / g)
                        .map(|v| Json::Number(v.to_string()))
                        .map_err(|_| "section_treatment_coefficient_overflow")
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(Json::Array(values))
        })
        .collect::<Result<Vec<_>>>()?;
    let knots = (0..2 * (degree + 1))
        .map(|i| Json::Number(usize::from(i > degree).to_string()))
        .collect();
    let mut entity = object([
        ("id", Json::String(id.into())),
        ("degree", Json::Number(degree.to_string())),
        ("knots", Json::Array(knots)),
        ("controls", Json::Array(rows)),
    ]);
    if let (Some(record), Json::Object(fields)) = (corner_treatment, &mut entity) {
        fields.insert("corner_treatment".into(), record);
    }
    Ok(entity)
}

/// The operation in coordinates scaled by `k`.
fn profile_operation(operation: EdgeOperation, k: i128) -> ProfileOperation {
    let length =
        |m: crate::edge_ops::RationalMeasure| RationalLength::new(m.numerator * k, m.denominator);
    match operation {
        EdgeOperation::Fillet { radius_mm } => ProfileOperation::Fillet {
            radius: length(radius_mm),
        },
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => ProfileOperation::Chamfer {
            distance_first: length(setback_first_mm),
            distance_second: length(setback_second_mm),
        },
    }
}

/// The recipe with the corner treated, or a refusal (recipe unchanged).
pub fn treat_vertex(recipe: &Json, treatment: &VertexTreatment) -> Result<Json> {
    let outer = recipe.field("outer")?;
    let is_outer = outer.field("id")?.text()? == treatment.contour;
    let Json::Object(mut fields) = recipe.clone() else {
        return Err("section_treatment_recipe");
    };
    let (contour, slot): (Json, Option<usize>) = if is_outer {
        (outer.clone(), None)
    } else {
        let ops = recipe.field("operations")?.items()?;
        let k = ops
            .iter()
            .position(|op| op.field("id").and_then(Json::text) == Ok(treatment.contour))
            .ok_or("section_treatment_unknown_contour")?;
        (ops[k].clone(), Some(k))
    };
    let mut list = entities(&contour)?;
    let n = list.len();
    let i = list
        .iter()
        .position(|e| e.id == treatment.first)
        .ok_or("section_treatment_unknown_entity")?;
    let j = (i + 1) % n;
    if list[j].id != treatment.second {
        return Err("section_treatment_entities_not_consecutive");
    }
    if !straight(&list[i]) || !straight(&list[j]) {
        return Err("section_treatment_curved_rail_unsupported");
    }
    let corner_h = *list[i].controls.last().unwrap();
    if !same_point(&corner_h, &list[j].controls[0]) {
        return Err("section_treatment_open_corner");
    }
    // The profile construction works on integer corners: compute in
    // coordinates scaled by the corner's denominator `k` (exact similarity),
    // then map back by multiplying the weights by `k`.
    let k = primitive(corner_h)[2];
    let up = |h: &Homogeneous| [h[0] * k, h[1] * k, h[2]];
    // Back to millimetres: weights times `k`, never normalized per control
    // (the relative weights of a rational profile carry its shape).
    let down = |h: &Homogeneous| [h[0], h[1], h[2] * k];
    let corner = integer_point(&primitive(up(&corner_h))).ok_or("section_treatment_corner")?;
    let first_dir = direction(corner, &up(&list[i].controls[0]))?;
    let second_dir = direction(corner, &up(list[j].controls.last().unwrap()))?;
    // The profile lies in the smaller wedge between the two rails: removed
    // material at a convex corner, added material at a reentrant one.
    let material = if first_dir.x * second_dir.y - first_dir.y * second_dir.x > 0 {
        MaterialOrientation::LeftOfFirstRail
    } else {
        MaterialOrientation::RightOfFirstRail
    };
    let rail = |name: &str, direction| TangentSegment {
        name: name.into(),
        corner,
        direction,
        extent: None,
    };
    let profile = construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: rail(treatment.first, first_dir),
        second: rail(treatment.second, second_dir),
        operation: profile_operation(treatment.operation, k),
        material,
    })
    .map_err(|e| match e {
        ProfileRefusal::IrrationalUnitDirection => "section_treatment_irrational_edge_direction",
        ProfileRefusal::ParallelRails => "section_treatment_flat_corner",
        _ => "section_treatment_profile_refused",
    })?;
    let contact = |name: &str| {
        profile
            .contact_rails
            .iter()
            .find(|r| r.name == name)
            .map(|r| r.endpoint)
            .ok_or("section_treatment_profile_contacts")
    };
    let (c1, c2) = (
        &down(&contact(treatment.first)?),
        &down(&contact(treatment.second)?),
    );
    let start = list[i].controls[0];
    let end = *list[j].controls.last().unwrap();
    if !strictly_inside(&start, &corner_h, c1) || !strictly_inside(&corner_h, &end, c2) {
        return Err("section_treatment_size_exceeds_edge");
    }
    let mut controls: Vec<Homogeneous> = profile.controls.iter().map(|h| down(h)).collect();
    if !same_point(&controls[0], c1) {
        controls.reverse();
    }
    let kind = match treatment.operation {
        EdgeOperation::Fillet { .. } => "fillet",
        EdgeOperation::Chamfer { .. } => "chamfer",
    };
    let profile_id = format!("{}|{}/{kind}", treatment.first, treatment.second);
    let lineage = object([
        (
            "between",
            Json::Array(vec![
                Json::String(treatment.first.into()),
                Json::String(treatment.second.into()),
            ]),
        ),
        ("operation", Json::String(kind.into())),
    ]);
    let mut rewritten = Vec::with_capacity(n + 1);
    for (k, e) in list.drain(..).enumerate() {
        if k == i {
            rewritten.push(entity_json(
                &e.id,
                &segment(&start, c1),
                e.corner_treatment.clone(),
            )?);
            rewritten.push(entity_json(&profile_id, &controls, Some(lineage.clone()))?);
        } else if k == j {
            rewritten.push(entity_json(
                &e.id,
                &segment(c2, &end),
                e.corner_treatment.clone(),
            )?);
        } else {
            rewritten.push(entity_json(&e.id, &e.controls, e.corner_treatment.clone())?);
        }
    }
    let Json::Object(mut contour_fields) = contour else {
        return Err("section_treatment_contour");
    };
    contour_fields.remove("vertices");
    contour_fields.remove("entity_ids");
    contour_fields.insert("nurbs_entities".into(), Json::Array(rewritten));
    let contour = Json::Object(contour_fields);
    match slot {
        None => {
            fields.insert("outer".into(), contour);
        }
        Some(k) => {
            let Some(Json::Array(ops)) = fields.get_mut("operations") else {
                return Err("section_treatment_recipe");
            };
            ops[k] = contour;
        }
    }
    Ok(Json::Object(fields))
}
