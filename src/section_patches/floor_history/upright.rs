//! An upright straight edge of a prismatic operation is a corner of
//! its source loop. Trim both incident segments in one transaction
//! and send the modified loop through the ordinary arrangement builder.
use super::*;
use crate::{
    curved_skeleton::Span,
    exact::bezier::Q,
    nurbs_volume::rational,
    section_patches::{
        columns,
        geometry::affine,
        solidcraft_columns::{units::Frame, Feature},
    },
};
use num_traits::{One, Signed, Zero};
use std::collections::BTreeMap;

type P = [Q; 2];
fn h(p: P, w: i32) -> [Q; 3] {
    let w = Q::from_integer(w.into());
    [&p[0] * &w, &p[1] * &w, w]
}
fn direction(a: &P, b: &P) -> Result<P> {
    let delta = [0, 1].map(|i| &b[i] - &a[i]);
    if delta.iter().filter(|x| !x.is_zero()).count() != 1 {
        return Err("upright needs Cartesian segments");
    }
    Ok(delta.map(|x| x.signum()))
}
fn select(p: &Pick, f: &Feature, frame: &Frame) -> Result<P> {
    if p.owners.len() != 1 || !p.owners.contains(&f.id) {
        return Err("upright must belong to one extrusion");
    }
    let x = p.at.as_ref().ok_or("missing upright pick")?;
    let local = [0, 1, 2].map(|i| (&x[i] - &frame.origin[i]) / &frame.unit);
    if local[2] <= f.z[0] || local[2] >= f.z[1] {
        return Err("upright pick outside extrusion");
    }
    Ok([local[0].clone(), local[1].clone()])
}

fn trim(
    spans: &mut Vec<Span>,
    targets: &BTreeMap<P, &Pick>,
    op: &Finish,
    r: &Q,
) -> Result<Vec<String>> {
    let mut additions = BTreeMap::new();
    let mut found = BTreeSet::new();
    for i in 0..spans.len() {
        let j = (i + 1) % spans.len();
        let p = affine(&spans[j].controls[0]);
        let Some(pick) = targets.get(&p) else {
            continue;
        };
        if !found.insert(p.clone()) {
            return Err("ambiguous upright corner");
        }
        let ([a, b], [_, c]) = (spans[i].controls.as_slice(), spans[j].controls.as_slice()) else {
            return Err("upright needs two straight edges");
        };
        let (a, c) = (affine(a), affine(c));
        if affine(b) != p {
            return Err("disconnected corner");
        }
        let before = direction(&p, &a)?;
        let after = direction(&p, &c)?;
        let mut roles = BTreeSet::new();
        for d in 0..2 {
            let v = &before[d] + &after[d];
            if v.abs() != Q::one() {
                return Err("expected orthogonal edges");
            }
            roles.insert(format!(
                "{}{}",
                if v.is_positive() { "-" } else { "+" },
                ["x", "y"][d]
            ));
        }
        if pick
            .faces
            .iter()
            .map(|(_, r)| r.clone())
            .collect::<BTreeSet<_>>()
            != roles
        {
            return Err("stale incident faces");
        }
        let (u, v) = (
            [0, 1].map(|d| &p[d] + r * &before[d]),
            [0, 1].map(|d| &p[d] + r * &after[d]),
        );
        if direction(&u, &a)? != before || direction(&v, &c)? != after {
            return Err("finish exhausts adjacent segment");
        }
        spans[i].controls = vec![h(a, 1), h(u.clone(), 1)];
        spans[j].controls = vec![h(v.clone(), 1), h(c, 1)];
        let controls = if op.bevel {
            vec![h(u, 1), h(v, 1)]
        } else {
            vec![h(u, 1), h(p, 1), h(v, 2)]
        };
        additions.insert(
            i,
            Span {
                entity_id: format!("{}/trim-{i}", op.operation),
                source: None,
                controls,
                exact_line: op.bevel,
                corner_profile: false,
            },
        );
    }
    if found.len() != targets.len() {
        return Err("upright witness does not identify a source corner");
    }
    let names = additions.values().map(|s| s.entity_id.clone()).collect();
    for (i, s) in additions.into_iter().rev() {
        spans.insert(i + 1, s);
    }
    Ok(names)
}

pub(super) fn build(
    body: &WideNurbsBody,
    prefix: &Json,
    finish: &Finish,
    picks: &[Pick],
    retry: bool,
) -> Result<WideNurbsBody> {
    let (sharp, contacts) =
        columns::placed_cells_wide(prefix, None).map_err(|_| "missing upright operand")?;
    if &sharp.body != body || !contacts.is_empty() {
        return Err("stale or displaced upright operand");
    }
    for pick in picks {
        witness(body, pick)?;
    }
    let mut names = vec![];
    let (section, contacts) =
        columns::place_edited::<i128>(prefix, None, retry, |history, frame| {
            let f = history.last_mut().ok_or("missing upright feature")?;
            if f.loops.len() != 1 || f.selected != [true] {
                return Err("expected one active profile");
            }
            let mut targets = BTreeMap::new();
            for p in picks {
                if targets.insert(select(p, f, frame)?, p).is_some() {
                    return Err("repeated upright edge");
                }
            }
            names = trim(
                &mut f.loops[0].spans,
                &targets,
                finish,
                &(rational(finish.size) / &frame.unit),
            )?;
            Ok(())
        })
        .map_err(|_| "cannot certify selected uprights and their reconstructed section")?;
    if !contacts.is_empty() {
        return Err("upright edits require undisplaced contacts");
    }
    let mut result = section.body;
    let mut found = BTreeSet::new();
    for w in &mut result.boundary_regions {
        if let Ok(name) = w.lineage.field("sketch_entity_id").and_then(Json::text) {
            if names.iter().any(|id| id == name) {
                found.insert(name.to_owned());
                let Json::Object(lineage) = &mut w.lineage else {
                    return Err("missing upright lineage");
                };
                lineage.insert(
                    "operation_id".into(),
                    Json::String(finish.operation.clone()),
                );
            }
        }
    }
    if found.len() != names.len() {
        return Err("occluded upright treatment");
    }
    result
        .validate_structure()
        .map_err(|_| "invalid upright complex")?;
    result
        .validate_interface_orientation()
        .map_err(|_| "upright interface orientation")?;
    Ok(result)
}
// Require two actual incident side traces in the sharp body. A point on
// the tool outside the exposed part of its corner cannot select an edge.
pub(super) fn witness(body: &WideNurbsBody, pick: &Pick) -> Result<()> {
    use crate::constraint_system::Ratio;
    let x = pick.at.as_ref().ok_or("missing upright witness")?;
    let mut matched = BTreeSet::new();
    for w in &body.boundary_regions {
        let r = &w.region;
        if r.axis >= 2
            || !w
                .lineage
                .field("operation_id")
                .and_then(Json::text)
                .is_ok_and(|s| pick.owners.contains(s))
        {
            continue;
        }
        let parent = body
            .parents
            .iter()
            .find(|p| p.id == r.parent_id)
            .ok_or("missing parent")?;
        for t in r.domain[0] {
            let at = |z| {
                let mut u = [t, t, z];
                u[r.axis] = if r.upper { Ratio::one() } else { Ratio::zero() };
                parent.evaluate(u).map_err(|_| "invalid corner station")
            };
            let lo = at(r.domain[1][0])?;
            let hi = at(r.domain[1][1])?;
            if lo.point[..2] == x[..2]
                && hi.point[..2] == x[..2]
                && lo.point[2] < x[2]
                && x[2] < hi.point[2]
            {
                let v = &lo.derivatives[1 - r.axis];
                for axis in 0..2 {
                    if v[axis].is_zero() && !v[1 - axis].is_zero() {
                        matched.insert(axis);
                    }
                }
            }
        }
    }
    if matched.len() != 2 {
        return Err("missing exposed upright incidence");
    }
    Ok(())
}
