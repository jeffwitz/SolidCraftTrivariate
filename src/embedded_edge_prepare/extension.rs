//! Prolong a corner fan along its straight boundary rays (P3 allocation).
//!
//! The fold of a sharp vertical edge lies on the two material-boundary rays
//! of its source fan. Those rays end at the first planner junction on the
//! outline, which may be much closer to the corner than the geometry
//! requires when the outline continues straight. A ray is prolonged across
//! such junctions by adding the cells that meet there, while it is shorter
//! than a fixed fraction of the opposite ray. The predicate is geometric and
//! scale invariant; it never inspects names, sizes or coordinates.

use super::{planner::Planned, prism::*};
use crate::exact::{
    bezier::Q,
    frame::{difference, Point3},
    vector::{cross3_q, dot3_q},
};
use num_traits::Zero;
use std::collections::BTreeSet;

/// A ray is prolonged while `|ray|^2 * RATIO_SQUARED < |opposite ray|^2`,
/// that is while it is shorter than a quarter of the opposite ray.
const RATIO_SQUARED: i64 = 16;
/// At most this many junctions are crossed on one ray.
const MAX_STEPS: usize = 8;

fn length_squared(v: &Point3) -> Q {
    dot3_q(v, v)
}

/// `p` lies on the open ray from `e` along `direction`, beyond `from`.
fn beyond(e: &Point3, direction: &Point3, from: &Point3, p: &Point3) -> bool {
    let v = difference(p, e);
    cross3_q(&v, direction).iter().all(Zero::is_zero)
        && dot3_q(&v, direction) > dot3_q(&difference(from, e), direction)
}

/// Cells to add to `fan` (ordered, rotated so that `quad[0]` is the corner).
/// Empty when no ray needs or admits a prolongation. A step is taken only if
/// every new cell is in the same layer, not protected, carries no other
/// design-edge corner, and the boundary continues straight beyond the
/// junction.
pub(crate) fn cells(planned: &Planned, fan: &[Cell]) -> Vec<Cell> {
    let e = fan[0].quad[0].clone();
    let delta = fan[0].delta.clone();
    let mut ends = [fan[0].quad[1].clone(), fan.last().unwrap().quad[3].clone()];
    let directions = ends.clone().map(|end| difference(&end, &e));
    let mut region: BTreeSet<String> = fan.iter().map(|c| c.id.clone()).collect();
    let mut added: Vec<Cell> = Vec::new();
    let target_keys: BTreeSet<_> = planned.targets.iter().map(|t| t.key.clone()).collect();
    let own = edge_key(e.clone(), add(&e, &delta));
    for side in 0..2 {
        for _ in 0..MAX_STEPS {
            let mine = length_squared(&difference(&ends[side], &e));
            let other = length_squared(&difference(&ends[1 - side], &e));
            if mine * Q::from_integer(RATIO_SQUARED.into()) >= other {
                break;
            }
            let junction = ends[side].clone();
            let new: Vec<Cell> = planned
                .cells
                .iter()
                .filter(|c| !region.contains(&c.id) && c.quad.contains(&junction))
                .cloned()
                .collect();
            let admissible = !new.is_empty()
                && new.iter().all(|c| {
                    c.delta == delta
                        && !planned.is_protected(&c.id)
                        && c.quad.iter().all(|p| {
                            let key = edge_key(p.clone(), add(p, &c.delta));
                            key == own || !target_keys.contains(&key)
                        })
                });
            if !admissible {
                break;
            }
            // The next junction: a corner of a new cell, joined to the current
            // junction by a cell edge, on the same straight ray.
            let next = new.iter().find_map(|c| {
                let at = c.quad.iter().position(|p| *p == junction)?;
                [c.quad[(at + 1) % 4].clone(), c.quad[(at + 3) % 4].clone()]
                    .into_iter()
                    .find(|p| beyond(&e, &directions[side], &junction, p))
            });
            let Some(next) = next else { break };
            for cell in new {
                region.insert(cell.id.clone());
                added.push(cell);
            }
            ends[side] = next;
        }
    }
    added
}
