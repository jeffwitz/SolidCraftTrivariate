//! Analysis-only fan charts for a polynomial extrusion with two exposed
//! ends. Split on the diagonal between opposite parameter corners. Two
//! existing triangular fans put a spoke at every original corner. Each
//! lateral half-side retains the original clock and the neighboring parent.
use super::{regular::split_diagonal, NativeFeature};
use crate::{
    constraint_system::Ratio,
    exact::bezier::Q,
    incidence::Orientation,
    nurbs_body::{map_class::MapClass, WideNurbsBody},
    nurbs_interface::{reversed, source_tangent, BoundaryRegion, VolumeInterface},
    nurbs_volume::{rational, stored_ratio, NurbsVolume, WideNurbsVolume},
};
use num_traits::{One, Zero};
use std::collections::BTreeMap;
type Result<T> = std::result::Result<T, &'static str>;

impl NativeFeature {
    /// Rebuild the CAD operations and certify the disposable analysis
    /// complex. The stored body and its persistent identifiers never change.
    pub fn prepared_analysis_parents(&self) -> Result<WideNurbsBody> {
        let source = self.replayed_analysis_parents()?;
        prepare(WideNurbsBody::from_json(&source.to_json())?)
    }
}

pub(super) fn prepare(mut out: WideNurbsBody) -> Result<WideNurbsBody> {
    let mut caps = Vec::new();
    for p in &out.parents {
        if p.shape != p.degrees.map(|n| n + 1) || p.degrees[2] != 1 || p.degrees[..2].contains(&1) {
            continue;
        }
        // Reuse the original map classifier only on candidate single spans.
        // Leave the wide neighbors and their original knots untouched.
        let net = p
            .controls
            .iter()
            .map(|h| h.map(|n| Q::from_integer(n.into())))
            .collect::<Vec<_>>();
        let small =
            NurbsVolume::from_exact(p.id.clone(), p.degrees, p.knots.clone(), p.shape, &net)
                .map_err(|_| "cap outside classifier storage")?;
        let cells = small.extract_bezier().map_err(|_| "cap extraction")?;
        let [cell] = cells.as_slice() else { continue };
        if matches!(cell.map_class(), Ok(MapClass::SimpleEdges(_))) {
            caps.push(small);
        }
    }
    for p in &caps {
        if !out.embedded_edges.is_empty() {
            return Err("embedded cap edges require trace transport");
        }
        replace(&mut out, p)?;
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    super::certify_vertex_spans(&out)?;
    Ok(out)
}

type Curve = Vec<[Q; 3]>;
struct Section {
    axis: usize,
    levels: [Q; 2],
    sides: [Curve; 4],
}
fn section(p: &NurbsVolume) -> Result<Section> {
    let w = p.controls[0][3];
    let [axis] = (0..3)
        .filter(|&i| p.controls[0][i] != p.controls[1][i])
        .collect::<Vec<_>>()[..]
    else {
        return Err("expected Cartesian extrusion");
    };
    let q = |x: i64| Q::new(x.into(), w.into());
    let mut planar = [(axis + 1) % 3, (axis + 2) % 3];
    let levels = [0, 1].map(|i| q(p.controls[i][axis]));
    if levels[1] < levels[0] {
        planar.reverse();
    }
    let [a, b] = planar;
    for pair in p.controls.chunks_exact(2) {
        if pair.iter().any(|v| v[3] != w)
            || pair[0][a] != pair[1][a]
            || pair[0][b] != pair[1][b]
            || (0..2).any(|k| pair[k][axis] != p.controls[k][axis])
        {
            return Err("expected a polynomial product chart");
        }
    }
    let at = |i: usize, j: usize| {
        let v = p.controls[2 * (i * p.shape[1] + j)];
        [q(v[a]), q(v[b]), Q::one()]
    };
    let [u, v, _] = p.degrees;
    let sides = [
        (0..=u).map(|i| at(i, 0)).collect(),
        (0..=v).map(|j| at(u, j)).collect(),
        (0..=u).rev().map(|i| at(i, v)).collect(),
        (0..=v).rev().map(|j| at(0, j)).collect(),
    ];
    Ok(Section {
        axis,
        levels,
        sides,
    })
}

impl Section {
    fn extrude(&self, id: String, map: &super::CoonsPatch) -> Result<WideNurbsVolume> {
        let [([u, v], net)] = map.nets.as_slice() else {
            return Err("expected one fan span");
        };
        let degrees = [*u, *v, 1];
        let knots =
            degrees.map(|n| [vec![Ratio::zero(); n + 1], vec![Ratio::one(); n + 1]].concat());
        let points = net
            .iter()
            .flat_map(|h| {
                self.levels.each_ref().map(|z| {
                    let mut xyz = [h[0].clone(), h[1].clone(), z * &h[2]];
                    if self.levels[1] < self.levels[0] {
                        xyz.swap(0, 1);
                    }
                    xyz.rotate_right((self.axis + 1) % 3);
                    let [x, y, z] = xyz;
                    [x, y, z, h[2].clone()]
                })
            })
            .collect::<Vec<_>>();
        WideNurbsVolume::from_exact(id, degrees, knots, degrees.map(|n| n + 1), &points)
            .map_err(|_| "fan chart storage")
    }
}

// Use the original incidence to identify both traces. Exact rational
// comparison then selects the clock, including exchanged and reversed axes.
fn link(body: &mut WideNurbsBody, first: BoundaryRegion, second: BoundaryRegion) -> Result<()> {
    for swap in [false, true] {
        for flip_first in [false, true] {
            for flip_second in [false, true] {
                let l = VolumeInterface {
                    first: first.clone(),
                    second: second.clone(),
                    orientation: Orientation {
                        swap,
                        flip_first,
                        flip_second,
                    },
                };
                if l.compare(
                    body.parent(&first.parent_id)?,
                    body.parent(&second.parent_id)?,
                )
                .is_ok()
                {
                    body.interfaces.push(l);
                    return Ok(());
                }
            }
        }
    }
    Err("unmatched fan interface")
}

fn neighbor(
    body: &WideNurbsBody,
    p: &NurbsVolume,
    side: usize,
    high: bool,
) -> Result<BoundaryRegion> {
    let axis = 1 - side % 2;
    let upper = side == 1 || side == 2;
    let whole = BoundaryRegion::whole(p, axis, upper).map_err(|_| "cap side")?;
    for l in &body.interfaces {
        let (mut other, axis, flip) = if l.first == whole {
            (
                l.second.clone(),
                source_tangent(l.orientation, 0),
                reversed(l.orientation, 0),
            )
        } else if l.second == whole {
            let axis = source_tangent(l.orientation, 0);
            (l.first.clone(), axis, reversed(l.orientation, axis))
        } else {
            continue;
        };
        let [lo, hi] = other.domain[axis].map(rational);
        let half = (lo + hi) / Q::from_integer(2.into());
        other.domain[axis][usize::from(!(high ^ flip ^ (side >= 2)))] =
            stored_ratio(half).map_err(|_| "cap half interval")?;
        return Ok(other);
    }
    Err("expected a complete lateral incidence")
}

fn replace(body: &mut WideNurbsBody, p: &NurbsVolume) -> Result<()> {
    let source = section(p)?;
    let mut ends = vec![];
    for upper in [false, true] {
        let r = BoundaryRegion::whole(p, 2, upper).map_err(|_| "cap ends")?;
        ends.push(
            body.boundary_regions
                .iter()
                .find(|f| f.region == r)
                .ok_or("shared or split cap end")?
                .clone(),
        );
    }
    let mut inner = BTreeMap::new();
    let unit = [Q::zero(), Q::one()];
    let half = Q::new(1.into(), 2.into());
    let maps = split_diagonal(source.sides.clone())?;
    for (n, map) in maps.iter().enumerate() {
        let child = source.extrude(format!("{}/analysis/{n}", p.id), map)?;
        for end in &ends {
            let mut face = end.clone();
            face.region.parent_id = child.id.clone();
            body.boundary_regions.push(face);
        }
        body.parents.push(child.clone());
        for side in &map.layout {
            if side.interval != unit {
                return Err("expected one fan interval");
            }
            let r = BoundaryRegion::whole(&child, 1 - side.side % 2, matches!(side.side, 1 | 2))
                .map_err(|_| "fan side")?;
            let high = side.fraction[0] == half;
            let mate = if side.origin < 4 {
                neighbor(body, p, side.origin, high)?
            } else {
                // Opposite chord orientations exchange the halves. The
                // fan planner uses consecutive even/odd twins for spokes.
                let key = (
                    side.origin / 2,
                    side.origin < 6 && (high ^ (side.origin % 2 == 1)),
                );
                let Some(twin) = inner.remove(&key) else {
                    inner.insert(key, r);
                    continue;
                };
                twin
            };
            link(body, r, mate)?;
        }
    }
    if !inner.is_empty() {
        return Err("open fan");
    }
    body.interfaces
        .retain(|l| l.first.parent_id != p.id && l.second.parent_id != p.id);
    body.boundary_regions.retain(|f| f.region.parent_id != p.id);
    body.parents.retain(|q| q.id != p.id);
    Ok(())
}

#[cfg(test)]
#[path = "../../tests/references/analysis_caps.rs"]
mod tests;
