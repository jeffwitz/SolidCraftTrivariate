//! Reorient the exposed traces of a crossed sweep as an upright layer.
//! The contact plane is above (below) the entire lateral opening. Moving
//! only the terminal height of linear columns preserves every crossing.
use super::*;
use crate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_body::{
        assembly::incidence,
        geometry::{contains, pieces},
    },
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};
use std::collections::{BTreeMap, BTreeSet};

const BAD: &str = "crossing_cap_requires_vertical_columns";
// The last span is a vertical extrusion over an arbitrary tensor footprint.
// Height may use any parameter direction, in either orientation.
#[derive(Clone, Copy)]
struct Column {
    axis: usize,
    high: bool,
    flip: bool,
}

fn index(p: &NurbsVolume, ijk: [usize; 3]) -> usize {
    (ijk[0] * p.shape[1] + ijk[1]) * p.shape[2] + ijk[2]
}

impl Column {
    fn detect(p: &NurbsVolume, upper: bool, end: &Q) -> Result<Self> {
        // Synchronized sweeps use unit knot domains. Do not silently
        // reflect unrelated parameters around the wrong midpoint.
        if p.domain().map_err(|_| BAD)? != [[Ratio::zero(), Ratio::one()]; 3] {
            return Err(BAD);
        }
        let on_end = p.controls.iter().filter(|h| coord(h, 2) == *end).count();
        for axis in 0..3 {
            if p.degrees[axis] != 1 {
                continue;
            }
            let [a, b] = axes(axis);
            if on_end != p.shape[a] * p.shape[b] {
                continue;
            }
            for high in [false, true] {
                let col = Self {
                    axis,
                    high,
                    // Moving axis 1 to the end is an odd permutation.
                    // A decreasing height contributes a second reflection.
                    flip: (axis == 1) ^ (upper != high),
                };
                if (0..p.shape[a]).all(|i| {
                    (0..p.shape[b]).all(|j| {
                        let [h, g] = col.pair(p, i, j);
                        coord(h, 2) == *end
                            && coord(g, 2) != *end
                            && h[3] == g[3]
                            && h[..2] == g[..2]
                    })
                }) {
                    return Ok(col);
                }
            }
        }
        Err(BAD)
    }
    fn pair<'a>(&self, p: &'a NurbsVolume, i: usize, j: usize) -> [&'a [i64; 4]; 2] {
        let [a, b] = axes(self.axis);
        let mut ijk = [0; 3];
        ijk[a] = i;
        ijk[b] = j;
        [0, 1].map(|n| {
            ijk[self.axis] = if self.high {
                p.shape[self.axis] - 1 - n
            } else {
                n
            };
            &p.controls[index(p, ijk)]
        })
    }

    fn layer(self, p: &NurbsVolume, z: &[Q; 2]) -> Result<NurbsVolume> {
        let [a, b] = axes(self.axis);
        let mut net = vec![];
        for i in 0..p.shape[a] {
            for j in 0..p.shape[b] {
                let [h, _] = self.pair(p, i, if self.flip { p.shape[b] - 1 - j } else { j });
                let [x, y, _, w] = h.map(|n| Q::from_integer(n.into()));
                for v in z {
                    net.push([x.clone(), y.clone(), v * &w, w.clone()]);
                }
            }
        }
        let mut second = p.knots[b].clone();
        if self.flip {
            second.reverse();
            for t in &mut second {
                *t = crate::nurbs_body::geometry::stored(
                    &(Q::one() - crate::nurbs_volume::rational(*t)),
                )?;
            }
        }
        let unit = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
        NurbsVolume::from_exact(
            format!("band/{}", p.id),
            [p.degrees[a], p.degrees[b], 1],
            [p.knots[a].clone(), second, unit],
            [p.shape[a], p.shape[b], 2],
            &net,
        )
        .map_err(|_| BAD)
    }

    fn source_side(self, r: &BoundaryRegion) -> (usize, bool) {
        if r.axis == 2 {
            return (self.axis, self.high);
        }
        (
            axes(self.axis)[r.axis],
            r.upper ^ (self.flip && r.axis == 1),
        )
    }

    // Only the terminal knot interval changes. Every internal knot and
    // every physical T-junction must remain fixed on the shortened column.
    fn shorten(self, p: &NurbsVolume, r: &mut BoundaryRegion, new_end: &Q) -> Result<()> {
        if r.axis == self.axis {
            return Ok(());
        }
        let j = usize::from(axes(r.axis)[1] == self.axis);
        let n = p.shape[self.axis];
        let knot = |i: usize| crate::nurbs_volume::rational(p.knots[self.axis][1 + i]);
        let end = knot(if self.high { n - 1 } else { 0 });
        let start = knot(if self.high { n - 2 } else { 1 });
        for t in &mut r.domain[j] {
            let u = crate::nurbs_volume::rational(*t);
            if u == end || (if self.high { u <= start } else { u >= start }) {
                continue;
            }
            let [a, b] = axes(self.axis);
            let mut height = None;
            // A partial cut strictly within a span needs an affine height
            // along this entire side so it remains rectangular in parameters.
            let (ni, nj) = if r.axis == a {
                (1, p.shape[b])
            } else {
                (p.shape[a], 1)
            };
            for i in 0..ni {
                for k in 0..nj {
                    let [h, g] = self.pair(
                        p,
                        if r.axis == a && r.upper {
                            p.shape[a] - 1
                        } else {
                            i
                        },
                        if r.axis == b && r.upper {
                            p.shape[b] - 1
                        } else {
                            k
                        },
                    );
                    let lo = coord(g, 2);
                    let value = (coord(h, 2) - &lo) * (&u - &start) / (new_end - &lo) + &start;
                    if value <= start.clone().min(end.clone())
                        || value >= start.clone().max(end.clone())
                        || height.as_ref().is_some_and(|v| *v != value)
                    {
                        return Err(BAD);
                    }
                    height = Some(value);
                }
            }
            *t = crate::nurbs_body::geometry::stored(&height.ok_or(BAD)?)?;
        }
        Ok(())
    }
}

fn build(
    state: &NurbsBody,
    upper: bool,
    b: &Q,
) -> Result<(NurbsBody, NurbsBody, Vec<VolumeInterface>)> {
    let [lo, hi] = limits(
        state
            .parents
            .iter()
            .flat_map(|p| p.controls.iter().map(|h| coord(h, 2))),
    )?;
    let end = if upper { hi } else { lo };
    let mut room = None;
    let mut base = state.clone();
    let mut columns = BTreeMap::<String, Column>::new();
    for p in &base.parents {
        if p.controls.iter().any(|h| coord(h, 2) == end) {
            columns.insert(p.id.clone(), Column::detect(p, upper, &end)?);
        }
        for h in &p.controls {
            let d = (&end - coord(h, 2)).abs();
            if !d.is_zero() {
                room = Some(room.map_or(d.clone(), |v: Q| v.min(d)))
            }
        }
    }
    let room = room.ok_or(BAD)?;
    if room <= *b {
        return Err("native_cap_lateral_clearance");
    }
    let span = (b + b).min((&room + b) / Q::from_integer(2.into()));
    let z = if upper {
        [&end - &span, end]
    } else {
        [end.clone(), end + span]
    };
    let mut parents = vec![];
    let mut links = vec![];
    for p in base
        .parents
        .iter_mut()
        .filter(|p| columns.contains_key(&p.id))
    {
        let col = columns[&p.id];
        let mut q = col.layer(p, &z)?;
        if state.parent(&q.id).is_ok() {
            q.id = format!("opposite/{}", q.id);
        }
        links.push(VolumeInterface {
            first: BoundaryRegion::whole(p, col.axis, col.high).map_err(|_| BAD)?,
            second: BoundaryRegion::whole(&q, 2, !upper).map_err(|_| BAD)?,
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: col.flip,
            },
        });
        let net = p
            .controls
            .iter()
            .map(|v| {
                let mut h = v.map(|x| Q::from_integer(x.into()));
                if coord(v, 2) == z[usize::from(upper)] {
                    h[2] = &z[usize::from(!upper)] * &h[3]
                }
                h
            })
            .collect::<Vec<_>>();
        // Keep T junctions at their original physical heights.
        for r in base
            .interfaces
            .iter_mut()
            .flat_map(|i| [&mut i.first, &mut i.second])
            .chain(base.boundary_regions.iter_mut().map(|b| &mut b.region))
            .filter(|r| r.parent_id == p.id)
        {
            col.shorten(p, r, &z[usize::from(!upper)])?;
        }
        *p = p.replace_controls_exact(&net).map_err(|_| BAD)?;
        parents.push(q);
    }
    base.boundary_regions.retain(|v| {
        !columns
            .get(&v.region.parent_id)
            .is_some_and(|c| v.region.axis == c.axis && v.region.upper == c.high)
    });
    let band = band_body(state, parents, &columns)?;
    Ok((base, band, links))
}

fn source_id(id: &str) -> Result<&str> {
    id.strip_prefix("opposite/")
        .unwrap_or(id)
        .strip_prefix("band/")
        .ok_or(BAD)
}
fn depth_cuts(
    state: &NurbsBody,
    columns: &BTreeMap<String, Column>,
) -> BTreeMap<String, BTreeSet<Q>> {
    // Propagate transverse breakpoints only across the end layer, never
    // through the lateral cut. Only affine depth intervals are involved.
    let mut cuts = BTreeMap::<String, BTreeSet<Q>>::new();
    let mut neighbors = vec![];
    for link in &state.interfaces {
        let [a, b] = [&link.first, &link.second];
        let side = |r: &BoundaryRegion| {
            let col = columns.get(&r.parent_id)?;
            if r.axis == col.axis {
                return None;
            }
            let j = usize::from(axes(r.axis)[1] == col.axis);
            if r.domain[j][usize::from(col.high)]
                != if col.high {
                    Ratio::one()
                } else {
                    Ratio::zero()
                }
            {
                return None;
            }
            let along = axes(r.axis)[1 - j];
            let p = state.parent(&r.parent_id).ok()?;
            Some(
                (along == axes(col.axis)[1] && p.degrees[along] == 1)
                    .then_some((r.domain[1 - j], col.flip)),
            )
        };
        let (Some(left), Some(right)) = (side(a), side(b)) else {
            continue;
        };
        for (r, info) in [(a, left), (b, right)] {
            if let Some((interval, flip)) = info {
                for t in interval {
                    if t != Ratio::zero() && t != Ratio::one() {
                        let u = crate::nurbs_volume::rational(t);
                        cuts.entry(r.parent_id.clone())
                            .or_default()
                            .insert(if flip { Q::one() - u } else { u });
                    }
                }
            }
        }
        if let (Some((x, first_flip)), Some((y, second_flip))) = (left, right) {
            if x == y && x == [Ratio::zero(), Ratio::one()] {
                let depth = usize::from(axes(a.axis)[1] != columns[&a.parent_id].axis);
                let flip = crate::nurbs_interface::reversed(link.orientation, depth)
                    ^ first_flip
                    ^ second_flip;
                neighbors.push((&a.parent_id, &b.parent_id, flip))
            }
        }
    }
    loop {
        let mut more = false;
        for &(a, b, flip) in &neighbors {
            for (i, j) in [(a, b), (b, a)] {
                if let Some(set) = cuts.get(i).cloned() {
                    let v = cuts.entry(j.clone()).or_default();
                    let n = v.len();
                    v.extend(set.into_iter().map(|t| if flip { Q::one() - t } else { t }));
                    more |= v.len() != n;
                }
            }
        }
        if !more {
            break;
        }
    }
    cuts
}

fn band_body(
    state: &NurbsBody,
    mut parents: Vec<NurbsVolume>,
    columns: &BTreeMap<String, Column>,
) -> Result<NurbsBody> {
    let cuts = depth_cuts(state, columns);
    let mut faces = vec![];
    for p in &mut parents {
        if let Some(ts) = cuts.get(source_id(&p.id)?) {
            for t in ts {
                *p = p
                    .insert_knot(1, crate::nurbs_body::geometry::stored(t)?, 1)
                    .map_err(|_| BAD)?
            }
        }
        faces.extend(pieces(p)?)
    }
    let interfaces = incidence(&parents, &faces)?;
    let mut boundary_regions = vec![];
    for f in faces {
        let r = f.region;
        if interfaces
            .iter()
            .flat_map(|i| [&i.first, &i.second])
            .any(|v| contains(&r, v))
        {
            continue;
        }
        let id = source_id(&r.parent_id)?;
        let (axis, high) = columns[id].source_side(&r);
        let mut old = state
            .boundary_regions
            .iter()
            .find(|v| v.region.parent_id == id && v.region.axis == axis && v.region.upper == high)
            .ok_or("crossing_cap_missing_wall")?
            .clone();
        old.region = r;
        boundary_regions.push(old);
    }
    let band = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    };
    band.validate_structure()?;
    Ok(band)
}

pub(super) fn edit(
    state: &NurbsBody,
    upper: bool,
    b: &Q,
    apply: impl FnOnce(&NurbsBody) -> Result<NurbsBody>,
) -> Result<NurbsBody> {
    let (mut base, band, links) = build(state, upper, b)?;
    let mut edited = apply(&band)?;
    edited
        .boundary_regions
        .retain(|r| r.region.axis != 2 || r.region.upper == upper);
    base.parents.append(&mut edited.parents);
    base.boundary_regions.append(&mut edited.boundary_regions);
    base.interfaces.append(&mut edited.interfaces);
    base.interfaces.extend(links);
    base.validate_structure()?;
    base.validate_interface_orientation()?;
    Ok(base)
}
