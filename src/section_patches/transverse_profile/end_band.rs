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
fn layer(p: &NurbsVolume, upper: bool, z: &[Q; 2]) -> Result<NurbsVolume> {
    let [n, ny, nd] = p.shape;
    if ny != 2 || nd != 2 || p.degrees[1..] != [1, 1] {
        return Err(BAD);
    }
    let mut net = vec![];
    for row in p.controls.chunks(4) {
        for j in [1, 0] {
            let h = row[2 * usize::from(upper) + j];
            if (0..2).any(|k| coord(&h, k) != coord(&row[2 * usize::from(!upper) + j], k)) {
                return Err(BAD);
            }
            for v in z {
                net.push([coord(&h, 0), coord(&h, 1), v.clone(), Q::one()]);
            }
        }
    }
    let unit = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    NurbsVolume::from_exact(
        format!("band/{}", p.id),
        [p.degrees[0], 1, 1],
        [p.knots[0].clone(), unit.clone(), unit],
        [n, 2, 2],
        &net,
    )
    .map_err(|_| BAD)
}

fn source_side(r: &BoundaryRegion) -> (usize, bool) {
    match r.axis {
        0 => (0, r.upper),
        1 => (2, !r.upper),
        _ => (1, r.upper),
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
    let mut ids = BTreeSet::new();
    for p in &base.parents {
        if p.controls.iter().any(|h| coord(h, 2) == end) {
            if p.shape[1] != 2
                || !p.controls.chunks(4).all(|row| {
                    row.len() == 4
                        && row[2 * usize::from(upper)..][..2]
                            .iter()
                            .all(|h| coord(h, 2) == end)
                })
            {
                return Err(BAD);
            }
            ids.insert(p.id.clone());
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
    for p in base.parents.iter_mut().filter(|p| ids.contains(&p.id)) {
        let mut q = layer(p, upper, &z)?;
        if state.parent(&q.id).is_ok() {
            q.id = format!("opposite/{}", q.id);
        }
        links.push(VolumeInterface {
            first: BoundaryRegion::whole(p, 1, upper).map_err(|_| BAD)?,
            second: BoundaryRegion::whole(&q, 2, !upper).map_err(|_| BAD)?,
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: true,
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
            .filter(|r| r.parent_id == p.id && r.axis != 1)
        {
            let j = usize::from(r.axis == 2);
            let i = if r.axis == 0 && r.upper {
                p.controls.len() - 4
            } else {
                0
            };
            let a = coord(&p.controls[i], 2);
            let c = coord(&p.controls[i + 2], 2);
            let (l, h) = if upper { (&a, &z[0]) } else { (&z[1], &c) };
            for t in &mut r.domain[j] {
                if *t != Ratio::zero() && *t != Ratio::one() {
                    if r.axis != 0 {
                        return Err(BAD);
                    }
                    *t = crate::nurbs_body::geometry::stored(
                        &((&a + (&c - &a) * crate::nurbs_volume::rational(*t) - l) / (h - l)),
                    )?;
                }
            }
        }
        *p = p.replace_controls_exact(&net).map_err(|_| BAD)?;
        parents.push(q);
    }
    base.boundary_regions.retain(|v| {
        !(ids.contains(&v.region.parent_id) && v.region.axis == 1 && v.region.upper == upper)
    });
    let band = band_body(state, parents, upper)?;
    Ok((base, band, links))
}

fn source_id(id: &str) -> Result<&str> {
    id.strip_prefix("opposite/")
        .unwrap_or(id)
        .strip_prefix("band/")
        .ok_or(BAD)
}
fn band_body(state: &NurbsBody, mut parents: Vec<NurbsVolume>, upper: bool) -> Result<NurbsBody> {
    // Propagate transverse breakpoints only across the end layer, never
    // through the lateral cut. Only affine depth intervals are involved.
    let mut cuts = BTreeMap::<String, BTreeSet<Q>>::new();
    let mut neighbors = vec![];
    for link in &state.interfaces {
        let [a, b] = [&link.first, &link.second];
        if a.axis != 0
            || b.axis != 0
            || a.domain[0][usize::from(upper)] != if upper { Ratio::one() } else { Ratio::zero() }
        {
            continue;
        }
        for v in [a, b] {
            for t in v.domain[1] {
                if t != Ratio::zero() && t != Ratio::one() {
                    cuts.entry(v.parent_id.clone())
                        .or_default()
                        .insert(Q::one() - crate::nurbs_volume::rational(t));
                }
            }
        }
        if a.domain[1] == b.domain[1] && a.domain[1] == [Ratio::zero(), Ratio::one()] {
            neighbors.push((&a.parent_id, &b.parent_id))
        }
    }
    loop {
        let mut more = false;
        for &(a, b) in &neighbors {
            for (i, j) in [(a, b), (b, a)] {
                if let Some(set) = cuts.get(i).cloned() {
                    let v = cuts.entry(j.clone()).or_default();
                    let n = v.len();
                    v.extend(set);
                    more |= v.len() != n;
                }
            }
        }
        if !more {
            break;
        }
    }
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
        let (axis, high) = if r.axis == 2 {
            (1, upper)
        } else {
            source_side(&r)
        };
        let mut old = state
            .boundary_regions
            .iter()
            .find(|v| {
                v.region.parent_id == source_id(&r.parent_id).unwrap_or_default()
                    && v.region.axis == axis
                    && v.region.upper == high
            })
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
