//! Insert the height stations in the affected charts. Recover every exposed
//! control by its original affine map, including the contact rail. All keys
//! are topological addresses on the explicitly recorded carriers.
use super::*;
use crate::{
    constraint_system::Ratio as R,
    exact::spline_tensor::{coordinates, index},
    nurbs_interface::BoundaryRegion,
    nurbs_volume::{stored_ratio, WideNurbsVolume as Parent},
};

type Net = [Q; 4];
type Moves = BTreeMap<usize, P>;

pub(super) fn point2(p: &Net) -> P {
    [0, 1].map(|i| &p[i] / &p[3])
}

fn cut(p: &mut Parent, axis: usize, at: R) -> Result<()> {
    let count = p.knots[axis].iter().filter(|&&v| v == at).count();
    let degree = p.degrees[axis];
    if count < degree {
        *p = p
            .insert_knot(axis, at, degree)
            .map_err(|e| format!("transition knot: {e:?}"))?;
    }
    Ok(())
}

fn prepare(p: &mut Parent, s: &station::Station, r: &BoundaryRegion) -> Result<()> {
    if r.axis >= 2 || p.degrees[2] != 1 {
        return Err("transition needs vertical ruled carriers".into());
    }
    for t in r.domain[0] {
        cut(p, 1 - r.axis, t)?;
    }
    for d in 0..2 {
        if p.degrees[d] < 2 {
            *p = p
                .elevate_degree(d, 2)
                .map_err(|e| format!("transition elevation: {e:?}"))?;
        }
    }
    let z = |h: [i128; 4]| Q::new(h[2].into(), h[3].into());
    let lo = z(p.controls[0]);
    let hi = z(p.controls[p.shape[2] - 1]);
    if hi <= lo {
        return Err("nonpositive carrier height".into());
    }
    for h in &s.levels {
        if &lo < h && h < &hi {
            let at =
                stored_ratio((h - &lo) / (&hi - &lo)).map_err(|_| "transition level overflow")?;
            cut(p, 2, at)?;
        }
    }
    Ok(())
}

// The source interval has full knot multiplicity at both ends.
fn range(p: &Parent, axis: usize, domain: [R; 2]) -> Result<[usize; 2]> {
    let mut at = [0; 2];
    for (i, t) in domain.into_iter().enumerate() {
        let knots = &p.knots[axis];
        if knots.iter().filter(|&&k| k == t).count() < p.degrees[axis] {
            return Err("missing carrier knot".into());
        }
        at[i] = knots
            .iter()
            .position(|&x| x == t)
            .ok_or("missing carrier end")?
            .saturating_sub(1);
    }
    if at[0] >= at[1] || at[1] >= p.shape[axis] {
        return Err("invalid transition domain".into());
    }
    Ok(at)
}

fn row(p: &Parent, r: &BoundaryRegion, z: usize) -> impl Iterator<Item = usize> {
    let mut a = [0, 0, z];
    if r.upper {
        a[r.axis] = p.shape[r.axis] - 1;
    }
    let axis = 1 - r.axis;
    let shape = p.shape;
    (0..shape[axis]).map(move |i| {
        a[axis] = i;
        index(shape, a)
    })
}

fn set(m: &mut Moves, j: usize, d: P) -> Result<()> {
    if let Some(old) = m.insert(j, d.clone()) {
        if old != d {
            return Err("conflicting transition control".into());
        }
    }
    Ok(())
}

fn expose(
    p: &Parent,
    net: &[Net],
    s: &station::Station,
    r: &BoundaryRegion,
    m: &mut Moves,
) -> Result<()> {
    let [a, b] = range(p, 1 - r.axis, r.domain[0])?;
    for z in 0..p.shape[2] {
        for j in row(p, r, z).take(b + 1).skip(a) {
            let h = &net[j];
            let level = &h[2] / &h[3];
            if s.intervals
                .iter()
                .any(|[lo, hi]| lo <= &level && &level <= hi)
            {
                set(m, j, s.displacement(&point2(h))?)?;
            }
        }
    }
    Ok(())
}

// A straight separator is often more subdivided on one side. Interpolate
// endpoint shifts in the shared chord coordinate, not by control index.
// The two traces are checked independently after motion.
fn carry(p: &Parent, net: &[Net], r: &BoundaryRegion, m: &mut Moves) -> Result<()> {
    if r.axis == 2 || r.domain[0] != [R::zero(), R::one()] {
        return Ok(());
    }
    for z in 0..p.shape[2] {
        let v: Vec<_> = row(p, r, z).collect();
        let k = v.len() - 1;
        let delta = |j| m.get(&j).cloned().unwrap_or_else(|| [Q::zero(), Q::zero()]);
        let [a, b] = [v[0], v[k]].map(delta);
        if norm(&a).is_zero() && norm(&b).is_zero() {
            continue;
        }
        let [x, y] = [v[0], v[k]].map(|j| point2(&net[j]));
        let d = planar::sub(&y, &x);
        let len = norm(&d);
        if len.is_zero() {
            return Err("zero transition chord".into());
        }
        if v.iter()
            .any(|&j| !planar::orient(&x, &y, &point2(&net[j])).is_zero())
        {
            continue;
        }
        for &j in &v[1..k] {
            let t = planar::dot(&d, &planar::sub(&point2(&net[j]), &x)) / &len;
            set(m, j, [0, 1].map(|i| &a[i] + &t * (&b[i] - &a[i])))?;
        }
    }
    Ok(())
}

fn active(p: &Parent, r: &BoundaryRegion, at: [usize; 3]) -> bool {
    if r.axis == 2 || at[r.axis] != if r.upper { p.shape[r.axis] - 1 } else { 0 } {
        return false;
    }
    [1 - r.axis, 2]
        .into_iter()
        .zip(r.domain)
        .all(|(k, [l, h])| {
            let knots = &p.knots[k];
            knots[at[k]].cmp_value(&h).is_lt()
                && knots[at[k] + p.degrees[k] + 1].cmp_value(&l).is_gt()
        })
}

// A mixed cap control may affect several spans. Check every exposed
// wall by its topological footprint, including controls with no proposed
// update. If part of a face would lie outside the recovered carrier, stop.
fn verify_exposure(
    p: &Parent,
    net: &[Net],
    r: &BoundaryRegion,
    moves: &Moves,
    carriers: &[(&station::Station, &BoundaryRegion)],
) -> Result<()> {
    let owner = carriers
        .iter()
        .filter(|(_, q)| {
            if q.axis != r.axis || q.upper != r.upper {
                return false;
            }
            q.domain
                .iter()
                .zip(r.domain)
                .all(|([a, b], [c, d])| a.cmp_value(&c).is_le() && b.cmp_value(&d).is_ge())
        })
        .collect::<Vec<_>>();
    if owner.len() > 1 {
        return Err("multiple owners for an exposed transition wall".into());
    }
    for at in coordinates(p.shape).filter(|&at| active(p, r, at)) {
        let j = index(p.shape, at);
        let zero = [Q::zero(), Q::zero()];
        let delta = moves.get(&j).unwrap_or(&zero);
        match owner.first() {
            Some((s, _)) if *delta != s.displacement(&point2(&net[j]))? => {
                return Err("incomplete recovery of an exposed transition wall".into())
            }
            None if *delta != zero => {
                return Err("transition would move another exterior wall".into())
            }
            _ => (),
        }
    }
    Ok(())
}

pub(super) fn apply(body: &mut WideNurbsBody, edits: &station::Edits) -> Result<()> {
    for p in &mut body.parents {
        let carriers: Vec<_> = edits
            .values()
            .flat_map(|s| s.views.iter().map(move |r| (s, r)))
            .filter(|(_, r)| r.parent_id == p.id)
            .collect();
        if carriers.is_empty() {
            continue;
        }
        for &(s, r) in &carriers {
            prepare(p, s, r)?;
        }
        let mut net: Vec<_> = p
            .controls
            .iter()
            .map(|h| h.map(|x| Q::from_integer(x.into())))
            .collect();
        let mut moves = Moves::new();
        for &(s, r) in &carriers {
            expose(p, &net, s, r, &mut moves)?;
        }
        for link in &body.interfaces {
            for r in [&link.first, &link.second] {
                if r.parent_id == p.id {
                    carry(p, &net, r, &mut moves)?;
                }
            }
        }
        for face in &body.boundary_regions {
            let r = &face.region;
            if r.parent_id == p.id && r.axis != 2 {
                verify_exposure(p, &net, r, &moves, &carriers)?;
            }
        }
        for (j, d) in moves {
            let w = net[j][3].clone();
            for i in 0..2 {
                net[j][i] += &d[i] * &w;
            }
        }
        *p = p
            .replace_controls_exact(&net)
            .map_err(|e| format!("transition storage: {e:?}"))?;
    }
    Ok(())
}
