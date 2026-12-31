//! A surrogate for one shared column wall. The two sides are located
//! by complete source addresses, never by point coincidence.
use super::*;
use crate::nurbs_interface::BoundaryRegion;

pub(super) struct Station {
    pub(super) tip: P,
    exact: bool,
    pub(super) exterior: bool,
    fixed: P,
    pole: P,
    trial: P,
    pub views: Vec<BoundaryRegion>,
    pub intervals: Vec<[Q; 2]>,
    pub levels: BTreeSet<Q>,
}

pub(super) type Edits = BTreeMap<join::Key, Station>;

fn key(s: &Span) -> Result<join::Key> {
    let source = s.source.as_ref().ok_or("missing shared wall owner")?;
    let mut t = source.interval.clone();
    t.sort();
    Ok((s.entity_id.clone(), source.span_index, t))
}

fn open_wall(tip: &P, pole: &P, fixed: &P, other: &P) -> P {
    use crate::{exact::section_bound::prism::angle_within, tolerance::SHARED_MAX_KAPPA};
    let pole_at = |divisor: i32| {
        let d = Q::from_integer(divisor.into());
        [0, 1].map(|i| &pole[i] + (&fixed[i] - &pole[i]) / &d)
    };
    for trial in [8, 4].map(pole_at) {
        let direction = planar::sub(&trial, tip);
        let dot = planar::dot(other, &direction);
        let area = planar::cross2(other, &direction).abs();
        if !dot.is_positive() || (!area.is_zero() && angle_within(&(dot / area), SHARED_MAX_KAPPA))
        {
            return trial;
        }
    }
    pole_at(2)
}

// A shared wall can use a height ramp. An exterior carrier must
// recover its entire original trace at every height.
fn candidate(side: &Span, next: &Span) -> Result<Option<(join::Key, Station)>> {
    let [a, b] = ends(side);
    let u = planar::sub(&affine(&side.controls[side.controls.len() - 2]), &b);
    let v = planar::sub(&affine(&next.controls[1]), &b);
    if !planar::dot(&u, &v).is_positive()
        || planar::cross2(&u, &v).pow(2) > relative().pow(2) * norm(&u) * norm(&v)
    {
        return Ok(None);
    }
    let (arc, fixed) = match (side.controls.len(), next.controls.len()) {
        (3, 2) => (side, a),
        (2, 3) => (next, ends(next)[1].clone()),
        (3, 3) => {
            support(side)?;
            support(next)?;
            let c = ends(next)[1].clone();
            let open_a = planar::cross2(&v, &planar::sub(&a, &b));
            let open_c = planar::cross2(&planar::sub(&c, &b), &u);
            if open_a.is_positive() && (!open_c.is_positive() || open_a >= open_c) {
                (side, a)
            } else if open_c.is_positive() {
                (next, c)
            } else {
                return Err("unresolved circular material side".into());
            }
        }
        _ => return Err("a closing corner requires a circular support".into()),
    };
    support(arc)?;
    let pole = affine(&arc.controls[1]);
    // A short final arc needs more of its chord to open the common
    // internal wall. Keep the closing point itself fixed. The final
    // determinant proof is on the restored net, including both caps.
    let other = if std::ptr::eq(side, arc) { &v } else { &u };
    let trial = open_wall(&b, &pole, &fixed, other);
    Ok(Some((
        key(arc)?,
        Station {
            tip: b,
            exact: planar::cross2(&u, &v).is_zero(),
            exterior: false,
            fixed,
            pole,
            trial,
            views: vec![],
            intervals: vec![],
            levels: BTreeSet::new(),
        },
    )))
}

pub(super) fn identify(regions: &mut [meeting::Region]) -> Result<Edits> {
    let mut edits = Edits::new();
    for (_, cycle) in regions.iter() {
        for side in cycle.values() {
            let next = cycle.get(&ends(side)[1]).ok_or("open tip contour")?;
            if let Some((id, s)) = candidate(side, next)? {
                if edits.insert(id, s).is_some() {
                    return Err("two closing angles on a shared atom".into());
                }
            }
        }
    }
    if edits.is_empty() {
        return Err("no line-circle height transition".into());
    }
    let mut counts = BTreeMap::new();
    for (_, cycle) in regions.iter_mut() {
        for s in cycle.values_mut() {
            let id = key(s)?;
            let Some(edit) = edits.get(&id) else {
                continue;
            };
            let points = ends(s);
            if s.controls.len() != 3
                || affine(&s.controls[1]) != edit.pole
                || !points.contains(&edit.tip)
                || !points.contains(&edit.fixed)
            {
                return Err("unequal traces before height transition".into());
            }
            let h = &mut s.controls[1];
            for i in 0..2 {
                h[i] = &edit.trial[i] * &h[2];
            }
            *counts.entry(id).or_insert(0usize) += 1;
        }
    }
    for (key, s) in &mut edits {
        match counts.get(key) {
            Some(2) => (),
            Some(1) if s.exact => s.exterior = true,
            _ => return Err("unresolved incidence at a closing angle".into()),
        }
    }
    Ok(edits)
}

pub(super) fn locate(edits: &mut Edits, walls: &join::Walls, frame: &Frame) -> Result<()> {
    for (key, s) in edits {
        let carriers = walls.get(key).ok_or("missing surrogate wall")?;
        if carriers.len() != if s.exterior { 1 } else { 2 } {
            return Err("mismatched carrier count at a closing angle".into());
        }
        let mut sides = vec![];
        for side in carriers.values() {
            let z = &side.first().ok_or("empty carrier")?.z;
            for w in side {
                if w.z != *z {
                    return Err("inconsistent wall height".into());
                }
                s.views.push(w.design.region.clone());
            }
            sides.push(z.each_ref().map(|t| t * &frame.unit + &frame.origin[2]));
        }
        if s.exterior {
            let z = sides.remove(0);
            s.levels.extend(z.clone());
            s.intervals.push(z);
        } else {
            let mut lower = [sides[0][0].clone(), sides[1][0].clone()];
            let mut upper = [sides[0][1].clone(), sides[1][1].clone()];
            lower.sort();
            upper.sort();
            if lower[1] >= upper[0] {
                return Err("disjoint height step".into());
            }
            if lower[0] != lower[1] && upper[0] != upper[1] {
                s.levels
                    .insert((&lower[1] + &upper[0]) / Q::from_integer(2.into()));
            }
            for r in [lower, upper] {
                s.levels.extend(r.clone());
                if r[0] != r[1] {
                    s.intervals.push(r);
                }
            }
            if s.intervals.is_empty() {
                return Err("no exposed arc".into());
            }
        }
        for p in [&mut s.tip, &mut s.fixed, &mut s.pole, &mut s.trial] {
            for i in 0..2 {
                p[i] = &p[i] * &frame.unit + &frame.origin[i];
            }
        }
    }
    Ok(())
}

impl Station {
    /// Rank-one affine map of the homogeneous section. It fixes both
    /// chord endpoints and moves the trial pole back to its exact pole.
    /// It commutes with rational subdivision and degree elevation.
    pub fn displacement(&self, p: &P) -> Result<P> {
        let scale = planar::orient(&self.tip, &self.fixed, &self.trial);
        if scale.is_zero() {
            return Err("degenerate trial conic".into());
        }
        let t = planar::orient(&self.tip, &self.fixed, p) / scale;
        Ok([0, 1].map(|d| &t * (&self.pole[d] - &self.trial[d])))
    }
}
