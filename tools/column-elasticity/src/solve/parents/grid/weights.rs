//! Compare rational face denominators in a common, oriented parameter square.
//! On each pair of native spans the cross product against a fixed row (or
//! column) has bidegree at most the sum of the two face bidegrees. The
//! tensor grid below is unisolvent for that polynomial, including the
//! interior of a nonseparable face. A rail-only check can miss a bubble.
use super::*;

struct Trace<'a> {
    volume: &'a WideNurbsVolume,
    normal: usize,
    end: usize,
    axes: [usize; 2],
    domain: [Interval; 2],
    knots: [Vec<Q>; 2],
}

impl<'a> Trace<'a> {
    fn new(
        v: &'a WideNurbsVolume,
        f: &BoundaryRegion,
        indices: [usize; 2],
        flips: [bool; 2],
    ) -> Self {
        let axes = indices.map(|i| tangent_axes(f.axis)[i]);
        let domain = std::array::from_fn(|i| {
            let mut d = f.domain[indices[i]].map(q);
            if flips[i] {
                d.reverse();
            }
            d
        });
        Self {
            volume: v,
            normal: f.axis,
            end: if f.upper { v.shape[f.axis] - 1 } else { 0 },
            axes,
            domain,
            knots: axes.map(|a| v.knots[a].iter().copied().map(q).collect()),
        }
    }
    fn degree(&self, i: usize) -> usize {
        self.volume.degrees[self.axes[i]]
    }
    fn basis(&self, i: usize, t: &Q) -> Result<Vec<(usize, Q)>> {
        let (b, _) = spline::basis(self.degree(i), &self.knots[i], &mix(&self.domain[i], t))
            .map_err(|_| "invalid contact weight station")?;
        Ok(b.into_iter()
            .enumerate()
            .filter(|(_, w)| !w.is_zero())
            .collect())
    }
    fn eval(&self, x: &[(usize, Q)], y: &[(usize, Q)]) -> Q {
        let mut p = [0; 3];
        p[self.normal] = self.end;
        let mut w = int(0);
        for (u, s) in x {
            p[self.axes[0]] = *u;
            for (v, t) in y {
                p[self.axes[1]] = *v;
                w += s * t * int(self.volume.controls[index(self.volume.shape, p)][3]);
            }
        }
        w
    }
}

fn grid(a: &Trace, b: &Trace, i: usize) -> Vec<Q> {
    let mut breaks = BTreeSet::from([int(0), int(1)]);
    for t in [a, b] {
        for k in &t.knots[i] {
            let f = local(&t.domain[i], k);
            if f > int(0) && f < int(1) {
                breaks.insert(f);
            }
        }
    }
    let xs = Vec::from_iter(breaks);
    let mut points = vec![int(0)];
    for w in xs.windows(2) {
        points.extend(
            stations(&[w[0].clone(), w[1].clone()], a.degree(i) + b.degree(i))
                .into_iter()
                .skip(1),
        );
    }
    points
}

fn varying(a: &Trace, b: &Trace) -> Result<[bool; 2]> {
    let xs = grid(a, b, 0)
        .iter()
        .map(|t| Ok((a.basis(0, t)?, b.basis(0, t)?)))
        .collect::<Result<Vec<_>>>()?;
    let mut first = Vec::new();
    let mut varies = [false; 2];
    for (j, t) in grid(a, b, 1).iter().enumerate() {
        let (u, v) = (a.basis(1, t)?, b.basis(1, t)?);
        let mut row = None;
        for (i, (x, y)) in xs.iter().enumerate() {
            let r = a.eval(x, &u) / b.eval(y, &v);
            varies[0] |= row.get_or_insert_with(|| r.clone()) != &r;
            if j == 0 {
                first.push(r);
            } else {
                varies[1] |= first[i] != r;
            }
            if varies == [true, true] {
                return Ok(varies);
            }
        }
    }
    Ok(varies)
}

// Only shared interior stations can add freedom to a shared trace.
// Read both immutable key sets before raising any multiplicity. No new
// positions, no propagation loop and no downgrade of existing creases.
fn raise(plans: &mut BTreeMap<String, Plan>, a: &Trace, b: &Trace, i: usize) {
    let (u, v) = (a.axes[i], b.axes[i]);
    let (x, y) = (&a.domain[i], &b.domain[i]);
    let shared: Vec<_> = plans[&a.volume.id][u]
        .keys()
        .filter_map(|s| {
            let t = local(x, s);
            if t <= int(0) || t >= int(1) {
                return None;
            }
            let z = mix(y, &t);
            plans[&b.volume.id][v]
                .contains_key(&z)
                .then(|| (s.clone(), z))
        })
        .collect();
    for (s, z) in shared {
        for (id, k, pos) in [(&a.volume.id, u, s), (&b.volume.id, v, z)] {
            let m = plans.get_mut(id).unwrap()[k].get_mut(&pos).unwrap();
            *m = (*m).max(2);
        }
    }
}

pub(super) fn enrich(body: &WideNurbsBody, plans: &mut BTreeMap<String, Plan>) -> Result<()> {
    let volumes: BTreeMap<_, _> = body.parents.iter().map(|v| (&v.id, v)).collect();
    for j in &body.interfaces {
        let a = Trace::new(volumes[&j.first.parent_id], &j.first, [0, 1], [false; 2]);
        let b = Trace::new(
            volumes[&j.second.parent_id],
            &j.second,
            [0, 1].map(|i| source_tangent(j.orientation, i)),
            [0, 1].map(|i| reversed(j.orientation, i)),
        );
        for (i, change) in varying(&a, &b)?.into_iter().enumerate() {
            if change {
                raise(plans, &a, &b, i);
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
