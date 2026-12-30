//! Intersection of rational traces on the exact common knot partition.
//! On a common interval a cleared product has degree at most p+q.
//! Use p+q+1 distinct rational stations after orientation and axis exchange.
use super::*;
mod factor;

type Row = BTreeMap<usize, Q>;
type Values = Vec<(usize, Q)>;
#[derive(Default, Clone)]
struct Elimination {
    // With nonzero translations a dependent constraint can be incompatible.
    compatibility: Vec<Row>,
    prescribed: usize,
    pivots: BTreeMap<usize, Row>,
    order: Vec<usize>,
    rank: BTreeMap<usize, usize>,
}
fn add(row: &mut Row, other: &Row, factor: &Q) {
    for (&i, w) in other {
        let v = row.entry(i).or_default();
        *v += factor * w;
        if v.is_zero() {
            row.remove(&i);
        }
    }
}
impl Elimination {
    fn impose(&mut self, row: Row) -> Result<()> {
        self.impose_ordered(row, 0)
    }
    fn impose_ordered(&mut self, mut row: Row, first: usize) -> Result<()> {
        row.retain(|_, x| !x.is_zero());
        while let Some(&i) = row
            .keys()
            .filter(|i| self.rank.contains_key(i))
            .min_by_key(|i| self.rank[i])
        {
            let w = row.remove(&i).unwrap();
            add(&mut row, &self.pivots[&i], &w);
        }
        if row.is_empty() {
            return Ok(());
        }
        let Some((&pivot, _)) = row
            .range(self.prescribed..)
            .max_by_key(|(&k, v)| (k >= first, v.abs()))
        else {
            if row.values().sum::<Q>() != int(0) {
                return Err("inconsistent clamp".into());
            }
            self.compatibility.push(row);
            return Ok(());
        };
        let scale = -row.remove(&pivot).unwrap();
        for v in row.values_mut() {
            *v /= &scale
        }
        if row.values().sum::<Q>() != int(1) {
            return Err("rigid translation lost".into());
        }
        self.pivots.insert(pivot, row);
        self.rank.insert(pivot, self.order.len());
        self.order.push(pivot);
        Ok(())
    }

    fn expanded(mut self, size: usize) -> Vec<Row> {
        let mut rows = vec![Row::new(); size];
        for (i, row) in rows.iter_mut().enumerate() {
            if !self.pivots.contains_key(&i) {
                row.insert(i, int(1));
            }
        }
        for i in self.order.into_iter().rev() {
            let mut r = Row::new();
            for (j, w) in self.pivots.remove(&i).unwrap() {
                add(&mut r, &rows[j], &w)
            }
            rows[i] = r;
        }
        rows
    }
    fn finish(self, size: usize) -> Result<Vec<Vec<(usize, f64)>>> {
        let rows = self.expanded(size);
        let mut out = Vec::with_capacity(size);
        for row in rows {
            let mut v = vec![];
            for (j, a) in row {
                let b = real(&a);
                if !b.is_finite() || b == 0. {
                    return Err("unrepresentable trace transformation".into());
                }
                v.push((j, b));
            }
            out.push(v)
        }
        Ok(out)
    }
}

fn samples(p: usize, k: &[Q], d: &Interval, t: &Q) -> Result<Values> {
    let (b, _) = spline::basis(p, k, &mix(d, t)).map_err(|_| "invalid interface station")?;
    Ok(b.into_iter()
        .enumerate()
        .filter(|(_, v)| !v.is_zero())
        .collect())
}

fn raw_pairs(a: &Patch, b: &Patch, j: &VolumeInterface, i: usize) -> Result<Vec<[Values; 2]>> {
    let l = source_tangent(j.orientation, i);
    let mut y = j.second.domain[l].map(q);
    if reversed(j.orientation, i) {
        y.reverse()
    }
    let x = j.first.domain[i].map(q);
    let p = a.degrees[tangent_axes(j.first.axis)[i]];
    let q2 = b.degrees[tangent_axes(j.second.axis)[l]];
    let u = &a.knots[tangent_axes(j.first.axis)[i]];
    let v = &b.knots[tangent_axes(j.second.axis)[l]];
    let mut cuts = BTreeSet::from([int(0), int(1)]);
    for (d, k) in [(&x, u), (&y, v)] {
        cuts.extend(
            k.iter()
                .map(|t| local(d, t))
                .filter(|t| t > &int(0) && t < &int(1)),
        );
    }
    let mut pts = Vec::from_iter(cuts);
    let n = pts.len();
    for i in 1..n {
        let piece = [pts[i - 1].clone(), pts[i].clone()];
        pts.extend(
            stations(&piece, p + q2)
                .into_iter()
                .skip(1)
                .take(p + q2 - 1),
        )
    }
    let pairs = pts
        .iter()
        .map(|t| Ok([samples(p, u, &x, t)?, samples(q2, v, &y, t)?]))
        .collect::<Result<Vec<_>>>()?;
    Ok(pairs)
}
fn paired(a: &Patch, b: &Patch, j: &VolumeInterface, i: usize) -> Result<Vec<[Values; 2]>> {
    let l = source_tangent(j.orientation, i);
    let pairs = raw_pairs(a, b, j, i)?;
    if let (Some(left), Some(right)) = (separated(a, &j.first, i), separated(b, &j.second, l)) {
        reduce(pairs, left, right)
    } else {
        Ok(pairs)
    }
}

fn trace(base: usize, a: &Patch, r: &BoundaryRegion, x: &Values, y: &Values, swap: bool) -> Row {
    let [u, v] = tangent_axes(r.axis);
    let mut at = [0; 3];
    if r.upper {
        at[r.axis] = a.shape[r.axis] - 1
    }
    let mut out = Row::new();
    for (i, w) in x {
        for (j, z) in y {
            [at[u], at[v]] = if swap { [*j, *i] } else { [*i, *j] };
            let k = index(a.shape, at);
            out.insert(base + a.offset + k, w * z * &a.controls[k][3]);
        }
    }
    let s = out.values().sum::<Q>();
    for w in out.values_mut() {
        *w /= &s
    }
    out
}

fn clamps(
    e: &mut Elimination,
    map: &BoundaryMap,
    s: &Space,
    p: &Study,
    active: &[bool],
) -> Result<()> {
    for (group, fixed) in p.fixed.iter().enumerate() {
        if !active[group] {
            continue;
        }
        for &i in fixed {
            let trace = &map.traces[&i];
            let offset = s.patches[trace.parent].offset;
            for local in &trace.controls {
                let id = offset + local;
                e.impose(BTreeMap::from([
                    (group, int(-1)),
                    (e.prescribed + id, int(1)),
                ]))?;
            }
        }
    }
    Ok(())
}

pub(super) fn connect(
    body: &WideNurbsBody,
    s: &Space,
    p: &Study,
    map: &BoundaryMap,
    values: &[Prescription],
) -> Result<Transform> {
    let base = p.fixed.len();
    let mut e = Elimination {
        prescribed: base,
        ..Default::default()
    };
    // Preserve the single-support pivot order. For distinct reactions,
    // impose all joins first so virtual support motions respect continuity.
    // The first independent prescription owns a shared trace coefficient.
    if base == 1 {
        clamps(&mut e, map, s, p, &[true])?;
    }
    for j in &body.interfaces {
        let (a, b) = (s.patch(&j.first), s.patch(&j.second));
        if factor::connect(&mut e, base, a, b, j)? {
            continue;
        }
        let ys = paired(a, b, j, 1)?;
        for x in paired(a, b, j, 0)? {
            for y in &ys {
                let mut row = trace(base, a, &j.first, &x[0], &y[0], false);
                let other = trace(base, b, &j.second, &x[1], &y[1], j.orientation.swap);
                add(&mut row, &other, &int(-1));
                e.impose(row)?;
            }
        }
    }
    let mut groups = BTreeMap::<Vec<bool>, Vec<usize>>::new();
    for d in 0..3 {
        groups
            .entry(values.iter().map(|v| v[d].is_some()).collect())
            .or_default()
            .push(d);
    }
    let mut rows = vec![Map::new(); s.count];
    let mut active = vec![[false; 3]; base + s.count];
    let mut joins = Some(e);
    let mut pending = groups.into_iter().peekable();
    while let Some((mask, axes)) = pending.next() {
        let mut system = if pending.peek().is_none() {
            joins.take().ok_or("missing interface equations")?
        } else {
            joins.as_ref().ok_or("missing interface equations")?.clone()
        };
        if base > 1 {
            clamps(&mut system, map, s, p, &mask)?;
        }
        system.check(values, &axes)?;
        let reduced = system.finish(base + s.count)?;
        for (row, r) in rows.iter_mut().zip(reduced.into_iter().skip(base)) {
            for (slot, factor) in r {
                let mut weights = [0.; 3];
                for &d in &axes {
                    active[slot][d] = true;
                    weights[d] = factor;
                }
                row.push((slot, weights));
            }
        }
    }
    Ok(compact(rows, active, values))
}

impl Elimination {
    fn check(&self, values: &[Prescription], axes: &[usize]) -> Result<()> {
        for &d in axes {
            let v = values
                .iter()
                .map(|r| Q::from_float(r[d].unwrap_or_default()).ok_or("invalid support"))
                .collect::<std::result::Result<Vec<_>, _>>()?;
            for row in &self.compatibility {
                if !row.iter().map(|(&i, w)| w * &v[i]).sum::<Q>().is_zero() {
                    return Err("conflicting prescribed displacements on a shared trace".into());
                }
            }
        }
        Ok(())
    }
}

// Use the union of surviving original indices so different axis pivots
// do not create long-range couplings between unrelated vector slots.
fn compact(mut rows: Vec<Map>, active: Vec<[bool; 3]>, values: &[Prescription]) -> Transform {
    let mut slots = 0;
    let mut fixed = BTreeMap::new();
    let mut labels = vec![0; active.len()];
    for (i, axes) in active.into_iter().enumerate() {
        if i >= values.len() && !axes.contains(&true) {
            continue;
        }
        labels[i] = slots;
        for d in 0..3 {
            if i < values.len() || !axes[d] {
                fixed.insert(
                    3 * slots + d,
                    values.get(i).and_then(|v| v[d]).unwrap_or_default(),
                );
            }
        }
        slots += 1;
    }
    for row in &mut rows {
        row.sort_unstable_by_key(|x| x.0);
        row.dedup_by(|a, b| {
            if a.0 != b.0 {
                return false;
            }
            for d in 0..3 {
                b.1[d] += a.1[d];
            }
            true
        });
        for (slot, _) in row {
            *slot = labels[*slot];
        }
    }
    Transform { rows, slots, fixed }
}

// A rank-one face weight net separates the rational basis into two curves.
// Retain a row basis of the paired curve evaluations before taking their
// tensor product. Repeated stations would merely repeat exact equations.
fn separated(p: &Patch, face: &BoundaryRegion, axis: usize) -> Option<Vec<Q>> {
    let [u, v] = tangent_axes(face.axis);
    let at = |i, j| {
        let mut t = [0; 3];
        t[face.axis] = if face.upper {
            p.shape[face.axis] - 1
        } else {
            0
        };
        t[u] = i;
        t[v] = j;
        &p.controls[index(p.shape, t)][3]
    };
    for i in 1..p.shape[u] {
        for j in 1..p.shape[v] {
            if at(i, j) * at(0, 0) != at(i, 0) * at(0, j) {
                return None;
            }
        }
    }
    let k = [u, v][axis];
    Some(
        (0..p.shape[k])
            .map(|m| if axis == 0 { at(m, 0) } else { at(0, m) }.clone())
            .collect(),
    )
}

fn reduce(pairs: Vec<[Values; 2]>, u: Vec<Q>, v: Vec<Q>) -> Result<Vec<[Values; 2]>> {
    let mut out = vec![];
    let mut e = Elimination::default();
    for pair in pairs {
        let mut row = Row::new();
        for (points, w, start, sign) in [(&pair[0], &u, 1, 1), (&pair[1], &v, 1 + u.len(), -1)] {
            let d = points.iter().map(|(i, f)| f * &w[*i]).sum::<Q>() * int(sign);
            for (i, f) in points {
                row.insert(start + i, f * &w[*i] / &d);
            }
        }
        let count = e.order.len();
        e.impose(row)?;
        if count != e.order.len() {
            out.push(pair)
        }
    }
    Ok(out)
}
