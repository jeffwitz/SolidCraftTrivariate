//! Sufficient exact C1 test on oriented, conforming Q2 faces.
mod shear;
#[cfg(test)]
#[path = "../../../tests/references/trace_float.rs"]
mod trace_float;
use super::{index, Cell, Result, Space};
use crate::{
    constraint_system::{Lift, LiftLine, Ratio},
    nurbs_body::{geometry::stored, restricted_controls, NurbsBody},
    nurbs_volume::rational,
    spline_constraints::{add, nullspace, Row},
};
use num_rational::BigRational as Q;
use num_traits::{Signed, Zero};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
struct Face {
    cell: usize,
    normal: usize,
    tangents: [usize; 2],
    high: [bool; 3],
}

impl Face {
    fn offset(self, degrees: [usize; 3], i: usize, j: usize, depth: usize) -> usize {
        let mut p = [0; 3];
        p[self.normal] = depth;
        p[self.tangents[0]] = i;
        p[self.tangents[1]] = j;
        for a in 0..3 {
            if self.high[a] {
                p[a] = degrees[a] - p[a]
            }
        }
        (p[0] * (degrees[1] + 1) + p[1]) * (degrees[2] + 1) + p[2]
    }
    fn line(self, c: &Cell, k: usize) -> [usize; 3] {
        [0, 1, 2].map(|depth| c.dofs[self.offset([2; 3], k / 3, k % 3, depth)])
    }
    // Choose a common corner and tangent order by shared topological IDs.
    fn canonical(cell: usize, c: &Cell, a: usize, upper: bool) -> Self {
        let mut tangents = [(a + 1) % 3, (a + 2) % 3];
        let corner = (0..27)
            .filter(|&n| index(n)[a] == 2 * usize::from(upper) && !index(n).contains(&1))
            .min_by_key(|&n| c.dofs[n])
            .unwrap();
        tangents.sort_by_key(|&b| {
            c.dofs[(corner as isize + (1 - index(corner)[b] as isize) * [9, 3, 1][b]) as usize]
        });
        Self {
            cell,
            normal: a,
            tangents,
            high: index(corner).map(|t| t == 2),
        }
    }
}

struct Jet {
    shape: [usize; 2],
    trace: Vec<Q>,
    inward: Vec<Q>,
}

impl Jet {
    fn extract(f: Face, d: [usize; 3], net: &[[Q; 4]]) -> Self {
        let shape = f.tangents.map(|a| d[a] + 1);
        let mut trace = vec![];
        let mut inward = vec![];
        let w = &net[f.offset(d, 0, 0, 0)][3];
        let gauge = &net[f.offset(d, 0, 0, 1)][3] / w;
        for i in 0..shape[0] {
            for j in 0..shape[1] {
                let p = &net[f.offset(d, i, j, 0)];
                let q = &net[f.offset(d, i, j, 1)];
                for k in 0..4 {
                    trace.push(&p[k] / w);
                    // Subtract a constant multiple of H, invisible under dehomogenization.
                    inward
                        .push((&q[k] - &gauge * &p[k]) * num_bigint::BigInt::from(d[f.normal]) / w);
                }
            }
        }
        Self {
            shape,
            trace,
            inward,
        }
    }
    fn scale(&self, b: &Self) -> Option<Ratio> {
        if self.shape != b.shape || self.trace != b.trace {
            return None;
        }
        let k = self.inward.iter().position(|v| !v.is_zero())?;
        let r = -&b.inward[k] / &self.inward[k];
        if !r.is_positive()
            || !self
                .inward
                .iter()
                .zip(&b.inward)
                .all(|(x, y)| (&r * x + y).is_zero())
        {
            return None;
        }
        stored(&r).ok()
    }
}

pub(super) struct Plan {
    pub lift: Lift,
    pub matched: usize,
    pub pairs: Vec<[usize; 6]>,
    pub inter: usize,
    pub total: usize,
}

pub(super) fn plan(body: &NurbsBody, s: &Space) -> Result<Plan> {
    with_clamp(body, s, std::iter::empty())
}

pub(super) fn with_clamp(
    body: &NurbsBody,
    s: &Space,
    fixed: impl Iterator<Item = usize>,
) -> Result<Plan> {
    let mut faces = BTreeMap::<[usize; 9], Vec<Face>>::new();
    let mut nets = vec![];
    let sources = body
        .parents
        .iter()
        .map(|p| p.extract_bezier().map_err(|_| "missing exact span"))
        .collect::<Result<Vec<_>>>()?;
    for (i, c) in s.cells.iter().enumerate() {
        let domain = c.domain.map(|x| x.map(rational));
        let source = sources[c.patch]
            .iter()
            .find(|v| {
                (0..3).all(|a| {
                    rational(v.domain[a][0]) <= domain[a][0]
                        && domain[a][1] <= rational(v.domain[a][1])
                })
            })
            .ok_or("missing source span for continuity")?;
        nets.push(
            restricted_controls(source, &domain).map_err(|_| "exact jet restriction failed")?,
        );
        for a in 0..3 {
            for upper in [false, true] {
                let f = Face::canonical(i, c, a, upper);
                let mut key = std::array::from_fn(|k| f.line(c, k)[0]);
                key.sort_unstable();
                faces.entry(key).or_default().push(f);
            }
        }
    }
    let mut rows = fixed
        .map(|i| Row::from([(i, Ratio::one())]))
        .collect::<Vec<_>>();
    let mut pairs = Vec::new();
    let mut candidates = Vec::new();
    let mut inter = 0;
    let mut total = 0;
    for pair in faces.values() {
        let &[a, b] = pair.as_slice() else { continue };
        total += 1;
        let ca = &s.cells[a.cell];
        let cb = &s.cells[b.cell];
        if ca.pole.is_some()
            || cb.pole.is_some()
            || a.cell == b.cell
            || (0..9).any(|k| a.line(ca, k)[0] != b.line(cb, k)[0])
        {
            continue;
        }
        let jet = |f: Face, c: &Cell| Jet::extract(f, body.parents[c.patch].degrees, &nets[f.cell]);
        let Some(tr) = jet(a, ca).transition(&jet(b, cb)) else {
            continue;
        };
        let r = tr.r;
        if tr.sheared()
            && [ca, cb]
                .iter()
                .any(|c| !c.rails.is_empty() || c.layers.is_some())
        {
            continue;
        }
        let pair = [
            a.cell,
            a.normal,
            usize::from(a.high[a.normal]),
            b.cell,
            b.normal,
            usize::from(b.high[b.normal]),
        ];
        let mut block = Vec::new();
        for k in 0..9 {
            #[cfg(test)]
            if let (Some(x), Some(y)) = (&ca.shaft_weights, &cb.shaft_weights) {
                use super::shaft_weights::derivative;
                let local = |f: Face| [0, 1, 2].map(|d| f.offset([2; 3], k / 3, k % 3, d));
                for (j, stride) in [3, 1].into_iter().enumerate() {
                    if tr.beta[j] != [Ratio::zero(); 2] && k / stride % 3 != 2 {
                        let next = k + stride;
                        if x[local(a)[0]] != x[a.offset([2; 3], next / 3, next % 3, 0)] {
                            return Err("denominator varies along shear");
                        }
                    }
                }
                if derivative(x, local(a))?
                    .checked_mul(r)?
                    .checked_add(derivative(y, local(b))?)?
                    != Ratio::zero()
                {
                    return Err("incompatible denominator jets");
                }
            }
            let mut row = Row::new();
            for (ids, scale) in [(a.line(ca, k), r), (b.line(cb, k), Ratio::one())] {
                for (id, m) in ids.into_iter().zip([-1, 1]) {
                    add(&mut row, id, scale.checked_mul(Ratio::new(m, 1)?)?)?;
                }
            }
            tr.extend(&mut row, a, ca, k)?;
            block.push(row);
        }
        let across = usize::from(ca.patch != cb.patch);
        if tr.sheared() {
            let ratio = rational(r);
            candidates.push((ratio.clone().max(ratio.recip()), pair, across, block));
        } else {
            pairs.push(pair);
            inter += across;
            rows.extend(block);
        }
    }
    // Try the complete compatible set before restricting its connectivity.
    if !candidates.is_empty() {
        let mut joint = rows.clone();
        for (_, _, _, block) in &candidates {
            joint.extend_from_slice(block);
        }
        match reduce(s.ndof, joint) {
            Ok(lift) => {
                for (_, pair, across, _) in candidates {
                    pairs.push(pair);
                    inter += across;
                }
                return Ok(Plan {
                    lift,
                    matched: pairs.len(),
                    pairs,
                    inter,
                    total,
                });
            }
            Err(reason) if reason.starts_with("jet packing:") => {
                #[cfg(test)]
                eprintln!("Joint shear selection: {reason}");
            }
            Err(e) => return Err(e),
        }
    }
    // Preserve all pure-scale joins. Avoid cascading shears through the
    // same connected set of existing constraints. Prefer thin transitions.
    let mut sets = crate::analysis_space::UnionFind::new(s.ndof);
    for row in &rows {
        if let Some(&first) = row.keys().next() {
            for &k in row.keys() {
                sets.join(first, k);
            }
        }
    }
    candidates.sort_by(|a, b| b.0.cmp(&a.0));
    let mut taken = vec![false; s.ndof];
    for (_, pair, across, block) in candidates {
        let roots = block
            .iter()
            .flat_map(|r| r.keys())
            .map(|&j| sets.find(j))
            .collect::<Vec<_>>();
        if roots.iter().any(|&id| taken[id]) {
            continue;
        }
        for id in roots {
            taken[id] = true;
        }
        pairs.push(pair);
        inter += across;
        rows.extend(block);
    }
    let lift = reduce(s.ndof, rows)?;
    Ok(Plan {
        lift,
        matched: pairs.len(),
        pairs,
        inter,
        total,
    })
}

fn reduce(n: usize, rows: Vec<Row>) -> Result<Lift> {
    // Prefer eliminating the shared endpoint, avoiding long chains of extrapolation.
    let mut counts = vec![0usize; n];
    for row in &rows {
        for (&i, &coeff) in row {
            if coeff.numerator() >= 0 {
                continue;
            }
            counts[i] += 1;
        }
    }
    let mut order: Vec<_> = (0..n).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(counts[i]));
    let mut rank = vec![0; n];
    for (k, &i) in order.iter().enumerate() {
        rank[i] = k;
    }
    let permuted = rows
        .into_iter()
        .map(|r| r.into_iter().map(|(i, x)| (rank[i], x)).collect())
        .collect::<Vec<_>>();
    let wide = permuted.iter().any(|r: &Row| r.len() > 3);
    let (map, free) = if wide {
        shear::kernel(n, &permuted)?
    } else {
        nullspace(n, &permuted)?
    };
    // A convex endpoint interpolation preserves the coefficient range.
    // If elimination chains instead extrapolate, repivot the same exact
    // equations before converting any coefficient for the solver.
    let (map, free) = if !wide
        && map
            .iter()
            .any(|row| row.values().any(|q| q.numerator() < 0))
    {
        crate::spline_constraints::conditioned_kernel(n, &permuted)?
    } else {
        (map, free)
    };
    let mut free_roots: Vec<_> = free.iter().map(|&j| order[j]).collect();
    free_roots.sort_unstable();
    let lines = (0..n)
        .map(|dof| {
            let mut terms = map[rank[dof]]
                .iter()
                .map(|(&j, &x)| (free_roots.binary_search(&order[free[j]]).unwrap(), x))
                .collect::<Vec<_>>();
            terms.sort_by_key(|t| t.0);
            LiftLine {
                dof,
                terms,
                offset: Ratio::zero(),
            }
        })
        .collect();
    Ok(Lift { free_roots, lines })
}

// Full homogeneous face supports are equivalent in both bases. Apply them
// before evaluating the tensor Bernstein field at the existing Q2 nodes.
pub(super) fn nodal(s: &Space, base: Lift) -> Result<Lift> {
    let mut lines = vec![None; s.ndof];
    for c in &s.cells {
        let local = match small_rows(c, &base) {
            Err(
                "rational addition overflow"
                | "rational denominator overflow"
                | "rational multiplication overflow",
            ) => wide_rows(c, &base)?,
            other => other?,
        };
        for (dof, row) in c.dofs.into_iter().zip(local) {
            let line = LiftLine {
                dof,
                terms: row.into_iter().collect(),
                offset: Ratio::zero(),
            };
            if lines[dof].as_ref().is_some_and(|other| other != &line) {
                return Err("nonconforming Bernstein lift");
            }
            lines[dof] = Some(line);
        }
    }
    Ok(Lift {
        free_roots: base.free_roots,
        lines: lines
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or("missing Q2 node")?,
    })
}

fn small_rows(c: &Cell, base: &Lift) -> Result<[Row; 27]> {
    let mut local = c
        .dofs
        .map(|d| base.lines[d].terms.iter().copied().collect::<Row>());
    for axis in 0..3 {
        let stride = [9, 3, 1][axis];
        for i in 0..27 {
            if index(i)[axis] != 1 {
                continue;
            }
            let mut row = Row::new();
            for (j, m) in [(i - stride, 1), (i, 2), (i + stride, 1)] {
                for (&k, &v) in &local[j] {
                    add(&mut row, k, v.checked_mul(Ratio::new(m, 4)?)?)?;
                }
            }
            local[i] = row;
        }
    }
    Ok(local)
}

// Evaluate the tensor stencil exactly before packing the final solver rows.
// No rounded coefficient is fed back to the jet or support elimination.
fn wide_rows(c: &Cell, base: &Lift) -> Result<[Row; 27]> {
    let mut local = c.dofs.map(|d| {
        base.lines[d]
            .terms
            .iter()
            .map(|&(i, v)| (i, rational(v)))
            .collect::<BTreeMap<_, _>>()
    });
    for (axis, stride) in [9, 3, 1].into_iter().enumerate() {
        for i in 0..27 {
            if index(i)[axis] != 1 {
                continue;
            }
            let mut row = BTreeMap::<usize, Q>::new();
            for (j, m) in [(i - stride, 1), (i, 2), (i + stride, 1)] {
                let w = Q::new(m.into(), 4.into());
                for (&k, v) in &local[j] {
                    *row.entry(k).or_default() += v * &w;
                }
            }
            local[i] = row;
        }
    }
    let mut rows = std::array::from_fn(|_| Row::new());
    for (out, terms) in rows.iter_mut().zip(local) {
        for (k, v) in terms {
            if !v.is_zero() {
                let r = packed_ratio(&v)?;
                if r != Ratio::zero() {
                    out.insert(k, r);
                }
            }
        }
    }
    Ok(rows)
}

pub(super) fn packed_ratio(v: &Q) -> Result<Ratio> {
    match solver_ratio(v) {
        Ok(r) => Ok(r),
        Err(reason) => {
            let bound = Q::new(
                1.into(),
                num_bigint::BigInt::from(1) << crate::tolerance::JET_PACKING_BITS,
            );
            let simple = crate::exact::simplest_rational_between(&(v - &bound), &(v + &bound))
                .ok_or(reason)?;
            let r = stored(&simple).map_err(|_| reason)?;
            if (rational(r) - v).abs() > bound {
                return Err(reason);
            }
            Ok(r)
        }
    }
}

fn solver_ratio(v: &Q) -> Result<Ratio> {
    use num_traits::ToPrimitive;
    if let Ok(r) = stored(v) {
        return Ok(r);
    }
    let error = "jet packing: nonfinite, zero or unbounded float";
    let x = v
        .to_f64()
        .filter(|x| x.is_finite() && *x != 0.)
        .ok_or(error)?;
    let center = Q::from_float(x).ok_or(error)?;
    let quarter = Q::new(1.into(), 4.into());
    let lo = &center - (&center - Q::from_float(x.next_down()).ok_or(error)?) * &quarter;
    let hi = &center + (Q::from_float(x.next_up()).ok_or(error)? - &center) * &quarter;
    let simple = crate::exact::simplest_rational_between(&lo, &hi).ok_or(error)?;
    if let Ok(r) = stored(&simple) {
        if r.numerator() as f64 / r.denominator() as f64 == x {
            return Ok(r);
        }
    }
    // Casting a large denominator separately can change the quotient by
    // one ulp. A binary64 number itself has a reduced dyadic representation.
    let r = stored(&center).map_err(|_| "jet packing: dyadic outside i128")?;
    if r.numerator() as f64 / r.denominator() as f64 != x {
        return Err("jet packing: dyadic quotient mismatch");
    }
    Ok(r)
}

#[test]
fn automatic_continuity_packs_only_equivalent_solver_coefficients() {
    use num_bigint::BigInt;
    use num_traits::ToPrimitive;
    let mut seed = 0x7a3d_510bu64;
    let den = BigInt::from(1u8) << 192usize;
    for _ in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let sign = if seed & 1 == 0 { 1 } else { -1 };
        let v = Q::new((BigInt::from(seed) << 129usize) + 1, den.clone()) * BigInt::from(sign);
        assert!(stored(&v).is_err());
        let r = solver_ratio(&v).unwrap();
        assert_eq!(
            r.numerator() as f64 / r.denominator() as f64,
            v.to_f64().unwrap()
        );
    }
    let tiny = Q::new(1.into(), den);
    assert!(solver_ratio(&tiny).is_err());
    assert_eq!(packed_ratio(&tiny).unwrap(), Ratio::zero());
    for k in 80..120 {
        let v = Q::new(1.into(), (BigInt::from(1) << k) + BigInt::from(3));
        let x = &v + &tiny;
        let r = packed_ratio(&x).unwrap();
        assert!(
            (rational(r) - x).abs()
                <= Q::new(
                    1.into(),
                    BigInt::from(1) << crate::tolerance::JET_PACKING_BITS
                )
        );
    }
}
