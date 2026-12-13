//! Two-level open quadratic THB on conforming macro cells.
//! Greville points on the fine Q2 lattice identify oriented trace coefficients.
use super::{BTreeMap, BTreeSet, Cell, Ratio, Result, Space};
use crate::{
    constraint_system::{Lift, LiftLine},
    exact::spline_tensor::{coordinates, index},
};

pub(super) struct Hierarchy {
    pub lift: Lift,
    pub radius_nm: u64,
    pub marked: usize,
    pub fine: usize,
    pub predicted: usize,
}

fn node(c: &[Cell], n: usize, x: [usize; 3]) -> usize {
    let cell = x.map(|v| (v / 2).min(n - 1));
    let local = std::array::from_fn(|a| x[a] - 2 * cell[a]);
    c[index([n; 3], cell)].dofs[index([3; 3], local)]
}
fn greville(i: usize, n: usize) -> usize {
    if i == 0 {
        0
    } else {
        (2 * i - 1).min(2 * n)
    }
}
// Dyadic knot insertion, integer weights in quarters.
fn parent(i: usize, n: usize) -> Vec<(usize, i128)> {
    if i == 0 {
        return vec![(0, 4)];
    }
    if i == n + 1 {
        return vec![(n / 2 + 1, 4)];
    }
    let a = if i == 1 || i == n {
        2
    } else if i % 2 == 0 {
        3
    } else {
        1
    };
    vec![(i / 2, a), (i / 2 + 1, 4 - a)]
}
// Open quadratic B-spline values in eighths at endpoints and midpoints.
fn basis(i: usize, n: usize) -> Vec<(usize, i128)> {
    if i == 0 {
        return vec![(0, 8)];
    }
    if i == 2 * n {
        return vec![(n + 1, 8)];
    }
    let j = i / 2;
    if i % 2 == 0 {
        return vec![(j, 4), (j + 1, 4)];
    }
    let a = if j == 0 { 2 } else { 1 };
    let b = if j + 1 == n { 2 } else { 1 };
    vec![(j, a), (j + 1, 8 - a - b), (j + 2, b)]
}
fn tensor(a: [Vec<(usize, i128)>; 3], mut emit: impl FnMut([usize; 3], i128)) {
    for &(i, x) in &a[0] {
        for &(j, y) in &a[1] {
            for &(k, z) in &a[2] {
                emit([i, j, k], x * y * z)
            }
        }
    }
}
type Mask = BTreeMap<usize, i128>;
#[derive(Default)]
struct Grid {
    masks: BTreeMap<usize, Mask>,
    reach: BTreeMap<usize, u64>,
    distances: Vec<u64>,
}
impl Grid {
    fn visit(&mut self, c: &[Cell], n: usize, focus: [f64; 3]) -> Result<()> {
        let id = |i: [usize; 3]| node(c, n, i.map(|j| greville(j, n)));
        for i in coordinates([n + 2; 3]) {
            let mut row = Mask::new();
            tensor(i.map(|j| parent(j, n)), |p, w| {
                let k = node(c, n, p.map(|j| 2 * greville(j, n / 2)));
                row.insert(k, w);
            });
            if self
                .masks
                .insert(id(i), row.clone())
                .is_some_and(|r| r != row)
            {
                return Err("incompatible THB refinement traces");
            }
        }
        for a in coordinates([n / 2; 3]) {
            let p = c[index([n; 3], a.map(|j| 2 * j))]
                .sample([1.; 3])?
                .0
                .position;
            let d = (super::norm(std::array::from_fn(|k| p[k] - focus[k]))
                * crate::tolerance::QUANTUM.denominator as f64
                / crate::tolerance::QUANTUM.numerator as f64)
                .round();
            if !d.is_finite() || d >= u64::MAX as f64 {
                return Err("invalid THB focus distance");
            }
            let d = d as u64;
            self.distances.push(d);
            // Union of the supports incident to either child along each axis.
            for off in coordinates([4; 3]) {
                let k = id(std::array::from_fn(|j| 2 * a[j] + off[j]));
                let v = self.reach.entry(k).or_default();
                *v = (*v).max(d);
            }
        }
        Ok(())
    }
    fn choose(&self, fixed: &[BTreeSet<usize>; 3], target: usize) -> Result<(u64, usize)> {
        let free = |i: &usize| fixed.iter().filter(|s| !s.contains(i)).count();
        let mut end = BTreeMap::new();
        let mut delta = BTreeMap::<u64, isize>::new();
        for (i, row) in &self.masks {
            let r = self.reach[i];
            *delta.entry(r).or_default() += free(i) as isize;
            for j in row.keys() {
                let e = end.entry(*j).or_insert(0u64);
                *e = (*e).max(r);
            }
        }
        let mut count = 0isize;
        for (i, r) in end {
            let m = free(&i) as isize;
            count += m;
            *delta.entry(r).or_default() -= m;
        }
        let last = *delta.keys().next_back().ok_or("empty THB grid")?;
        delta
            .into_iter()
            .filter(|(r, _)| *r < last)
            .map(|(r, x)| {
                count += x;
                (r, count as usize)
            })
            .min_by_key(|(_, m)| m.abs_diff(target))
            .ok_or("no local THB split")
    }
}
pub(super) fn build(
    s: &Space,
    n: usize,
    focus: [f64; 3],
    target: usize,
    fixed: &[BTreeSet<usize>; 3],
) -> Result<Hierarchy> {
    if n < 4 || n % 2 != 0 || target == 0 || s.cells.iter().any(|c| c.pole.is_some()) {
        return Err("THB needs even subdivisions >=4, positive target and no collapsed poles");
    }
    let mut grid = Grid::default();
    for c in s.cells.chunks(n.pow(3)) {
        grid.visit(c, n, focus)?
    }
    let (radius_nm, predicted) = grid.choose(fixed, target)?;
    let mut fine = 0;
    let mut keys = BTreeSet::new();
    for (&id, row) in &mut grid.masks {
        if grid.reach[&id] <= radius_nm {
            // Truncate every coarse column at active fine functions.
            *row = Mask::from([(s.ndof + id, 64)]);
            fine += 1;
        }
        keys.extend(row.keys().copied());
    }
    let free_roots: Vec<_> = keys.into_iter().collect();
    let mut lines = vec![None; s.ndof];
    for c in s.cells.chunks(n.pow(3)) {
        for x in coordinates([2 * n + 1; 3]) {
            let dof = node(c, n, x);
            let mut row = Mask::new();
            tensor(x.map(|i| basis(i, n)), |i, w| {
                let k = node(c, n, i.map(|j| greville(j, n)));
                for (&j, &m) in &grid.masks[&k] {
                    *row.entry(j).or_default() += w * m
                }
            });
            if row.values().sum::<i128>() != 32768 {
                return Err("THB partition failure");
            }
            let terms = row
                .into_iter()
                .map(|(j, w)| Ok((free_roots.binary_search(&j).unwrap(), Ratio::new(w, 32768)?)))
                .collect::<Result<_>>()?;
            let line = LiftLine {
                dof,
                terms,
                offset: Ratio::zero(),
            };
            if lines[dof]
                .replace(line.clone())
                .is_some_and(|old| old != line)
            {
                return Err("THB trace mismatch");
            }
        }
    }
    let lines = lines
        .into_iter()
        .collect::<Option<_>>()
        .ok_or("missing THB row")?;
    Ok(Hierarchy {
        lift: Lift { lines, free_roots },
        fine,
        radius_nm,
        predicted,
        marked: grid.distances.iter().filter(|&&d| d <= radius_nm).count(),
    })
}

#[test]
fn dyadic_masks_reproduce_constant_linear_and_quadratic_fields() {
    // Blossom coefficients for x^2 are the product of successive interior knots.
    for n in (4..=24).step_by(2) {
        for j in 0..=2 * n {
            let mut moments = [0i128; 3];
            for (i, w) in basis(j, n) {
                for (p, r) in parent(i, n) {
                    let a = 4 * p.saturating_sub(1) as i128;
                    let b = 4 * p.min(n / 2) as i128;
                    moments[0] += w * r;
                    moments[1] += w * r * (a + b) / 2;
                    moments[2] += w * r * a * b;
                }
            }
            let x = j as i128;
            assert_eq!(moments, [32, 32 * x, 32 * x * x]);
        }
    }
}
