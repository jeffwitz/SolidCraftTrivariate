use super::*;
use faer::{
    prelude::*,
    sparse::{SparseColMat, SymbolicSparseColMat, Triplet},
    Side,
};
use integration::{axial, integrate, Audit, Axial, Planar};
const E: f64 = 210000.;
const NU: f64 = 0.3;
pub(crate) const MU: f64 = E / 2. / (1. + NU);
pub(crate) const LAMBDA: f64 = E * NU / (1. + NU) / (1. - 2. * NU);
type Block = Triplet<u32, u32, [[f64; 3]; 3]>;
// Keep the previous triplet memory budget, including on 32-bit hosts.
const MAX_TRIPLETS: usize =
    32_000_000 * std::mem::size_of::<Triplet<usize, usize, f64>>() / std::mem::size_of::<Block>();
#[derive(Default)]
struct System {
    nodes: BTreeMap<(usize, usize), usize>,
    rhs: Vec<f64>,
    entries: Vec<Block>,
    volume: f64,
    fixed: BTreeSet<usize>,
    force: f64,
}
pub struct Solution {
    pub nodes: BTreeMap<(usize, usize), usize>,
    pub work: f64,
    #[cfg(test)]
    pub force: f64,
    pub residual: f64,
    pub volume: f64,
    pub displacement: Vec<f64>,
    pub audit: Audit,
    pub shared: usize,
    pub gauges: usize,
}
impl System {
    // Multiple elements contribute to the same symmetric matrix entry.
    // Bound temporary memory even when inter-element continuity is high.
    fn compact(&mut self) -> Result<()> {
        self.entries.sort_unstable_by_key(|t| (t.col, t.row));
        self.entries.dedup_by(|rhs, lhs| {
            if (rhs.row, rhs.col) != (lhs.row, lhs.col) {
                return false;
            }
            for (a, b) in lhs.val.iter_mut().flatten().zip(rhs.val.iter().flatten()) {
                *a += *b;
            }
            true
        });
        if self.entries.len() >= MAX_TRIPLETS {
            return Err("sparse assembly budget".into());
        }
        Ok(())
    }

    fn add<const N: usize>(
        &mut self,
        offset: usize,
        h: f64,
        e: &Planar,
        ax: &Axial<N>,
    ) -> Result<()> {
        self.volume += e.area * h;
        let n = e.ids.len();
        let mut ids = Vec::new();
        for i in 0..N {
            for (j, &node) in e.ids.iter().enumerate() {
                let next = self.rhs.len();
                let id = *self.nodes.entry((offset + i, node)).or_insert(next);
                if id == next {
                    self.rhs.extend([0.; 3])
                }
                self.rhs[id + 2] -= e.load[j] * ax.load[i] * h;
                ids.push(id)
            }
        }
        for (a, &row) in ids.iter().enumerate() {
            for (b, &col) in ids.iter().enumerate() {
                if row < col {
                    continue;
                }
                let m = (a % n) * n + b % n;
                if e.bed[m] == 0. && e.m[m] == [[0.; 3]; 3] {
                    continue;
                }
                let g = ax.moment[a / n][b / n];
                let tensor = |i: usize, j: usize| {
                    let r = usize::from(i == 2);
                    let c = usize::from(j == 2);
                    e.m[m][i][j] * g[r][c] * [h, 1., 1. / h][r + c]
                };
                let lap =
                    MU * (tensor(0, 0) + tensor(1, 1) + tensor(2, 2)) + e.bed[m] * g[0][0] * h;
                let val = std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        LAMBDA * tensor(i, j) + MU * tensor(j, i) + if i == j { lap } else { 0. }
                    })
                });
                if val != [[0.; 3]; 3] {
                    if self.entries.len() >= MAX_TRIPLETS {
                        self.compact()?;
                    }
                    self.entries
                        .push(Triplet::new(row.try_into()?, col.try_into()?, val));
                }
            }
        }
        Ok(())
    }

    // Every clamped control has all three components fixed. Expand only
    // the free lower triangle into CSC, retaining the blocks for reactions.
    fn displacements(&mut self) -> Result<Vec<f64>> {
        self.compact()?;
        let mut rhs = Vec::new();
        let mut ids = Vec::new();
        for j in (0..self.rhs.len()).step_by(3) {
            if self.fixed.contains(&j) {
                ids.push(None);
            } else {
                ids.push(Some(rhs.len()));
                rhs.extend_from_slice(&self.rhs[j..j + 3]);
            }
        }
        let n = rhs.len();
        if n == 0 {
            return Err("no free controls".into());
        }
        let mut ptr = vec![0u32];
        let mut rows = Vec::<u32>::new();
        let mut values = Vec::new();
        for group in self.entries.chunk_by(|a, b| a.col == b.col) {
            let Some(col) = ids[group[0].col as usize / 3] else {
                continue;
            };
            if col + 1 != ptr.len() {
                return Err("empty stiffness column".into());
            }
            for j in 0..3 {
                for b in group {
                    let Some(row) = ids[b.row as usize / 3] else {
                        continue;
                    };
                    for i in 0..3 {
                        if row + i >= col + j && b.val[i][j] != 0. {
                            rows.push((row + i).try_into()?);
                            values.push(b.val[i][j]);
                        }
                    }
                }
                ptr.push(rows.len().try_into()?);
            }
        }
        if ptr.len() != n + 1 {
            return Err("incomplete stiffness matrix".into());
        }
        let symbolic = SymbolicSparseColMat::new_checked(n, n, ptr, None, rows);
        let a = SparseColMat::new(symbolic, values);
        let y = a
            .sp_cholesky(Side::Lower)
            .map_err(|e| format!("{e:?}"))?
            .solve(Col::from_fn(n, |i| rhs[i]));
        Ok((0..self.rhs.len())
            .map(|i| ids[i / 3].map_or(0., |j| y[j + i % 3]))
            .collect())
    }

    fn solve(mut self, audit: Audit, tr: traces::Traces) -> Result<Solution> {
        let x = self.displacements()?;
        let f = self.rhs;
        let mut r = f.clone();
        for block in self.entries {
            for a in 0..3 {
                for b in 0..3 {
                    let (i, j) = (block.row as usize + a, block.col as usize + b);
                    if i < j {
                        continue;
                    }
                    r[i] -= block.val[a][b] * x[j];
                    if i != j {
                        r[j] -= block.val[a][b] * x[i];
                    }
                }
            }
        }
        if !self.fixed.is_empty() {
            let mut reaction = [0.; 3];
            for i in self.fixed {
                reaction[i % 3] -= r[i];
                r[i] = 0.;
            }
            let balance = reaction[0]
                .hypot(reaction[1])
                .hypot(reaction[2] - self.force)
                / self.force;
            if !balance.is_finite() || balance > 1e-8 {
                return Err("unbalanced support reactions".into());
            }
            eprintln!(
                "force_N {} reaction_N {:?} imbalance {}",
                -self.force, reaction, balance
            );
        }
        let norm2 = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
        let residual = (norm2(&r) / norm2(&f)).sqrt();
        let work = f.iter().enumerate().map(|(i, w)| x[i] * w).sum::<f64>();
        if !(work.is_finite() && work > 0. && residual <= 1e-8) {
            return Err(format!("invalid work or residual {residual}").into());
        }
        Ok(Solution {
            nodes: self.nodes,
            #[cfg(test)]
            force: self.force,
            work,
            residual,
            volume: self.volume,
            displacement: x,
            audit,
            shared: tr.shared,
            gauges: tr.gauges,
        })
    }
}
pub fn run(body: &WideNurbsBody, h: f64) -> Result<Solution> {
    body.validate_interface_orientation()?;
    let p = body
        .parents
        .iter()
        .flat_map(|v| v.degrees[..2].iter().copied())
        .max()
        .unwrap_or(0)
        .max(2);
    let cells = plan(body, p, h)?;
    let tr = traces::Traces::build(body, &cells, p)?;
    let mut xy = vec![[0.; 2]; tr.nodes.len()];
    for (key, &i) in &tr.nodes {
        xy[i] = key.each_ref().map(real)
    }
    let bounds = xy
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
            [a.min(x[0]), b.max(x[0])]
        });
    let mut audit = Audit::default();
    let mut planar = Vec::new();
    let mut levels = BTreeSet::new();
    for (i, c) in cells.iter().enumerate() {
        levels.extend(c.z.clone());
        let e = element::Element::new(c, i, p, &tr)?;
        planar.push(integrate(e, &xy, bounds, &mut audit)?)
    }
    let mut system = System::default();
    let ax = axial()?;
    let mut k = 0;
    for pair in levels.into_iter().collect::<Vec<_>>().windows(2) {
        let len = real(&(&pair[1] - &pair[0]));
        let n = count(len, h)?;
        for j in 0..n {
            let dz = len / n as f64;
            audit.slab(real(&pair[0]) + dz * j as f64, dz)?;
            for (e, c) in planar.iter().zip(&cells) {
                if c.z[0] <= pair[0] && pair[1] <= c.z[1] {
                    system.add(2 * k, len / n as f64, e, &ax)?
                }
            }
            k += 1
        }
    }
    if audit.affine > 1e-8 || audit.jump > 1e-8 {
        return Err(format!("patch error {}, jump {}", audit.affine, audit.jump).into());
    }
    system.solve(audit, tr)
}

pub fn smooth(body: &WideNurbsBody, h: f64) -> Result<Solution> {
    Ok(refined(body, h, &BTreeSet::new())?.solution)
}

pub fn refined(
    body: &WideNurbsBody,
    h: f64,
    marked: &BTreeSet<usize>,
) -> Result<crate::adaptive::Field> {
    loaded(body, h, marked, None)
}
pub fn loaded(
    body: &WideNurbsBody,
    h: f64,
    marked: &BTreeSet<usize>,
    faces: Option<faces::Faces>,
) -> Result<crate::adaptive::Field> {
    profile(body, h, marked, faces, shoulder::Mode::Uniform)
}

pub fn profile(
    body: &WideNurbsBody,
    h: f64,
    marked: &BTreeSet<usize>,
    faces: Option<faces::Faces>,
    grade: shoulder::Mode,
) -> Result<crate::adaptive::Field> {
    if !h.is_finite()
        || h <= 0.
        || body
            .parents
            .iter()
            .any(|v| v.degrees.iter().any(|&p| p > 3))
    {
        return Err("expected finite positive spacing and at most cubic geometry".into());
    }
    body.validate_interface_orientation()?;
    let cells = plan(body, 3, f64::MAX)?;
    let tr = traces::Traces::build(body, &cells, 3)?;
    let mut reg = cubic::Registry::new(&tr, marked);
    reg.shoulder = shoulder::Shoulder::classify(&cells, &tr, faces.as_ref(), grade)?;
    let bounds = tr
        .nodes
        .keys()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
            [a.min(real(&p[0])), b.max(real(&p[0]))]
        });
    let mut audit = Audit::default();
    let mut levels = BTreeSet::new();
    let mut planar = Vec::new();
    let mut patches = vec![];
    let mut slabs = vec![];
    let mut budget = 0;
    for (i, c) in cells.iter().enumerate() {
        levels.extend(c.z.clone());
        let sides = &tr.edges[4 * i..4 * i + 4];
        let patch = cubic::Patch::new(c, sides, h, marked.contains(&i), &mut reg)?;
        budget += patch.ids.len().pow(2);
        if budget > 4000000 {
            return Err("cubic integration budget".into());
        }
        audit.wall(&patch.ids, sides, |uv| patch.sample(uv))?;
        planar.push(integration::integrate_basis(
            &patch.ids,
            &patch.cuts,
            &reg.points,
            bounds,
            &mut audit,
            6,
            |uv| patch.sample(uv),
        )?);
        if faces.is_some() {
            let p = planar.last_mut().unwrap();
            p.load.fill(0.);
            p.bed.fill(0.);
        }
        patches.push(patch);
    }
    let mut system = System::default();
    let mut offset = 0;
    for pair in levels.into_iter().collect::<Vec<_>>().windows(2) {
        let len = real(&(&pair[1] - &pair[0]));
        let n = count(len, h)?
            * if faces.is_some() && !marked.is_empty() {
                2
            } else {
                1
            };
        let grid = reg.shoulder.height(pair, n);
        let n = grid.spans();
        slabs.push(crate::adaptive::Slab {
            grid,
            offset,
            n,
            z: [real(&pair[0]), real(&pair[1])],
        });
        for k in 0..n {
            let ax = cubic::axial(grid, k, &mut audit)?;
            for (e, c) in planar.iter().zip(&cells) {
                if c.z[0] <= pair[0] && pair[1] <= c.z[1] {
                    system.add(
                        offset + k,
                        if grid.uniform() {
                            len / n as f64
                        } else {
                            len * grid.step(k)
                        },
                        e,
                        &ax,
                    )?;
                }
            }
        }
        if let Some(f) = &faces {
            for (e, c) in planar.iter().zip(&cells) {
                if f.fixed.contains(&c.parent) && c.z[0] == pair[0] {
                    for &p in &e.ids {
                        let j = system.nodes[&(offset, p)];
                        system.fixed.extend(j..j + 3);
                    }
                }
                if f.loaded.contains(&c.parent) && c.z[1] == pair[1] {
                    system.force += f.pressure * e.area;
                    for (&p, &v) in e.ids.iter().zip(&e.cap) {
                        let j = system.nodes[&(offset + n + 2, p)];
                        system.rhs[j + 2] -= f.pressure * v;
                    }
                }
            }
        }
        offset += n + 2;
    }
    if audit.affine > 1e-8 || audit.jump > 1e-8 {
        return Err(format!("cubic patch error {}, jump {}", audit.affine, audit.jump).into());
    }
    Ok(crate::adaptive::Field {
        cells,
        patches,
        slabs,
        solution: system.solve(audit, tr)?,
    })
}
