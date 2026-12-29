use super::*;
mod boundary;
mod equilibrium;
use equilibrium::{accumulate, Balance};
pub mod parents;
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
/// Lame parameters [mu, lambda] of the fixed studies.
pub const STEEL: [f64; 2] = [MU, LAMBDA];
type Block = Triplet<u32, u32, [[f64; 3]; 3]>;
// Keep the previous triplet memory budget, including on 32-bit hosts.
const MAX_TRIPLETS: usize =
    32_000_000 * std::mem::size_of::<Triplet<usize, usize, f64>>() / std::mem::size_of::<Block>();
struct System {
    lame: [f64; 2],
    // Clamped controls of each cap in turn, a shared control with the first.
    held: BTreeMap<Surface, BTreeSet<usize>>,
    nodes: BTreeMap<(usize, usize), usize>,
    rhs: Vec<f64>,
    entries: Vec<Block>,
    volume: f64,
    fixed: BTreeMap<usize, f64>,
    // Sum of the applied tractions, and of their magnitudes.
    applied: [f64; 3],
    load: f64,
}
/// A complete horizontal cap: its parent and whether it is the upper one.
pub type Cap = (usize, bool);
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum Surface {
    Cap(Cap),
    Wall(usize),
}
#[derive(Clone, Debug, Default)]
pub struct WallLoad {
    pub pressure: f64,
    pub traction: [f64; 3],
}
/// All loads are in N and mm. Pressure is positive inward.
#[derive(Clone, Debug, Default)]
pub struct Conditions {
    pub clamped: BTreeSet<Cap>,
    pub supports: BTreeMap<Surface, [Option<f64>; 3]>,
    pub walls: BTreeMap<usize, WallLoad>,
    pub body_force: [f64; 3],
    pub traction: BTreeMap<Cap, [f64; 3]>,
}
pub struct Solution {
    pub(super) total_reaction: [f64; 3],
    pub lame: [f64; 2],
    pub applied: [f64; 3],
    pub reactions: Vec<(Surface, [f64; 3])>,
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
    fn new(lame: [f64; 2]) -> Self {
        System {
            lame,
            held: BTreeMap::new(),
            nodes: BTreeMap::new(),
            rhs: vec![],
            entries: vec![],
            volume: 0.,
            fixed: BTreeMap::new(),
            applied: [0.; 3],
            load: 0.,
        }
    }

    // Multiple elements contribute to the same symmetric matrix entry.
    // Bound temporary memory even when inter-element continuity is high.
    fn compact(&mut self) -> Result<()> {
        self.entries.sort_unstable_by_key(|t| (t.col, t.row));
        let mut lost = [[0.; 3]; 3];
        self.entries.dedup_by(|rhs, lhs| {
            if (rhs.row, rhs.col) != (lhs.row, lhs.col) {
                lost = [[0.; 3]; 3];
                return false;
            }
            for i in 0..3 {
                for j in 0..3 {
                    accumulate(&mut lhs.val[i][j], &mut lost[i][j], rhs.val[i][j]);
                }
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
        let [mu, lambda] = self.lame;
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
                    mu * (tensor(0, 0) + tensor(1, 1) + tensor(2, 2)) + e.bed[m] * g[0][0] * h;
                let val = std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        lambda * tensor(i, j) + mu * tensor(j, i) + if i == j { lap } else { 0. }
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

    // Eliminate individual prescribed components, retaining K for reactions.
    fn free_matrix(
        &self,
        ids: &[Option<usize>],
        rhs: &mut [f64],
    ) -> Result<SparseColMat<u32, f64>> {
        let n = rhs.len();
        let mut ptr = vec![0u32];
        let mut rows = Vec::<u32>::new();
        let mut values = Vec::new();
        for group in self.entries.chunk_by(|a, b| a.col == b.col) {
            for j in 0..3 {
                let c = group[0].col as usize + j;
                for b in group {
                    for i in 0..3 {
                        let r = b.row as usize + i;
                        let k = b.val[i][j];
                        if r < c || k == 0. {
                            continue;
                        }
                        match (ids[r], ids[c]) {
                            (Some(row), Some(_)) => {
                                rows.push(row.try_into()?);
                                values.push(k);
                            }
                            (Some(row), None) => rhs[row] -= k * self.fixed[&c],
                            (None, Some(col)) => rhs[col] -= k * self.fixed[&r],
                            _ => (),
                        }
                    }
                }
                let Some(col) = ids[c] else {
                    continue;
                };
                if col + 1 != ptr.len() {
                    return Err("empty stiffness column".into());
                }
                ptr.push(rows.len().try_into()?);
            }
        }
        if ptr.len() != n + 1 {
            return Err("incomplete stiffness matrix".into());
        }
        rows.shrink_to_fit();
        values.shrink_to_fit();
        let symbolic = SymbolicSparseColMat::new_checked(n, n, ptr, None, rows);
        Ok(SparseColMat::new(symbolic, values))
    }

    fn displacements(&mut self, translations: bool) -> Result<(Vec<f64>, Vec<f64>, Balance)> {
        self.compact()?;
        // Release duplicate span contributions before the Cholesky peak.
        self.entries.shrink_to_fit();
        if translations {
            self.check_translations()?;
        }
        let mut rhs = Vec::new();
        let mut ids = Vec::new();
        for (j, &f) in self.rhs.iter().enumerate() {
            if self.fixed.contains_key(&j) {
                ids.push(None);
            } else {
                ids.push(Some(rhs.len()));
                rhs.push(f);
            }
        }
        let n = rhs.len();
        if n == 0 {
            return Err("no free controls".into());
        }
        let a = self.free_matrix(&ids, &mut rhs)?;
        let factor = a.sp_cholesky(Side::Lower).map_err(|e| format!("{e:?}"))?;
        drop(a);
        let y = factor.solve(Col::from_fn(n, |i| rhs[i]));
        let mut x = ids
            .iter()
            .enumerate()
            .map(|(i, id)| id.map_or_else(|| self.fixed[&i], |j| y[j]))
            .collect::<Vec<_>>();
        // Refine only a failed native equilibrium. Reuse the same factor
        // and original loads. Prescribed values remain fixed throughout.
        let mut remaining = if translations { 3 } else { 0 };
        loop {
            let r = self.imbalance(&x, translations);
            let balance = self.balance(&x, &r);
            match balance.check() {
                Ok(()) => return Ok((x, r, balance)),
                Err(error) if remaining == 0 => return Err(error),
                Err(_) => {}
            }
            for (&id, &v) in ids.iter().zip(&r) {
                if let Some(j) = id {
                    rhs[j] = v;
                }
            }
            let delta = factor.solve(Col::from_fn(n, |i| rhs[i]));
            for (v, &id) in x.iter_mut().zip(&ids) {
                if let Some(j) = id {
                    *v += delta[j];
                }
            }
            remaining -= 1;
        }
    }

    fn solve(self, audit: Audit, tr: traces::Traces) -> Result<Solution> {
        self.solve_reactions(audit, tr, &mut [])
    }

    // Parent studies reserve one prescribed translation per support.
    fn solve_reactions(
        mut self,
        audit: Audit,
        tr: traces::Traces,
        forces: &mut [[f64; 3]],
    ) -> Result<Solution> {
        let (
            x,
            r,
            Balance {
                reaction,
                work,
                residual,
                imbalance,
            },
        ) = self.displacements(!forces.is_empty())?;
        let mut reactions = Vec::new();
        if let Some(balance) = imbalance {
            for (cap, controls) in &self.held {
                let mut sum = [0.; 3];
                for &i in controls {
                    sum[i % 3] -= r[i];
                }
                reactions.push((*cap, sum));
            }
            for &i in self.fixed.keys() {
                if let Some(force) = forces.get_mut(i / 3) {
                    force[i % 3] -= r[i];
                }
            }
            if !self.held.is_empty() {
                eprintln!(
                    "force_N {} reaction_N {:?} imbalance {}",
                    self.applied[2], reaction, balance
                );
            }
        }
        Ok(Solution {
            total_reaction: reaction,
            nodes: self.nodes,
            lame: self.lame,
            applied: self.applied,
            reactions,
            #[cfg(test)]
            force: -self.applied[2],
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
    let mut system = System::new(STEEL);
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
    let conditions = faces.as_ref().map(|f| Conditions {
        clamped: f.fixed.iter().map(|&i| (i, false)).collect(),
        traction: f
            .loaded
            .iter()
            .map(|&i| ((i, true), [0., 0., -f.pressure]))
            .collect(),
        ..Conditions::default()
    });
    general(
        body,
        h,
        marked,
        conditions.as_ref(),
        faces.as_ref(),
        grade,
        STEEL,
    )
}

/// Any clamps and uniform tractions on complete horizontal caps.
pub fn general(
    body: &WideNurbsBody,
    h: f64,
    marked: &BTreeSet<usize>,
    conditions: Option<&Conditions>,
    graded: Option<&faces::Faces>,
    grade: shoulder::Mode,
    lame: [f64; 2],
) -> Result<crate::adaptive::Field> {
    prepare(body, h, marked, conditions.is_some(), graded, grade)?.finish(conditions, lame)
}

pub(crate) struct Assembly {
    pub cells: Vec<Cell>,
    pub patches: Vec<cubic::Patch>,
    pub planar: Vec<integration::Planar>,
    pub points: Vec<[f64; 2]>,
    h: f64,
    tr: traces::Traces,
    shoulder: shoulder::Shoulder,
    levels: BTreeSet<Q>,
    audit: Audit,
    refine: bool,
}

pub(crate) fn prepare(
    body: &WideNurbsBody,
    h: f64,
    marked: &BTreeSet<usize>,
    loaded: bool,
    graded: Option<&faces::Faces>,
    grade: shoulder::Mode,
) -> Result<Assembly> {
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
    reg.shoulder = shoulder::Shoulder::classify(&cells, &tr, graded, grade)?;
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
        if loaded {
            let p = planar.last_mut().unwrap();
            p.load.fill(0.);
            p.bed.fill(0.);
        }
        patches.push(patch);
    }

    Ok(Assembly {
        cells,
        patches,
        planar,
        points: reg.points,
        h,
        tr,
        shoulder: reg.shoulder,
        levels,
        audit,
        refine: loaded && !marked.is_empty(),
    })
}

impl Assembly {
    pub(crate) fn finish(
        self,
        conditions: Option<&Conditions>,
        lame: [f64; 2],
    ) -> Result<crate::adaptive::Field> {
        self.finish_with(conditions, lame, &[])
    }

    pub(crate) fn finish_with(
        self,
        conditions: Option<&Conditions>,
        lame: [f64; 2],
        walls: &[host::Wall],
    ) -> Result<crate::adaptive::Field> {
        let Self {
            cells,
            points,
            patches,
            planar,
            h,
            tr,
            shoulder,
            mut levels,
            mut audit,
            refine,
            ..
        } = self;
        let mut heights = vec![];
        let mut active = vec![];
        if let Some(f) = conditions {
            for (id, w) in walls.iter().enumerate() {
                if f.walls.contains_key(&id) || f.supports.contains_key(&Surface::Wall(id)) {
                    levels.extend(w.z.clone());
                    active.push((id, w));
                }
            }
        }
        let mut slabs = vec![];
        let mut system = System::new(lame);
        let mut offset = 0;
        for pair in levels.into_iter().collect::<Vec<_>>().windows(2) {
            let len = real(&(&pair[1] - &pair[0]));
            let n = count(len, h)? * if refine { 2 } else { 1 };
            let grid = shoulder.height(pair, n);
            let n = grid.spans();
            slabs.push(crate::adaptive::Slab {
                grid,
                offset,
                n,
                z: [real(&pair[0]), real(&pair[1])],
            });
            heights.truncate(offset);
            for j in 0..n + 3 {
                let u = (1..=3).map(|d| cubic::knot(grid, j + d)).sum::<f64>() / 3.;
                heights.push(real(&pair[0]) + len * u);
            }
            for k in 0..n {
                let ax = cubic::axial(grid, k, &mut audit)?;
                let dz = if grid.uniform() {
                    len / n as f64
                } else {
                    len * grid.step(k)
                };
                for (e, c) in planar.iter().zip(&cells) {
                    if c.z[0] <= pair[0] && pair[1] <= c.z[1] {
                        system.add(offset + k, dz, e, &ax)?;
                        if let Some(f) = conditions {
                            system.volume_load(offset + k, dz, e, &ax, f.body_force);
                        }
                    }
                }
                if let Some(f) = conditions {
                    for &(id, w) in &active {
                        if w.z[0] <= pair[0] && pair[1] <= w.z[1] {
                            system.wall_span(offset + k, dz, &ax, id, w, f)?;
                        }
                    }
                }
            }
            if let Some(f) = conditions {
                for (e, c) in planar.iter().zip(&cells) {
                    for (upper, z, layer) in [(false, 0, offset), (true, 1, offset + n + 2)] {
                        if c.z[z] != pair[z] {
                            continue;
                        }
                        let cap = (c.parent, upper);
                        let face = Surface::Cap(cap);
                        let prescribed = f
                            .supports
                            .get(&face)
                            .copied()
                            .or_else(|| f.clamped.contains(&cap).then_some([Some(0.); 3]));
                        if let Some(values) = prescribed {
                            for &p in &e.ids {
                                system.constrain(face, system.nodes[&(layer, p)], values)?;
                            }
                        }
                        if let Some(t) = f.traction.get(&cap) {
                            system.load += e.area * t.iter().map(|x| x * x).sum::<f64>().sqrt();
                            for d in 0..3 {
                                system.applied[d] += t[d] * e.area;
                            }
                            for (&p, &v) in e.ids.iter().zip(&e.cap) {
                                let j = system.nodes[&(layer, p)];
                                for d in 0..3 {
                                    system.rhs[j + d] += t[d] * v;
                                }
                            }
                        }
                    }
                }
            }
            offset += n + 2;
        }
        if audit.affine > 1e-8 || audit.jump > 1e-8 {
            return Err(format!("cubic patch error {}, jump {}", audit.affine, audit.jump).into());
        }
        if conditions.is_some() {
            system.restrained(&points, &heights)?;
        }
        Ok(crate::adaptive::Field {
            cells,
            patches,
            slabs,
            solution: system.solve(audit, tr)?,
        })
    }
}
