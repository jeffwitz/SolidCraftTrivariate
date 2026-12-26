use super::*;
use faer::{
    prelude::*,
    sparse::{SparseColMat, Triplet},
    Side,
};
use integration::{axial, integrate, Audit, Axial, Planar};
const E: f64 = 210000.;
const NU: f64 = 0.3;
pub(crate) const MU: f64 = E / 2. / (1. + NU);
pub(crate) const LAMBDA: f64 = E * NU / (1. + NU) / (1. - 2. * NU);
#[derive(Default)]
struct System {
    nodes: BTreeMap<(usize, usize), usize>,
    rhs: Vec<f64>,
    entries: Vec<Triplet<usize, usize, f64>>,
    volume: f64,
}
pub struct Solution {
    pub nodes: BTreeMap<(usize, usize), usize>,
    pub work: f64,
    pub residual: f64,
    pub volume: f64,
    pub displacement: Vec<f64>,
    pub audit: Audit,
    pub shared: usize,
    pub gauges: usize,
}
impl System {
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
                for i in 0..3 {
                    for j in 0..3 {
                        if row + i >= col + j {
                            let v = LAMBDA * tensor(i, j)
                                + MU * tensor(j, i)
                                + if i == j { lap } else { 0. };
                            if self.entries.len() >= 32000000 {
                                return Err("sparse assembly budget".into());
                            }
                            self.entries.push(Triplet::new(row + i, col + j, v));
                        }
                    }
                }
            }
        }
        Ok(())
    }
    fn solve(self, audit: Audit, tr: traces::Traces) -> Result<Solution> {
        let f = self.rhs;
        let n = f.len();
        let a = SparseColMat::try_new_from_triplets(n, n, &self.entries)
            .map_err(|e| format!("{e:?}"))?;
        drop(self.entries);
        let x = a
            .sp_cholesky(Side::Lower)
            .map_err(|e| format!("{e:?}"))?
            .solve(Col::from_fn(n, |i| f[i]));
        let mut r = f.clone();
        for Triplet {
            row: i,
            col: j,
            val: &v,
        } in a.triplet_iter()
        {
            r[i] -= v * x[j];
            if i != j {
                r[j] -= v * x[i]
            }
        }
        let norm2 = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
        let residual = (norm2(&r) / norm2(&f)).sqrt();
        let work = f.iter().enumerate().map(|(i, w)| x[i] * w).sum::<f64>();
        if !(work.is_finite() && work > 0. && residual <= 1e-8) {
            return Err(format!("invalid work or residual {residual}").into());
        }
        Ok(Solution {
            nodes: self.nodes,
            work,
            residual,
            volume: self.volume,
            displacement: (0..n).map(|i| x[i]).collect(),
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
        patches.push(patch);
    }
    let mut system = System::default();
    let mut offset = 0;
    for pair in levels.into_iter().collect::<Vec<_>>().windows(2) {
        let len = real(&(&pair[1] - &pair[0]));
        let n = count(len, h)?;
        slabs.push(crate::adaptive::Slab {
            offset,
            n,
            z: [real(&pair[0]), real(&pair[1])],
        });
        for k in 0..n {
            let ax = cubic::axial(n, k, &mut audit)?;
            for (e, c) in planar.iter().zip(&cells) {
                if c.z[0] <= pair[0] && pair[1] <= c.z[1] {
                    system.add(offset + k, len / n as f64, e, &ax)?;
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
