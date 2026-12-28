use super::*;
use element::{shape, Element, Sample};
use solidcraft_trivariate::elasticity::gauss;
pub struct Planar {
    pub ids: Vec<usize>,
    pub area: f64,
    pub cap: Vec<f64>,
    pub load: Vec<f64>,
    pub bed: Vec<f64>,
    pub m: Vec<[[f64; 3]; 3]>,
}
#[derive(Default)]
pub struct Audit {
    pub jump: f64,
    pub affine: f64,
    traces: BTreeMap<(usize, usize), Vec<(usize, f64)>>,
}
impl Audit {
    // Compare all basis coefficients, including zeros away from the trace.
    pub fn wall(
        &mut self,
        ids: &[usize],
        sides: &[Vec<traces::Segment>],
        sample_at: impl Fn([f64; 2]) -> Result<Sample>,
    ) -> Result<()> {
        for (s, segments) in sides.iter().enumerate() {
            for seg in segments {
                for (k, t) in [0.125, 0.5, 0.875].into_iter().enumerate() {
                    let mut uv = [0.; 2];
                    uv[s / 2] = (s % 2) as f64;
                    let [a, b] = seg.range;
                    uv[1 - s / 2] = a + (b - a) * if seg.reverse { 1. - t } else { t };
                    let sample = sample_at(uv)?;
                    let mut row = ids
                        .iter()
                        .copied()
                        .zip(sample.basis.iter().map(|r| r[2]))
                        .collect::<Vec<_>>();
                    if let Some(first) = self.traces.get(&(seg.root, k)) {
                        row.extend(first.iter().map(|&(i, v)| (i, -v)));
                        let mut diff = BTreeMap::new();
                        for (i, v) in row {
                            *diff.entry(i).or_insert(0.) += v;
                        }
                        for v in diff.values() {
                            if !v.is_finite() {
                                return Err("nonfinite trace".into());
                            }
                            self.jump = self.jump.max(v.abs())
                        }
                    } else {
                        self.traces.insert((seg.root, k), row);
                    }
                }
            }
        }
        Ok(())
    }
    // The full patch test factors into the planar and physical axial
    // coordinates, including each factor's partition of unity.
    pub fn slab(&mut self, z: f64, h: f64) -> Result<()> {
        for (t, _) in gauss(4)? {
            let mut err = [-1., 0., -(z + h * t), -1.];
            for (i, [v, d]) in shape(2, t).into_iter().enumerate() {
                let x = z + h * (i as f64 / 2.);
                err[0] += v;
                err[1] += d / h;
                err[2] += x * v;
                err[3] += x * d / h;
            }
            for v in err {
                if !v.is_finite() {
                    return Err("nonfinite axial test".into());
                }
                self.affine = self.affine.max(v.abs());
            }
        }
        Ok(())
    }
    fn patch(&mut self, ids: &[usize], xy: &[[f64; 2]], s: &Sample) -> Result<()> {
        let [x, y] = s.xy;
        let mut err = [[-1., 0., 0.], [0., -1., 0.], [-x, -y, -1.]];
        for (&id, a) in ids.iter().zip(&s.basis) {
            let [u, v] = xy[id];
            for i in 0..3 {
                for (e, v) in err[i].iter_mut().zip([u, v, 1.]) {
                    *e += a[i] * v
                }
            }
        }
        for v in err.into_iter().flatten() {
            if !v.is_finite() {
                return Err("nonfinite patch test".into());
            }
            self.affine = self.affine.max(v.abs());
        }
        Ok(())
    }
}
fn rule(cuts: &[f64], order: usize) -> Result<Vec<(f64, f64)>> {
    let mut out = Vec::new();
    for pair in cuts.windows(2) {
        let h = pair[1] - pair[0];
        for (t, w) in gauss(order)? {
            out.push((pair[0] + h * t, w * h))
        }
    }
    Ok(out)
}
pub fn integrate(
    e: Element,
    xy: &[[f64; 2]],
    bounds: [f64; 2],
    audit: &mut Audit,
) -> Result<Planar> {
    audit.wall(&e.ids, e.sides, |uv| e.sample(uv))?;
    integrate_basis(&e.ids, &e.cuts, xy, bounds, audit, 5, |uv| e.sample(uv))
}
pub fn integrate_basis(
    ids: &[usize],
    cuts: &[Vec<f64>; 2],
    xy: &[[f64; 2]],
    bounds: [f64; 2],
    audit: &mut Audit,
    order: usize,
    sample: impl Fn([f64; 2]) -> Result<Sample>,
) -> Result<Planar> {
    let n = ids.len();
    let mut load = vec![0.; n];
    let mut bed = vec![0.; n * n];
    let mut m = vec![[[0.; 3]; 3]; n * n];
    let mut area = 0.;
    let mut cap = vec![0.; n];
    let [lo, hi] = bounds;
    let vs = rule(&cuts[1], order)?;
    for (u, wu) in rule(&cuts[0], order)? {
        for &(v, wv) in &vs {
            let s = sample([u, v])?;
            audit.patch(ids, xy, &s)?;
            let w = wu * wv * s.det;
            let g = |x: f64| (-((s.xy[0] - x) / (0.25 * (hi - lo))).powi(2)).exp();
            let foundation = 2e4 * g(lo);
            let force = g(hi);
            area += w;
            let active = s
                .basis
                .iter()
                .enumerate()
                .filter(|(_, r)| **r != [0.; 3])
                .collect::<Vec<_>>();
            for &(i, a) in &active {
                cap[i] += w * a[2];
                load[i] += w * a[2] * force;
                for &(j, b) in &active {
                    bed[i * n + j] += w * a[2] * b[2] * foundation;
                    for r in 0..3 {
                        for c in 0..3 {
                            m[i * n + j][r][c] += w * a[r] * b[c]
                        }
                    }
                }
            }
        }
    }
    Ok(Planar {
        ids: ids.to_vec(),
        area,
        cap,
        load,
        bed,
        m,
    })
}
pub struct Axial<const N: usize = 3> {
    pub moment: [[[[f64; 2]; 2]; N]; N],
    pub load: [f64; N],
}
impl<const N: usize> Default for Axial<N> {
    fn default() -> Self {
        Self {
            load: [0.; N],
            moment: [[[[0.; 2]; 2]; N]; N],
        }
    }
}
pub fn axial() -> Result<Axial> {
    let mut a = Axial::default();
    for (t, w) in gauss(4)? {
        let b = shape(2, t);
        for i in 0..3 {
            a.load[i] += w * b[i][0];
            for j in 0..3 {
                for r in 0..2 {
                    for c in 0..2 {
                        a.moment[i][j][r][c] += w * b[i][r] * b[j][c]
                    }
                }
            }
        }
    }
    Ok(a)
}
