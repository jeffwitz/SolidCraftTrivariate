use super::*;
use traces::{Segment, Traces};

pub fn shape(p: usize, x: f64) -> Vec<[f64; 2]> {
    let node = |i: usize| i as f64 / p as f64;
    (0..=p)
        .map(|i| {
            let mut v = 1.;
            let mut dv = 0.;
            for j in 0..=p {
                if i == j {
                    continue;
                }
                let d = node(i) - node(j);
                dv = (dv * (x - node(j)) + v) / d;
                v *= (x - node(j)) / d;
            }
            [v, dv]
        })
        .collect()
}
pub(crate) fn rational<const N: usize>(
    r: &mut [[f64; N]],
    weights: impl Iterator<Item = f64>,
) -> Result<()> {
    let mut sum = [0.; N];
    for (row, w) in r.iter_mut().zip(weights) {
        for i in 0..N {
            row[i] *= w;
            sum[i] += row[i]
        }
    }
    if !(sum[0] > 0. && sum.iter().all(|v| v.is_finite())) {
        return Err("invalid denominator".into());
    }
    for row in r {
        row[0] /= sum[0];
        for j in 1..N {
            row[j] = (row[j] - row[0] * sum[j]) / sum[0]
        }
    }
    Ok(())
}

pub struct Element<'a> {
    pub ids: Vec<usize>,
    pub cuts: [Vec<f64>; 2],
    pub sides: &'a [Vec<Segment>],
    net: Vec<[f64; 3]>,
    interp: Vec<Vec<f64>>,
    p: usize,
}
pub struct Sample {
    pub tangent: [[f64; 2]; 2],
    pub xy: [f64; 2],
    pub det: f64,
    pub basis: Vec<[f64; 3]>,
}
impl<'a> Element<'a> {
    pub fn new(c: &Cell, i: usize, p: usize, tr: &'a Traces) -> Result<Self> {
        let sides = &tr.edges[4 * i..4 * i + 4];
        let mut ids = Vec::new();
        let mut cuts = [vec![0.], vec![0.]];
        for (s, edge) in sides.iter().enumerate() {
            for piece in edge {
                ids.extend_from_slice(&piece.ids);
                cuts[1 - s / 2].push(piece.range[1])
            }
        }
        for a in &mut cuts {
            a.sort_by(f64::total_cmp);
            a.dedup()
        }
        let inner = (1..p).flat_map(|u| (1..p).map(move |v| u * (p + 1) + v));
        for k in inner.clone() {
            ids.push(tr.nodes[&point(&c.net[k])])
        }
        ids.sort_unstable();
        ids.dedup();
        if ids.len() > 512 {
            return Err("element trace budget".into());
        }
        let mut interp = vec![vec![0.; ids.len()]; c.net.len()];
        for k in inner {
            let id = tr.nodes[&point(&c.net[k])];
            interp[k][ids.binary_search(&id).unwrap()] = 1.;
        }
        let net = c
            .net
            .iter()
            .map(|h| {
                let [x, y] = point(h).each_ref().map(real);
                [x, y, real(&h[2])]
            })
            .collect();
        let mut e = Self {
            ids,
            cuts,
            sides,
            net,
            interp,
            p,
        };
        for s in 0..4 {
            for k in 0..=p {
                let edge = e.edge(s, k as f64 / p as f64)?;
                e.interp[index(p, s / 2, s % 2, k)] = edge.iter().map(|x| x[0]).collect()
            }
        }
        Ok(e)
    }
    fn edge(&self, s: usize, x: f64) -> Result<Vec<[f64; 2]>> {
        let seg = self.sides[s]
            .iter()
            .find(|r| x >= r.range[0] && (x < r.range[1] || r.range[1] == 1.))
            .ok_or("missing trace")?;
        let [a, b] = seg.range;
        let mut r = shape(self.p, (x - a) / (b - a));
        rational(&mut r, seg.weights.iter().copied())?;
        let mut out = vec![[0.; 2]; self.ids.len()];
        for (&id, [v, d]) in seg.ids.iter().zip(r) {
            out[self.ids.binary_search(&id).unwrap()] = [v, d / (b - a)]
        }
        Ok(out)
    }
    pub fn sample(&self, uv: [f64; 2]) -> Result<Sample> {
        let p = self.p;
        let b = uv.map(|x| shape(p, x));
        let mut r = Vec::new();
        for &[u, du] in &b[0] {
            for &[v, dv] in &b[1] {
                r.push([u * v, du * v, u * dv])
            }
        }
        rational(&mut r, self.net.iter().map(|h| h[2]))?;
        let mut f = vec![[0.; 3]; self.ids.len()];
        let mut geom = [[0.; 2]; 3];
        for ((a, h), row) in r.iter().zip(&self.net).zip(&self.interp) {
            for i in 0..3 {
                for j in 0..2 {
                    geom[i][j] += a[i] * h[j]
                }
                for (d, v) in f.iter_mut().zip(row) {
                    d[i] += a[i] * v
                }
            }
        }
        // Lift the difference of the shared and native traces. The corrections
        // vanish at both ends, so opposite boundary prescriptions commute.
        for s in 0..4 {
            let d = s / 2;
            let t = s % 2;
            let other = 1 - d;
            let mut diff = self.edge(s, uv[other])?;
            let mut own = b[other].clone();
            let at = |k| index(p, d, t, k);
            rational(&mut own, (0..=p).map(|k| self.net[at(k)][2]))?;
            for (k, [v, dv]) in own.into_iter().enumerate() {
                for (a, w) in diff.iter_mut().zip(&self.interp[at(k)]) {
                    a[0] -= v * w;
                    a[1] -= dv * w
                }
            }
            let [l, dl] = b[d][p * t];
            for (a, [v, dv]) in f.iter_mut().zip(diff) {
                a[0] += l * v;
                a[1 + d] += dl * v;
                a[1 + other] += l * dv
            }
        }
        physical(geom, f)
    }
}
pub(crate) fn physical(geom: [[f64; 2]; 3], mut f: Vec<[f64; 3]>) -> Result<Sample> {
    let [xy, [xu, yu], [xv, yv]] = geom;
    let det = xu * yv - yu * xv;
    if !det.is_finite() || det <= 0. {
        return Err("nonpositive sampled planar determinant".into());
    }
    for a in &mut f {
        let [v, du, dv] = *a;
        *a = [(yv * du - yu * dv) / det, (xu * dv - xv * du) / det, v]
    }
    Ok(Sample {
        xy,
        tangent: [geom[1], geom[2]],
        det,
        basis: f,
    })
}
