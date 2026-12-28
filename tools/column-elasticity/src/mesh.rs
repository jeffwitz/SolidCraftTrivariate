use super::*;
use solidcraft_trivariate::{
    constraint_system::Ratio, exact::bezier::evaluate, nurbs_volume::WideNurbsVolume,
};
pub type Interval = [Q; 2];
pub type H = [Q; 3];
pub struct Cell {
    pub parent: usize,
    pub z: Interval,
    pub uv: [Interval; 2],
    pub net: Vec<H>,
}
pub fn q(x: Ratio) -> Q {
    Q::new(x.numerator().into(), x.denominator().into())
}
pub fn int(x: i128) -> Q {
    Q::from_integer(x.into())
}
pub fn real(v: &Q) -> f64 {
    v.to_f64().unwrap_or(f64::NAN)
}
pub fn mix(x: &Interval, t: &Q) -> Q {
    &x[0] + (&x[1] - &x[0]) * t
}
pub fn local(x: &Interval, s: &Q) -> Q {
    (s - &x[0]) / (&x[1] - &x[0])
}
pub fn stations(x: &Interval, n: usize) -> Vec<Q> {
    (0..=n)
        .map(|k| mix(x, &Q::new(k.into(), n.into())))
        .collect()
}
pub fn point(h: &H) -> [Q; 2] {
    [&h[0] / &h[2], &h[1] / &h[2]]
}
pub fn index(p: usize, d: usize, t: usize, k: usize) -> usize {
    if d == 0 {
        t * p * (p + 1) + k
    } else {
        k * (p + 1) + t * p
    }
}
pub fn count(len: f64, h: f64) -> Result<usize> {
    // Keep the reviewer's tie break at integral subdivision counts.
    let n = (len / h - 1e-9).ceil();
    if !n.is_finite() || n > 4096. {
        return Err("mesh subdivision budget".into());
    }
    Ok((n as usize).max(1))
}
pub fn height(v: &WideNurbsVolume) -> Result<Interval> {
    let n = v.shape[2];
    if v.degrees[2] != 1
        || v.domain()
            .map_err(|e| format!("{e:?}"))?
            .iter()
            .any(|a| a.map(q) != [int(0), int(1)])
    {
        return Err("expected unit parameters and linear height".into());
    }
    let z = [0, n - 1].map(|i| int(v.controls[i][2]) / int(v.controls[i][3]));
    if z[0] >= z[1] {
        return Err("nonpositive height".into());
    }
    for row in v.controls.chunks_exact(n) {
        for (k, c) in row.iter().enumerate() {
            if [0, 1, 3].iter().any(|&i| c[i] != row[0][i])
                || int(c[2]) != mix(&z, &q(v.knots[2][k + 1])) * int(c[3])
            {
                return Err("expected vertical affine extrusion".into());
            }
        }
    }
    Ok(z)
}
struct Patch {
    uv: [Interval; 2],
    net: Vec<H>,
    cols: usize,
}
impl Patch {
    fn sample(&self, uv: &[Interval; 2], p: usize) -> Vec<H> {
        let [u, v] = [0, 1].map(|d| {
            stations(&uv[d], p)
                .iter()
                .map(|x| local(&self.uv[d], x))
                .collect::<Vec<_>>()
        });
        let mut out = Vec::new();
        for x in u {
            // Rows are indexed by u and each row runs along v.
            for y in &v {
                let across = self
                    .net
                    .chunks_exact(self.cols)
                    .map(|r| evaluate(r, y))
                    .collect::<Vec<_>>();
                out.push(evaluate(&across, &x))
            }
        }
        out
    }
    fn lengths(&self, p: usize) -> [f64; 2] {
        let xy = self
            .sample(&self.uv, p)
            .iter()
            .map(|h| point(h).each_ref().map(real))
            .collect::<Vec<_>>();
        [0, 1].map(|d| {
            (0..=p)
                .map(|k| {
                    let at = |i: usize| {
                        if d == 0 {
                            xy[i * (p + 1) + k]
                        } else {
                            xy[k * (p + 1) + i]
                        }
                    };
                    (0..p)
                        .map(|i| {
                            let ([x, y], [a, b]) = (at(i), at(i + 1));
                            (x - a).hypot(y - b)
                        })
                        .sum()
                })
                .fold(0., f64::max)
        })
    }
}
pub fn plan(body: &WideNurbsBody, p: usize, h: f64) -> Result<Vec<Cell>> {
    if !h.is_finite()
        || h <= 0.
        || !body.embedded_edges.is_empty()
        || body.parents.is_empty()
        || p > 3
    {
        return Err("expected positive spacing and unfurled linear to cubic columns".into());
    }
    let mut cells = Vec::new();
    for (parent, v) in body.parents.iter().enumerate() {
        let z = height(v)?;
        let mut spans = Vec::new();
        let mut counts = BTreeMap::new();
        for view in v.extract_bezier().map_err(|e| format!("{e:?}"))? {
            if view.domain[2][0].numerator() != 0 {
                continue;
            }
            let uv = [0, 1].map(|d| view.domain[d].map(q));
            let net = view
                .block
                .controls
                .iter()
                .step_by(2)
                .map(|c| [0, 1, 3].map(|j| int(c[j])))
                .collect();
            let patch = Patch {
                uv,
                net,
                cols: v.degrees[1] + 1,
            };
            for (d, len) in patch.lengths(p).into_iter().enumerate() {
                let n = counts.entry((d, patch.uv[d].clone())).or_insert(1usize);
                *n = (*n).max(count(len, h)?);
            }
            spans.push(patch)
        }
        for patch in spans {
            let [xs, ys] =
                [0, 1].map(|d| stations(&patch.uv[d], counts[&(d, patch.uv[d].clone())]));
            for a in xs.windows(2) {
                for b in ys.windows(2) {
                    if cells.len() >= 20000 {
                        return Err("planar mesh budget".into());
                    }
                    let uv = [a, b].map(|x| [x[0].clone(), x[1].clone()]);
                    let net = patch.sample(&uv, p);
                    cells.push(Cell {
                        parent,
                        z: z.clone(),
                        uv,
                        net,
                    })
                }
            }
        }
    }
    Ok(cells)
}
