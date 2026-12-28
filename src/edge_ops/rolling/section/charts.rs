//! Eight hexahedral charts over a convex reference polygon. Two collars
//! follow the actual envelope. Two continue the exact supporting walls.
//! Four tensor bricks complete the core with matching full faces.
use super::*;
use crate::exact::spline::MAX_DEGREE;
use crate::exact::spline_tensor::interpolate_line;

pub(in crate::edge_ops::rolling) enum Strip {
    Core,
    Wall(usize),
    Round(usize),
}
pub(in crate::edge_ops::rolling) struct Chart {
    pub(in crate::edge_ops::rolling) quad: Quad,
    pub(in crate::edge_ops::rolling) kind: Strip,
}

pub(in crate::edge_ops::rolling) fn layout(c: &[Q; 2]) -> Vec<Chart> {
    let d: [Q; 2] = from_fn(|i| &c[i] + &c[i]);
    let e: [Q; 2] = from_fn(|i| &d[i] + &c[i]);
    let mid = from_fn(|i| &c[i] / Q::from_integer(4.into()));
    let mut charts = vec![];
    for i in 0..2 {
        let mut a = [Q::zero(), Q::zero()];
        a[i] = c[i].clone();
        let mut end = a.clone();
        end[i] = Q::one();
        let mut p = d.clone();
        p[i] = e[i].clone();
        let mut outer = d.clone();
        outer[i] = Q::one();
        charts.push(Chart {
            quad: [a.clone(), mid.clone(), p.clone(), d.clone()],
            kind: Strip::Round(i),
        });
        charts.push(Chart {
            quad: [a, end, p, outer],
            kind: Strip::Wall(i),
        });
    }
    for u in [0, 1] {
        for v in [0, 1] {
            let at = |i: usize, j: usize| match j {
                0 => d[i].clone(),
                1 => e[i].clone(),
                _ => Q::one(),
            };
            charts.push(Chart {
                quad: from_fn(|n| [at(0, u + n % 2), at(1, v + n / 2)]),
                kind: Strip::Core,
            });
        }
    }
    charts
}
fn interpolate(a: &Q, b: &Q, t: &Q) -> Q {
    a + (b - a) * t
}
impl Section<'_> {
    fn evaluate(&self, u: &Q, p: &[Q; 2]) -> H {
        let mut uvw = from_fn(|_| u.clone());
        for i in 0..2 {
            uvw[self.axis(i)] = self.inward(i, &p[i]);
        }
        let net: Vec<H> = self
            .source
            .controls
            .iter()
            .map(|h| h.map(|n| Q::new(n.into(), h[3].into())))
            .collect();
        bezier::tensor_value(self.source.degrees, &net, &uvw)
    }
    // A longitudinal section uses independent first and second support
    // stations. Interpolate between them only across the common core.
    fn base(&self, chart: &Chart, x: &Q, z: &Q, y: &Q) -> H {
        let uv = self
            .env
            .trims
            .each_ref()
            .map(|line| bezier::evaluate(line, x));
        let q = &chart.quad;
        let level = |k: usize, j: usize| interpolate(&q[2 * j][k], &q[2 * j + 1][k], z);
        let point = |y: &Q| from_fn(|k| interpolate(&level(k, 0), &level(k, 1), y));
        let core = |p: [Q; 2]| {
            let start = &self.cut[0] + &self.cut[0];
            let u = interpolate(
                &uv[1][0],
                &uv[0][0],
                &((&p[0] - &start) / (Q::one() - &start)),
            );
            self.evaluate(&u, &p)
        };
        let Strip::Wall(i) = chart.kind else {
            return core(point(y));
        };
        if y.is_one() {
            return core(point(y));
        }
        let mut wall = point(&Q::zero());
        wall[i] = interpolate(&self.inward(i, &uv[i][1]), &Q::one(), z);
        let a = self.evaluate(&uv[i][0], &wall);
        if y.is_zero() {
            return a;
        }
        let b = core(point(&Q::one()));
        // Linear loft plus the opposite wall's departure from its chord.
        // The correction vanishes at the collar and both bounding layers.
        let far =
            |t: &Q| self.evaluate(&uv[i][0], &from_fn(|k| interpolate(&q[1][k], &q[3][k], t)));
        let lo = far(&Q::zero());
        let hi = far(&Q::one());
        let c = far(y);
        from_fn(|k| interpolate(&a[k], &b[k], y) + z * (&c[k] - interpolate(&lo[k], &hi[k], y)))
    }

    fn collar(&self, i: usize, n: usize, m: usize) -> Result<Vec<H>> {
        let mut out = vec![];
        let gauge = &self.env.controls[0][3];
        for line in self.env.controls.chunks_exact(4) {
            let (left, mut right) = bezier::split(line, &Q::new(1.into(), 2.into()));
            right.reverse();
            let half = if i == 0 { left } else { right };
            out.extend(
                bezier::elevate(&half, m)?
                    .into_iter()
                    .map(|h| h.map(|v| v / gauge)),
            );
        }
        let mut cols = vec![];
        for j in 0..=m {
            let line: Vec<_> = out.iter().skip(j).step_by(m + 1).cloned().collect();
            cols.push(bezier::elevate(&line, n)?);
        }
        Ok((0..(m + 1) * (n + 1))
            .map(|k| cols[k % (m + 1)][k / (m + 1)].clone())
            .collect())
    }

    fn degrees(&self, chart: &Chart, uniform: bool) -> [usize; 3] {
        let fit = self.env.trims[0].len() - 1;
        let [s, a, b] = from_fn(|i| self.source.degrees[(self.k + i) % 3]);
        // In the core the station is affine in a and independent of b.
        let along = [s + a, b.max(2)];
        match chart.kind {
            Strip::Core => [fit * s, s + a, b],
            Strip::Wall(i) => [fit * (s + [a, b][i]), along[i], [b, a][i]],
            Strip::Round(i) => {
                let bound = if uniform { s + a.max(b) + 1 } else { s };
                [self.env.degrees[0].max(fit * bound), 3.max(along[i]), 1]
            }
        }
    }

    // Exact tensor interpolation at known polynomial degrees. The outer
    // collar is the actual homogeneous half-envelope, never resampled.
    fn layers(&self, chart: &Chart, [n, m, r]: [usize; 3]) -> Result<Vec<Vec<H>>> {
        let at = |i: usize, d: usize| Q::new(i.into(), d.into());
        let mut layers = vec![];
        for l in 0..=r {
            if let (Strip::Round(i), 0) = (&chart.kind, l) {
                layers.push(self.collar(*i, n, m)?);
                continue;
            }
            let y = at(l, r);
            let mut rows = vec![];
            for i in 0..=n {
                let x = at(i, n);
                let samples: Vec<_> = (0..=m)
                    .map(|j| self.base(chart, &x, &at(j, m), &y))
                    .collect();
                rows.push(interpolate_line(&samples)?);
            }
            let mut cols = vec![];
            for j in 0..=m {
                let samples: Vec<_> = rows.iter().map(|row| row[j].clone()).collect();
                cols.push(interpolate_line(&samples)?);
            }
            layers.push(
                (0..(m + 1) * (n + 1))
                    .map(|k| cols[k % (m + 1)][k / (m + 1)].clone())
                    .collect(),
            );
        }
        if r > 1 {
            for k in 0..layers[0].len() {
                let samples: Vec<_> = layers.iter().map(|layer| layer[k].clone()).collect();
                for (layer, h) in layers.iter_mut().zip(interpolate_line(&samples)?) {
                    layer[k] = h;
                }
            }
        }
        Ok(layers)
    }

    pub(super) fn build(
        &self,
        op: &str,
        uniform: bool,
        witnesses: &mut [bool; 2],
    ) -> Result<(Vec<Block>, Vec<WideNurbsVolume>)> {
        let mut cells = vec![];
        let mut parents = vec![];
        for (i, mut chart) in layout(&self.cut).into_iter().enumerate() {
            let degrees = self.degrees(&chart, uniform);
            let [n, m, r] = degrees;
            if degrees.iter().any(|d| *d > MAX_DEGREE) {
                return Err("rounded section exceeds the native degree budget");
            }
            let layers = self.layers(&chart, degrees)?;
            let flip = matches!(chart.kind, Strip::Round(0) | Strip::Wall(1))
                ^ (self.upper[0] != self.upper[1]);
            if flip {
                chart.quad.swap(0, 1);
                chart.quad.swap(2, 3);
            }
            let mut net = vec![];
            for row in 0..=n {
                for j in 0..=m {
                    let k = row * (m + 1) + if flip { m - j } else { j };
                    for layer in &layers {
                        net.push(layer[k].clone());
                    }
                }
            }

            let mut shape = [n + 1, m + 1, r + 1];
            if !uniform && self.source.degrees != [1; 3] {
                (shape, net) = crate::exact::spline_tensor::compact_bezier_axis(shape, &net, 0)
                    .map_err(|_| "unverified station degree reduction")?;
            }
            let degrees = shape.map(|n| n - 1);
            let ends = [Ratio::new(0, 1)?, Ratio::new(1, 1)?];
            let knots = degrees.map(|d| ends.into_iter().flat_map(|x| vec![x; d + 1]).collect());
            let volume =
                WideNurbsVolume::from_exact(format!("{op}/cell{i}"), degrees, knots, shape, &net)
                    .map_err(|_| "rolling section exceeds native storage")?;
            self.prove(&volume, &chart.quad, witnesses)?;
            parents.push(volume);
            cells.push(from_fn(|j| {
                let [a, b] = chart.quad[((j >> 1) & 1) + 2 * (j & 1)].clone();
                [Q::from_integer((j >> 2).into()), a, b]
            }));
        }
        Ok((cells, parents))
    }
}
