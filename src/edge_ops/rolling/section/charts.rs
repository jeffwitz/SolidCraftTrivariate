//! Eight hexahedral charts over a convex reference polygon. Two collars
//! follow the actual envelope. Two continue the exact supporting walls.
//! Four tensor bricks complete the core with matching full faces.
use super::*;
use crate::exact::spline::MAX_DEGREE;
use crate::exact::spline_tensor::interpolate_line;

enum Strip {
    Core,
    Wall(usize),
    Round(usize),
}
struct Chart {
    quad: Quad,
    kind: Strip,
}

fn layout(c: &[Q; 2]) -> Vec<Chart> {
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
        bezier::tensor_value([1; 3], &net, &uvw)
    }
    // A longitudinal section uses independent first and second support
    // stations. Interpolate between them only across the common core.
    fn base(&self, chart: &Chart, x: &Q, z: &Q, layer: usize) -> H {
        let uv = self
            .env
            .trims
            .each_ref()
            .map(|line| bezier::evaluate(line, x));
        let p =
            from_fn(|i| interpolate(&chart.quad[2 * layer][i], &chart.quad[2 * layer + 1][i], z));
        if let (Strip::Wall(i), 0) = (&chart.kind, layer) {
            let mut wall = p;
            wall[*i] = interpolate(&self.inward(*i, &uv[*i][1]), &Q::one(), z);
            return self.evaluate(&uv[*i][0], &wall);
        }
        let start = &self.cut[0] + &self.cut[0];
        let u = interpolate(
            &uv[1][0],
            &uv[0][0],
            &((&p[0] - &start) / (Q::one() - &start)),
        );
        self.evaluate(&u, &p)
    }
    fn strip(&self, chart: &Chart, layer: usize, n: usize, m: usize) -> Result<Vec<H>> {
        if let (Strip::Round(i), 0) = (&chart.kind, layer) {
            let mut out = vec![];
            let gauge = &self.env.controls[0][3];
            for line in self.env.controls.chunks_exact(4) {
                let (left, mut right) = bezier::split(line, &Q::new(1.into(), 2.into()));
                right.reverse();
                let half = if *i == 0 { left } else { right };
                out.extend(half.into_iter().map(|h| h.map(|v| v / gauge)));
            }
            if out.len() != 4 * (n + 1) {
                let mut elevated = vec![];
                for j in 0..4 {
                    let line: Vec<_> = out.iter().skip(j).step_by(4).cloned().collect();
                    elevated.push(bezier::elevate(&line, n)?);
                }
                out = (0..4 * (n + 1))
                    .map(|k| elevated[k % 4][k / 4].clone())
                    .collect();
            }
            return Ok(out);
        }
        // At fixed station the trilinear source is at most quadratic
        // along any core side. On the wall it is affine.
        let order = self.env.trims[0].len() - 1;
        let dx = if matches!(chart.kind, Strip::Wall(_)) && layer == 0 {
            2 * order
        } else {
            order
        };
        let at = |i: usize, d: usize| Q::new(i.into(), d.into());
        let mut rows = vec![];
        for i in 0..=dx {
            let samples: Vec<_> = (0..=2)
                .map(|j| self.base(chart, &at(i, dx), &at(j, 2), layer))
                .collect();
            rows.push(bezier::elevate(&interpolate_line(&samples)?, m)?);
        }
        let mut cols = vec![];
        for j in 0..=m {
            let samples: Vec<_> = rows.iter().map(|r| r[j].clone()).collect();
            cols.push(bezier::elevate(&interpolate_line(&samples)?, n)?);
        }
        Ok((0..(m + 1) * (n + 1))
            .map(|i| cols[i % (m + 1)][i / (m + 1)].clone())
            .collect())
    }

    pub(super) fn build(
        &self,
        op: &str,
        uniform: bool,
    ) -> Result<(Vec<Block>, Vec<WideNurbsVolume>)> {
        let mut cells = vec![];
        let mut parents = vec![];
        let order = self.env.trims[0].len() - 1;
        for (i, mut chart) in layout(&self.cut).into_iter().enumerate() {
            let (n, m) = match chart.kind {
                // The product of a quadratic weight and a bilinear support
                // composed with two quadratic trims has degree at most six.
                Strip::Round(_) => (
                    self.env.degrees[0].max(if uniform { 3 * order } else { order }),
                    3,
                ),
                Strip::Wall(_) => (2 * order, 2),
                Strip::Core => (order, 2),
            };
            if n > MAX_DEGREE {
                return Err("rounded section exceeds the native degree budget");
            }
            let layers = [self.strip(&chart, 0, n, m)?, self.strip(&chart, 1, n, m)?];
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
            let degrees = [n, m, 1];
            let ends = [Ratio::new(0, 1)?, Ratio::new(1, 1)?];
            let knots = degrees.map(|d| ends.into_iter().flat_map(|x| vec![x; d + 1]).collect());
            let volume = WideNurbsVolume::from_exact(
                format!("{op}/cell{i}"),
                degrees,
                knots,
                [n + 1, m + 1, 2],
                &net,
            )
            .map_err(|_| "rolling section exceeds native storage")?;
            self.prove(&volume, &chart.quad)?;
            parents.push(volume);
            cells.push(from_fn(|j| {
                let [a, b] = chart.quad[((j >> 1) & 1) + 2 * (j & 1)].clone();
                [Q::from_integer((j >> 2).into()), a, b]
            }));
        }
        Ok((cells, parents))
    }
}
