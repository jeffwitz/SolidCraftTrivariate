//! Retain the source station parameter on every chart. Compose the
//! quadratic stock with each local polynomial exactly in Bernstein form.
use super::super::section::{
    charts::{layout, Chart, Strip},
    setbacks,
};
use super::*;
use crate::{
    exact::{
        spline_tensor::{control_count, join_uniform_c1},
        tensor_jacobian::TensorBernstein as Field,
    },
    json::{object, Json},
    nurbs_body::DesignBoundaryRegion,
};
use num_traits::{One, Signed};
type H = [Q; 4];

pub struct RoundedStock {
    pub body: WideNurbsBody,
    pub max_deviation_mm: Q,
}

struct Plan<'a> {
    source: &'a Stock,
    strip: &'a Path,
    reversed: bool,
    cut: [Q; 2],
}

fn fraction(a: usize, n: usize) -> Q {
    Q::new(a.into(), n.into())
}

impl Path {
    fn pole(&self, u: usize, i: usize, z: usize, j: usize) -> Result<[Q; 2]> {
        let p = self.nets[u * self.spans[1] + z][i * 4 + j];
        let q = |x| Q::from_float(x).ok_or("nonfinite trim control");
        Ok([q(p[8])?, q(p[9])?])
    }
    fn rail(&self, u: usize, i: usize, k: usize) -> Result<Q> {
        Ok(self.pole(u, i, k * (self.spans[1] - 1), 3 * k)?[k].clone())
    }
    // A simple arc with exact tangency. At each station its a coordinate
    // decreases and b increases. Only the end jets can lie on the axes.
    fn perimeter(&self) -> Result<()> {
        for (n, p) in self.patches().enumerate() {
            let z = n % self.spans[1];
            for row in p.chunks_exact(4) {
                for (j, [a, b]) in row.iter().copied().enumerate() {
                    let zero_a = z + 1 == self.spans[1] && j >= 2;
                    let zero_b = z == 0 && j < 2;
                    if !(0. ..1.).contains(&a)
                        || !(0. ..1.).contains(&b)
                        || (a == 0.) != zero_a
                        || (b == 0.) != zero_b
                    {
                        return Err("unproved rolling perimeter");
                    }
                    if j > 0 && (a > row[j - 1][0] || b < row[j - 1][1]) {
                        return Err("nonmonotone rolling boundary");
                    }
                }
            }
        }
        Ok(())
    }
}

impl Stock {
    fn compose(&self, d: P<usize>, p: &[Field; 3]) -> Result<Vec<H>> {
        let shape = d.map(|n| 2 * n + 1);
        let mut net = vec![
            from_fn(|i| if i == 3 {
                Q::one()
            } else {
                self.origin[i].clone()
            });
            control_count(shape).map_err(|_| "composition exceeds native budget")?
        ];
        let one = Field::new(d, vec![Q::one(); p[0].values.len()])?;
        let mut add = |c: &P<Q>, l: &Field, r: &Field, half: bool| -> Result<()> {
            if c.iter().all(Zero::is_zero) {
                return Ok(());
            }
            let scale = Q::from_integer(if half { 2.into() } else { 1.into() });
            for (h, x) in net.iter_mut().zip(l.product(r)?.values) {
                for k in 0..3 {
                    if !c[k].is_zero() {
                        h[k] += &x * &c[k] / &scale;
                    }
                }
            }
            Ok(())
        };
        for i in 0..3 {
            add(&self.line[i], &p[i], &one, false)?;
            for j in i..3 {
                add(&self.hess[i][j], &p[i], &p[j], i == j)?;
            }
        }
        Ok(net)
    }
}

fn orientation(p: &[Field; 3], negative: bool) -> Result<()> {
    // u depends only on the first coordinate, with positive derivative.
    let mut det = p[1].derivative(1)?.product(&p[2].derivative(2)?)?;
    det.add_signed(&p[2].derivative(1)?.product(&p[1].derivative(2)?)?, -1)?;
    if det
        .values
        .iter()
        .any(|q| q.is_zero() || q.is_negative() != negative)
    {
        return Err("unproved transverse orientation");
    }
    Ok(())
}

impl Plan<'_> {
    fn span(
        &self,
        chart: &Chart,
        d: P<usize>,
        pieces: P<usize>,
        u: usize,
        z: usize,
        flip: bool,
    ) -> Result<Vec<H>> {
        let mut net = vec![];
        let [nu, nz, _] = pieces;
        let [n, m, _] = d;
        let z = if flip { nz - 1 - z } else { z };
        for [i, j, layer] in coordinates(d.map(|x| x + 1)) {
            let j = if flip { m - j } else { j };
            let t = fraction(z * m + j, nz * m);
            let section = fraction(u * n + i, nu * n);
            let [a, b] = match (&chart.kind, layer) {
                (Strip::Round(k), 0) => {
                    let (last, col) = if *k == 0 {
                        (z, j)
                    } else {
                        (self.strip.spans[1] - 1 - z, 3 - j)
                    };
                    self.strip.pole(u, i, last, col)?
                }
                (Strip::Wall(k), 0) => {
                    let mut point = [Q::zero(), Q::zero()];
                    point[*k] = self.strip.rail(u, i, *k)? * (Q::one() - &t) + t;
                    point
                }
                _ => from_fn(|k| {
                    let [p, q] = [0, 1].map(|l| &chart.quad[2 * layer + l][k]);
                    p + (q - p) * &t
                }),
            };
            net.push([section, a, b])
        }
        let axis = |k: usize| Field::new(d, net.iter().map(|p| p[k].clone()).collect());
        let fields = [axis(0)?, axis(1)?, axis(2)?];
        orientation(&fields, self.reversed)?;
        self.source.compose(d, &fields)
    }

    fn volume(&self, id: String, chart: &mut Chart) -> Result<WideNurbsVolume> {
        let [nu, nz] = self.strip.spans;
        let (d, spans) = match chart.kind {
            Strip::Core => ([1, 1, 1], [1, 1, 1]),
            Strip::Wall(_) => ([3, 1, 1], [nu, 1, 1]),
            Strip::Round(_) => ([3, 3, 1], [nu, nz / 2, 1]),
        };
        let flip = matches!(chart.kind, Strip::Round(0) | Strip::Wall(1)) ^ self.reversed;
        let degrees = d.map(|k| 2 * k);
        let local = degrees.map(|k| k + 1);
        let mut shape = from_fn(|i| local[i] * spans[i]);
        let size = control_count(shape).map_err(|_| "whole fillet exceeds native budget")?;
        let mut net = vec![from_fn(|_| Q::zero()); size];
        for [u, z, _] in coordinates(spans) {
            let h = self.span(chart, d, spans, u, z, flip)?;
            for ([i, j, k], x) in coordinates(local).zip(h) {
                net[index(shape, [u * local[0] + i, z * local[1] + j, k])] = x;
            }
        }
        if flip {
            chart.quad.swap(0, 1);
            chart.quad.swap(2, 3);
        }
        let mut knots: [Vec<Ratio>; 3] = from_fn(|_| vec![]);
        for i in 0..3 {
            if spans[i] > 1 {
                (shape, net) = join_uniform_c1(shape, &net, i, degrees[i])
                    .map_err(|_| "whole fillet failed exact C1 join")?;
            }
            for j in 0..=spans[i] {
                let m = if j == 0 || j == spans[i] {
                    degrees[i] + 1
                } else {
                    degrees[i] - 1
                };
                knots[i].extend(vec![Ratio::new(j as i128, spans[i] as i128)?; m]);
            }
        }
        WideNurbsVolume::from_exact(id, degrees, knots, shape, &net)
            .map_err(|_| "whole fillet exceeds native storage")
    }
}

// Preserve each inherited feature and lineage. Never assign a single
// identity to originally split boundary regions.
fn owner<'a>(body: &'a WideNurbsBody, axis: usize, high: bool) -> Result<&'a DesignBoundaryRegion> {
    let mut faces = body
        .boundary_regions
        .iter()
        .filter(|f| f.region.axis == axis && f.region.upper == high);
    let face = faces.next().ok_or("missing source face")?;
    if faces.next().is_some() {
        return Err("ambiguous whole fillet face ownership");
    }
    Ok(face)
}

impl Plan<'_> {
    fn label(
        &self,
        side: trihedral::Side,
        owners: [[&DesignBoundaryRegion; 2]; 3],
        op: &str,
    ) -> Result<DesignBoundaryRegion> {
        let region = side.region;
        for (i, pair) in owners.iter().enumerate() {
            for (j, f) in pair.iter().enumerate() {
                if side
                    .points
                    .iter()
                    .all(|p| p[i] == Q::from_integer(j.into()))
                {
                    return Ok(DesignBoundaryRegion {
                        region,
                        feature: f.feature.clone(),
                        lineage: f.lineage.clone(),
                        metadata: trihedral::metadata(f),
                    });
                }
            }
        }
        let sources = owners[1..].iter().map(|x| x[0].lineage.clone()).collect();
        if !(0..2).any(|i| {
            side.points.iter().all(|p| {
                &p[1 + i] / &self.cut[i] + Q::from_integer(3.into()) * &p[2 - i] / &self.cut[1 - i]
                    == Q::one()
            })
        }) {
            return Err("unmatched whole fillet wall");
        }
        Ok(DesignBoundaryRegion {
            region,
            feature: format!("{op}/rolling_surface"),
            lineage: object([
                ("operation_id", Json::String(op.into())),
                ("role", Json::String("rolling_surface".into())),
                ("sources", Json::Array(sources)),
            ]),
            metadata: object([]),
        })
    }
}

/// Round one complete edge. Both original end surfaces clip the round.
/// The immutable operand must have exactly one whole owner per side.
pub fn construct(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    radius: Ratio,
    spans: [usize; 2],
    op: &str,
) -> Result<RoundedStock> {
    trihedral::identity(body, op)?;
    if !spans.contains(&0)
        && spans[1] % 2 == 0
        && spans[0].saturating_mul(spans[1]) <= crate::exact::spline::MAX_EXTRACTED_CELLS
    {
        if body.parents.len() > 1 {
            return super::neighbors::construct(body, parent, k, upper, radius, op);
        }
        if let Some(env) = super::super::straight::exact(
            body,
            parent,
            k,
            upper,
            [Ratio::zero(), Ratio::one()],
            radius,
        )? {
            let mut out =
                super::super::section::straight_body(body, parent, k, upper, op, env)?.body;
            for f in &mut out.boundary_regions {
                if f.region.axis != 0 {
                    continue;
                }
                let src = owner(body, k, f.region.upper)?;
                f.feature = src.feature.clone();
                f.lineage = src.lineage.clone();
                f.metadata = trihedral::metadata(src);
            }
            out.validate_structure()?;
            return Ok(RoundedStock {
                body: out,
                max_deviation_mm: Q::zero(),
            });
        }
    }
    let (strip, stock) = prepare(body, parent, k, upper, radius, spans)?;
    strip.perimeter()?;
    let pair = |i: usize, flip| -> Result<_> {
        let axis = (k + i) % 3;
        Ok([owner(body, axis, flip)?, owner(body, axis, !flip)?])
    };
    let owners = [pair(0, false)?, pair(1, upper[0])?, pair(2, upper[1])?];
    let u = spans[0] / 2;
    let cut = setbacks([strip.rail(u, 0, 0)?, strip.rail(u, 0, 1)?])?;
    let plan = Plan {
        source: &stock,
        strip: &strip,
        reversed: upper[0] != upper[1],
        cut,
    };
    let mut cells = vec![];
    let mut parents = vec![];
    for (i, mut chart) in layout(&plan.cut).into_iter().enumerate() {
        parents.push(plan.volume(format!("{op}/cell{i}"), &mut chart)?);
        cells.push(from_fn(|j| {
            let [a, b] = chart.quad[((j >> 1) & 1) + 2 * (j & 1)].clone();
            [Q::from_integer((j >> 2).into()), a, b]
        }));
    }
    let body = trihedral::sew_cells(&cells, parents, |s| plan.label(s, owners, op))?;
    Ok(RoundedStock {
        body,
        max_deviation_mm: strip.max_deviation_mm,
    })
}
