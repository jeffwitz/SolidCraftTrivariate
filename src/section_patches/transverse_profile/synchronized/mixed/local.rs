//! A cubic partition along the cutting direction, split by material
//! connectivity on each open support. The transverse factors are local
//! affine coordinates. Keep the product factored on each reference net.
use super::*;
use crate::exact::spline;

type Window = [[Q; 2]; 2];

#[derive(Debug)]
pub struct Span {
    pub range: [Q; 2],
    /// Local Bernstein rows, columns ordered by increasing spline index.
    pub rows: [Graph; 4],
}

#[derive(Debug)]
pub struct LocalBasis {
    pub spans: Vec<Span>,
    pub strip: Vec<usize>,
    /// Four transverse groups per cell, one per active sweep spline.
    pub groups: Vec<[usize; 4]>,
    /// Bounds of (height, depth) on each connected group. Controls
    /// 4g .. 4g+4 are the corners in height-major, depth-fastest order.
    pub bounds: Vec<Window>,
}

impl Span {
    fn end(&self, end: usize, k: usize) -> [Q; 3] {
        let v = |i: usize| &self.rows[i][k];
        let h = &self.range[1] - &self.range[0];
        let d = if end == 0 { v(1) - v(0) } else { v(3) - v(2) };
        let dd = v(end + 2) - v(end + 1) - v(end + 1) + v(end);
        [
            v(3 * end).clone(),
            d * Q::from_integer(3.into()) / &h,
            dd * Q::from_integer(6.into()) / (&h * &h),
        ]
    }

    fn check(&self, prev: Option<&Span>, sites: &[Q]) -> Result<()> {
        for (i, row) in self.rows.iter().enumerate() {
            let t = Q::new(i.into(), 3.into());
            let x = &self.range[0] + t * (&self.range[1] - &self.range[0]);
            if row.iter().any(|q| q.is_negative())
                || row.iter().sum::<Q>() != Q::one()
                || row.iter().zip(sites).map(|(a, b)| a * b).sum::<Q>() != x
            {
                return Err("mixed_invalid_extraction");
            }
        }
        if let Some(p) = prev {
            let zero = std::array::from_fn(|_| Q::zero());
            if p.end(1, 0) != zero
                || self.end(0, 3) != zero
                || (0..3).any(|k| p.end(1, k + 1) != self.end(0, k))
            {
                return Err("mixed_non_c2_station");
            }
        }
        Ok(())
    }
}

fn cubic(stations: &[Q]) -> Result<(Vec<Span>, Vec<Q>)> {
    if stations.len() < 2 || stations.windows(2).any(|s| s[1] <= s[0]) {
        return Err("mixed_projection_knots");
    }
    let n = stations.len();
    let mut knots = vec![stations[0].clone(); 3];
    knots.extend_from_slice(stations);
    knots.extend(vec![stations[n - 1].clone(); 3]);
    let third = Q::new(1.into(), 3.into());
    let sites: Vec<_> = knots[1..knots.len() - 1]
        .windows(3)
        .map(|w| w.iter().sum::<Q>() * &third)
        .collect();
    let mut spans = Vec::new();
    for (i, w) in stations.windows(2).enumerate() {
        // Four consecutive cubic basis functions need just eight knots.
        // Clamp the ends of that window for the shared exact evaluator.
        // Padding does not change any of the four defining knot sequences.
        let window = &knots[i..i + 8];
        let offset = 4 - window.iter().take_while(|v| *v == &window[0]).count();
        let pad = 4 - window.iter().rev().take_while(|v| *v == &window[7]).count();
        let mut local = vec![window[0].clone(); offset];
        local.extend_from_slice(window);
        local.extend(vec![window[7].clone(); pad]);
        let at = |x: &Q| spline::basis(3, &local, x).map_err(|_| "mixed_projection_knots");
        let (left, right) = (at(&w[0])?, at(&w[1])?);
        let d = (&w[1] - &w[0]) * &third;
        // Exact endpoint Hermite data determine the cubic on the span.
        let span = Span {
            range: [w[0].clone(), w[1].clone()],
            rows: [
                std::array::from_fn(|k| left.0[offset + k].clone()),
                std::array::from_fn(|k| &left.0[offset + k] + &d * &left.1[offset + k]),
                std::array::from_fn(|k| &right.0[offset + k] - &d * &right.1[offset + k]),
                std::array::from_fn(|k| right.0[offset + k].clone()),
            ],
        };
        span.check(spans.last(), &sites[i..i + 4])?;
        spans.push(span);
    }
    Ok((spans, sites))
}

// Flood only the material faces where this function is active. Each cell
// participates in four traversals, independently of the sweep length.
fn component(
    cells: &[Cell],
    edges: &[Vec<usize>],
    basis: &mut LocalBasis,
    seed: usize,
    index: usize,
) -> Result<Window> {
    let mut stack = vec![seed];
    let mut rect: Window = std::array::from_fn(|a| {
        [
            cells[seed].net[0][a + 1].clone(),
            cells[seed].net[0][a + 1].clone(),
        ]
    });
    while let Some(c) = stack.pop() {
        let Some(k) = index.checked_sub(basis.strip[c]).filter(|&k| k < 4) else {
            continue;
        };
        if basis.groups[c][k] != usize::MAX {
            continue;
        }
        basis.groups[c][k] = basis.bounds.len();
        stack.extend_from_slice(&edges[c]);
        for p in &cells[c].net {
            for (dim, q) in rect.iter_mut().zip(&p[1..]) {
                if q < &dim[0] {
                    dim[0] = q.clone();
                }
                if q > &dim[1] {
                    dim[1] = q.clone();
                }
            }
        }
    }
    if rect.iter().any(|r| r[0] >= r[1]) {
        return Err("mixed_empty_support");
    }
    Ok(rect)
}

pub(super) fn build(
    cells: &[Cell],
    joins: &[Join],
    stations: &[Q],
    strip: Vec<usize>,
    frame: &PocketFrame,
) -> Result<(LocalBasis, Vec<Point>)> {
    let (spans, sites) = cubic(stations)?;
    let mut basis = LocalBasis {
        spans,
        strip,
        groups: vec![[usize::MAX; 4]; cells.len()],
        bounds: vec![],
    };
    let mut edges = vec![vec![]; cells.len()];
    for j in joins {
        let [a, b] = j.cells;
        edges[a].push(b);
        edges[b].push(a);
    }
    let mut controls = vec![];
    for (c, cell) in cells.iter().enumerate() {
        let i = basis.strip[c];
        let [lo, hi] = &basis.spans[i].range;
        if cell.net.len() != cell.weights.len()
            || cell.weights.iter().any(|w| !w.is_positive())
            || cell.net.iter().any(|p| &p[0] < lo || &p[0] > hi)
        {
            return Err("mixed_unproved_projection_strip");
        }
        for k in 0..4 {
            if basis.groups[c][k] != usize::MAX {
                continue;
            }
            let bounds = component(cells, &edges, &mut basis, c, i + k)?;
            for h in &bounds[0] {
                for d in &bounds[1] {
                    controls.push(world_point(
                        frame,
                        &[sites[i + k].clone(), h.clone(), d.clone()],
                    ));
                }
            }
            basis.bounds.push(bounds);
        }
    }
    Ok((basis, controls))
}

impl Cell {
    /// Tensor coordinates or genuine simplex (u,v), u+v<=1, times depth.
    fn local_point(&self, [u, v, d]: &[Q; 3]) -> Result<Point> {
        if [u, v, d].iter().any(|q| q.is_negative() || *q > &Q::one()) {
            return Err("mixed_parameter_domain");
        }
        let points: Vec<[Q; 4]> = self
            .net
            .iter()
            .zip(&self.weights)
            .map(|(p, w)| [&p[0] * w, &p[1] * w, &p[2] * w, w.clone()])
            .collect();
        let stride = if points.len() == 48 { 3 } else { 2 };
        let lines: Vec<_> = points
            .chunks_exact(stride)
            .map(|l| bezier::evaluate(l, d))
            .collect();
        let result = if self.kind == Kind::Hex {
            let rows: Vec<_> = lines
                .chunks_exact(lines.len() / 4)
                .map(|l| bezier::evaluate(l, v))
                .collect();
            bezier::evaluate(&rows, u)
        } else {
            let s = u + v;
            if s > Q::one() {
                return Err("mixed_simplex_domain");
            }
            if s.is_zero() {
                lines[0].clone()
            } else {
                let t = v / &s;
                let rows: Vec<_> = (0..4)
                    .map(|i| {
                        let a = i * (i + 1) / 2;
                        bezier::evaluate(&lines[a..=a + i], &t)
                    })
                    .collect();
                bezier::evaluate(&rows, &s)
            }
        };
        Ok(std::array::from_fn(|i| &result[i] / &result[3]))
    }
}

impl Atlas {
    /// Exact pullback of the sixteen active coefficients, including zeros
    /// at boundaries. The reference domain remains immutable.
    pub fn shape(&self, cell: usize, uvw: &[Q; 3]) -> Result<Vec<(usize, Q)>> {
        let p = self
            .cells
            .get(cell)
            .ok_or("mixed_cell_index")?
            .local_point(uvw)?;
        let span = &self.basis.spans[self.basis.strip[cell]];
        let t = (&p[0] - &span.range[0]) / (&span.range[1] - &span.range[0]);
        let mut out = Vec::with_capacity(16);
        for (b, g) in bezier::evaluate(&span.rows, &t)
            .into_iter()
            .zip(self.basis.groups[cell])
        {
            let coords: [[_; 2]; 2] = std::array::from_fn(|j| {
                let [a, z] = &self.basis.bounds[g][j];
                let r = (&p[j + 1] - a) / (z - a);
                [Q::one() - &r, r]
            });
            for k in 0..4 {
                out.push((4 * g + k, &b * &coords[0][k / 2] * &coords[1][k % 2]));
            }
        }
        Ok(out)
    }
}
