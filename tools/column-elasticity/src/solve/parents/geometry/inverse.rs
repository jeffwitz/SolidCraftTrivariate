//! Physical probes use the original clamped spans. A hull can exclude a
//! point but can never establish ownership of a point in material.
use super::*;

struct Root {
    parent: usize,
    u: Vector,
    squared: f64,
}

impl Cell {
    fn contains(&self, x: Vector, reach: f64) -> bool {
        (0..3).all(|i| x[i] >= self.bounds[i][0] - reach && x[i] <= self.bounds[i][1] + reach)
    }

    /// Keep the best admissible iterate. A bad initial point, a clamped
    /// step or a zero Jacobian can break this attempt, not the other starts.
    fn invert(&self, knots: &[Vec<f64>; 3], x: Vector, seed: Vector, limit: f64) -> Option<Root> {
        let mut u = std::array::from_fn(|i| {
            let [a, b] = self.limits[i];
            (1. - seed[i]) * a + seed[i] * b
        });
        let mut prev = f64::INFINITY;
        let mut best = None;
        for _ in 0..24 {
            let b = std::array::from_fn(|i| {
                basis(&knots[i], self.span.degrees[i], self.span.start[i], u[i])
            });
            let Ok(s) = self.span.map(b) else { break };
            if s.det <= 0. {
                break;
            }
            let r = std::array::from_fn(|i| x[i] - s.x[i]);
            let squared = dot(r, r);
            if !(squared < prev) {
                break;
            }
            prev = squared;
            if squared <= limit {
                best = Some(Root {
                    parent: self.parent,
                    u,
                    squared,
                });
                if squared == 0. {
                    break;
                }
            }
            let next = std::array::from_fn(|i| {
                (u[i] + dot(r, s.cof[i]) / s.det).clamp(self.limits[i][0], self.limits[i][1])
            });
            if u == next {
                break;
            }
            u = next;
        }
        best
    }
}

impl Geometry {
    /// An isolated zero has a native address even when no inverse gradient
    /// exists there. One coordinate conversion in each direction can round
    /// a host point. Only allow the corresponding arithmetic uncertainty,
    /// also bounded by the caller's reach. Never use a tessellation-sized
    /// exclusion band around the vertex.
    pub fn singular_address(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        if !(reach.is_finite() && reach >= 0. && x.iter().all(|v| v.is_finite())) {
            return None;
        }
        self.isolated.iter().find_map(|&(id, u, at)| {
            let r: Vector = std::array::from_fn(|i| x[i] - at[i]);
            let same = (0..3).all(|i| r[i].abs() <= f64::EPSILON * (x[i].abs() + at[i].abs()));
            (same && dot(r, r) <= reach * reach).then_some((id, u))
        })
    }

    /// Find a preimage on a closed span. Only a physical residual inside
    /// the caller's envelope can pass. Visit every overlapping hull.
    /// The common case uses the centre of each span. If that did not find
    /// any preimage, retry from the centres of its eight octants. This is
    /// an inverse query only. Neither the CAD nor the analysis grid splits.
    pub fn locate(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        if !(reach.is_finite() && reach >= 0. && x.iter().all(|v| v.is_finite())) {
            return None;
        }
        if let Some(address) = self.singular_address(x, reach) {
            return Some(address);
        }
        self.seek(x, reach, &[[0.5; 3]]).or_else(|| {
            let seeds: [Vector; 8] = std::array::from_fn(|mask| {
                std::array::from_fn(|i| if mask & (1 << i) == 0 { 0.25 } else { 0.75 })
            });
            self.seek(x, reach, &seeds)
        })
    }

    fn seek(&self, x: Vector, reach: f64, seeds: &[Vector]) -> Option<(usize, Vector)> {
        let mut best = None;
        let mut limit = reach * reach;
        for c in self.cells.iter().filter(|c| c.contains(x, reach)) {
            for &seed in seeds {
                let Some(root) = c.invert(&self.knots[c.parent], x, seed, limit) else {
                    continue;
                };
                if best.is_none() || root.squared < limit {
                    best = Some((root.parent, root.u));
                    limit = root.squared;
                    if limit == 0. {
                        return best;
                    }
                }
            }
        }
        best
    }
}
