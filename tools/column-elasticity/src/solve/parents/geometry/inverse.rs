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

    /// A chord sample can be just outside a curved boundary. Clipping a
    /// free Newton step in parameter space need not minimize the physical
    /// residual there. Solve the local linear least-squares problem on the
    /// box instead. An optimum is either free, on a face, or on one of its
    /// segments (including the end points). A candidate is only an iterate;
    /// invert still tests the actual rational map and the original reach.
    fn bounded_step(&self, s: &integrate::Sample, u: Vector, r: Vector, free: Vector) -> Vector {
        let clamp = |a: usize, t: f64| t.clamp(self.limits[a][0], self.limits[a][1]);
        let clipped = std::array::from_fn(|i| clamp(i, free[i]));
        if clipped == free {
            return free;
        }
        let subtract = |v: Vector, i: usize, h: f64| -> Vector {
            std::array::from_fn(|j| v[j] - s.jac[i][j] * (h - u[i]))
        };
        let mut best = u;
        let mut score = dot(r, r);
        let mut consider = |t: Vector| {
            let b = (0..3).fold(r, |v, i| subtract(v, i, t[i]));
            let d = dot(b, b);
            if d < score {
                score = d;
                best = t;
            }
        };
        consider(clipped);
        for i in 0..3 {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            let n = s.cof[i];
            let nn = dot(n, n);
            let d = dot(s.jac[k], s.jac[k]);
            for bound in self.limits[i] {
                let b = subtract(r, i, bound);
                let mut t = u;
                t[i] = bound;
                if nn > 0. {
                    t[j] = u[j] + dot(b, cross(s.jac[k], n)) / nn;
                    t[k] = u[k] + dot(b, cross(n, s.jac[j])) / nn;
                    if t[j] == clamp(j, t[j]) && t[k] == clamp(k, t[k]) {
                        consider(t);
                    }
                }
                // Vary the third coordinate for both ends of the second.
                // Cycling i visits each of the twelve edges once.
                for side in self.limits[j] {
                    let e = subtract(b, j, side);
                    t[j] = side;
                    if d > 0. {
                        t[k] = clamp(k, u[k] + dot(e, s.jac[k]) / d);
                        consider(t);
                    }
                }
            }
        }
        best
    }

    /// Keep the best admissible iterate. A bad initial point, a clamped
    /// step or a zero Jacobian can break this attempt, not the other starts.
    fn invert(
        &self,
        knots: &[Vec<f64>; 3],
        x: Vector,
        seed: Vector,
        limit: f64,
        bounded: bool,
    ) -> Option<Root> {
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
            let free = std::array::from_fn(|i| u[i] + dot(r, s.cof[i]) / s.det);
            let next = if bounded {
                self.bounded_step(&s, u, r, free)
            } else {
                std::array::from_fn(|i| free[i].clamp(self.limits[i][0], self.limits[i][1]))
            };
            if u == next {
                break;
            }
            u = next;
        }
        best
    }
}

impl Geometry {
    /// A certified zero has a native address even when no inverse gradient
    /// exists there. One coordinate conversion in each direction can round
    /// a host point. Only allow the corresponding arithmetic uncertainty,
    /// also bounded by the caller's reach. Never use a tessellation-sized
    /// exclusion band around the singular set.
    pub fn singular_address(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        if !(reach.is_finite() && reach >= 0. && x.iter().all(|v| v.is_finite())) {
            return None;
        }
        if let Some(address) = self.rails.iter().find_map(|l| l.address(x, reach)) {
            return Some(address);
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
    /// any preimage, retry from the centres of its eight octants. If both
    /// passes miss, include the physical tangent correction at span bounds.
    /// This is a query only. Neither the CAD nor the analysis grid splits.
    pub fn locate(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        if !(reach.is_finite() && reach >= 0. && x.iter().all(|v| v.is_finite())) {
            return None;
        }
        if let Some(address) = self.singular_address(x, reach) {
            return Some(address);
        }
        self.seek(x, reach, &[[0.5; 3]], false).or_else(|| {
            let seeds: [Vector; 8] = std::array::from_fn(|mask| {
                std::array::from_fn(|i| if mask & (1 << i) == 0 { 0.25 } else { 0.75 })
            });
            self.seek(x, reach, &seeds, false)
                .or_else(|| self.seek(x, reach, &[[0.5; 3]], true))
                .or_else(|| self.seek(x, reach, &seeds, true))
        })
    }

    fn seek(
        &self,
        x: Vector,
        reach: f64,
        seeds: &[Vector],
        bounded: bool,
    ) -> Option<(usize, Vector)> {
        let mut best = None;
        let mut limit = reach * reach;
        for c in self.cells.iter().filter(|c| c.contains(x, reach)) {
            for &seed in seeds {
                let Some(root) = c.invert(&self.knots[c.parent], x, seed, limit, bounded) else {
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
