//! Treatment supports reserved at convex outline corners before the rest of
//! a section is partitioned (P3, owner decision of 2026-12-05).
//!
//! A support is the triangle `[O, A, B]` with `A`, `B` on the two outline
//! edges incident to the convex corner `O`, plus the interior segment `O-M`
//! to the midpoint `M` of `AB`. In the triangulated planner path both halves
//! `(O, A, M)` and `(O, M, B)` become three quads each, so exactly two cells
//! meet at `O`, with boundary rails `|OA|/2` and `|OB|/2`. The size is the
//! largest admissible candidate from `FRACTIONS`, up to half of each incident
//! edge, with endpoints and chord midpoint on the doubled planner grid.
//! A support is admissible only if it lies in the material, touches no other
//! contour, overlaps no other support and is crossed by no automatic
//! construction line except along `O-M`. All points are integers on that
//! grid; geometric admissibility predicates are exact.

use crate::sketch_arrangement::{Role, Segment};
use crate::sketch_layers::SketchLayers;

/// Multiplying the integer lattice by the common dyadic denominator
/// keeps *all* candidate midpoints representable on the doubled grid.
pub(crate) const SUPPORT_GRID: i64 = 32;

/// Candidate support sizes, as fractions of each incident edge, largest
/// first; at most half an edge, the disjointness check keeps the supports at
/// both ends of an edge apart.
const FRACTIONS: &[(i64, i64)] = &[
    (1, 2),
    (7, 16),
    (3, 8),
    (5, 16),
    (1, 4),
    (3, 16),
    (1, 8),
    (3, 32),
    (1, 16),
    (1, 32),
];

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Support {
    /// Corner, edge points and chord midpoint, doubled grid.
    pub o: [i64; 2],
    pub a: [i64; 2],
    pub b: [i64; 2],
    pub m: [i64; 2],
}

impl Support {
    /// Squared lengths of `OA` and `OB` on the doubled planner grid.
    /// The prepared fold rails have half of these side lengths.
    pub fn side_lengths_squared_on_doubled_grid(&self) -> [i64; 2] {
        [sq(sub(self.a, self.o)), sq(sub(self.b, self.o))]
    }
}

fn sub(a: [i64; 2], b: [i64; 2]) -> [i64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}
fn sq(v: [i64; 2]) -> i64 {
    v[0] * v[0] + v[1] * v[1]
}
fn orient(a: [i64; 2], b: [i64; 2], c: [i64; 2]) -> i64 {
    let (u, v) = (sub(b, a), sub(c, a));
    u[0] * v[1] - u[1] * v[0]
}
fn on_segment(a: [i64; 2], b: [i64; 2], p: [i64; 2]) -> bool {
    orient(a, b, p) == 0
        && a[0].min(b[0]) <= p[0]
        && p[0] <= a[0].max(b[0])
        && a[1].min(b[1]) <= p[1]
        && p[1] <= a[1].max(b[1])
}
/// Closed segments share a point.
fn touch(a: [i64; 2], b: [i64; 2], c: [i64; 2], d: [i64; 2]) -> bool {
    let (d1, d2) = (orient(a, b, c), orient(a, b, d));
    let (d3, d4) = (orient(c, d, a), orient(c, d, b));
    (d1.signum() * d2.signum() < 0 && d3.signum() * d4.signum() < 0)
        || on_segment(a, b, c)
        || on_segment(a, b, d)
        || on_segment(c, d, a)
        || on_segment(c, d, b)
}
/// Strictly inside a counterclockwise triangle.
fn strictly_inside(t: [[i64; 2]; 3], p: [i64; 2]) -> bool {
    (0..3).all(|i| orient(t[i], t[(i + 1) % 3], p) > 0)
}
/// Inside or on a counterclockwise triangle.
fn closed_inside(t: [[i64; 2]; 3], p: [i64; 2]) -> bool {
    (0..3).all(|i| orient(t[i], t[(i + 1) % 3], p) >= 0)
}

/// Even-odd test against a contour on the doubled grid (point not on it).
fn inside_loop(vertices: &[[i64; 2]], p: [i64; 2]) -> bool {
    let n = vertices.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (vertices[i], vertices[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            // x of the crossing compared with p[0], exactly.
            let lhs = (p[0] - a[0]) * (b[1] - a[1]);
            let rhs = (p[1] - a[1]) * (b[0] - a[0]);
            if (b[1] > a[1] && lhs < rhs) || (b[1] < a[1] && lhs > rhs) {
                inside = !inside;
            }
        }
    }
    inside
}

fn doubled(points: &[[i32; 2]]) -> Vec<[i64; 2]> {
    points
        .iter()
        .map(|p| [2 * i64::from(p[0]), 2 * i64::from(p[1])])
        .collect()
}

/// Automatic horizontal bridges of the supported planner path (doubled
/// grid). A bridge only has to cross a contour to connect it to the frame;
/// a contour gets its mid-level bridge only if no bridge already chosen
/// crosses its vertical extent. This removes nearly coincident bridges,
/// which cut sliver cells (for example a polygonal circle whose mid-level
/// differs slightly from that of the outline).
pub(crate) fn bridge_levels(job: &SketchLayers) -> Vec<i64> {
    let mut chosen: Vec<i64> = Vec::new();
    for contour in std::iter::once(&job.outer).chain(job.cuts.iter().map(|(l, _)| l)) {
        let ys = contour.vertices.iter().map(|p| 2 * i64::from(p[1]));
        let (lo, hi) = (ys.clone().min().unwrap(), ys.max().unwrap());
        if !chosen.iter().any(|&y| lo < y && y < hi) {
            chosen.push((lo + hi) / 2);
        }
    }
    chosen
}

struct Context {
    outer: Vec<[i64; 2]>,
    holes: Vec<Vec<[i64; 2]>>,
    levels: Vec<i64>,
    guides: Vec<([i64; 2], [i64; 2])>,
}

impl Context {
    fn admissible(
        &self,
        o_index: usize,
        t: [[i64; 2]; 3],
        m: [i64; 2],
        accepted: &[Support],
    ) -> bool {
        let n = self.outer.len();
        let prev = (o_index + n - 1) % n;
        let o = t[0];
        // Material: the chord midpoint and the centroid lie inside the outline
        // and outside every cut contour.
        let centroid3 = [t[0][0] + t[1][0] + t[2][0], t[0][1] + t[1][1] + t[2][1]];
        let probes = [[2 * m[0], 2 * m[1]], centroid3];
        let scale = |loop_: &[[i64; 2]], k: i64| {
            loop_
                .iter()
                .map(|p| [k * p[0], k * p[1]])
                .collect::<Vec<_>>()
        };
        let (outer2, outer3) = (scale(&self.outer, 2), scale(&self.outer, 3));
        if !inside_loop(&outer2, probes[0]) || !inside_loop(&outer3, probes[1]) {
            return false;
        }
        for hole in &self.holes {
            if inside_loop(&scale(hole, 2), probes[0]) || inside_loop(&scale(hole, 3), probes[1]) {
                return false;
            }
        }
        // No contour segment touches the triangle except the two incident
        // outline edges, which contain O-A and O-B.
        let sides = [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
        for (index, contour) in std::iter::once(&self.outer).chain(&self.holes).enumerate() {
            let k = contour.len();
            for i in 0..k {
                let (c, d) = (contour[i], contour[(i + 1) % k]);
                let incident = index == 0 && (i == o_index || i == prev);
                if incident {
                    // Only the chord may not touch an incident edge beyond A/B.
                    let chord = (t[1], t[2]);
                    if touch(chord.0, chord.1, c, d)
                        && !on_segment(c, d, chord.0)
                        && !on_segment(c, d, chord.1)
                    {
                        return false;
                    }
                    continue;
                }
                if sides.iter().any(|&(a, b)| touch(a, b, c, d)) || closed_inside(t, c) {
                    return false;
                }
            }
        }
        // Automatic horizontal bridges: allowed only along O-M.
        let (ymin, ymax) = (
            t.iter().map(|p| p[1]).min().unwrap(),
            t.iter().map(|p| p[1]).max().unwrap(),
        );
        for &y in &self.levels {
            let along = o[1] == y && m[1] == y;
            if ymin < y && y < ymax && !along {
                return false;
            }
            if (y == ymin || y == ymax) && !along && t.iter().filter(|p| p[1] == y).count() >= 2 {
                return false;
            }
        }
        // Explicit guides are constraints: they must not cross the support.
        for &(c, d) in &self.guides {
            if sides.iter().any(|&(a, b)| touch(a, b, c, d))
                || strictly_inside(t, c)
                || strictly_inside(t, d)
            {
                return false;
            }
        }
        // Other supports: disjoint closed triangles.
        for other in accepted {
            let u = [other.o, other.a, other.b];
            let other_sides = [(u[0], u[1]), (u[1], u[2]), (u[2], u[0])];
            if sides
                .iter()
                .any(|&(a, b)| other_sides.iter().any(|&(c, d)| touch(a, b, c, d)))
                || t.iter().any(|&p| closed_inside(u, p))
                || u.iter().any(|&p| closed_inside(t, p))
            {
                return false;
            }
        }
        true
    }
}

/// Supports at the convex corners of the outline, largest admissible first.
/// Empty for purely orthogonal sections, which the planner handles with its
/// rectangular grid.
pub(crate) fn supports(job: &SketchLayers) -> Vec<Support> {
    let orthogonal = std::iter::once(&job.outer)
        .chain(job.cuts.iter().map(|(l, _)| l))
        .all(|l| {
            let n = l.vertices.len();
            (0..n).all(|i| {
                let (a, b) = (l.vertices[i], l.vertices[(i + 1) % n]);
                a[0] == b[0] || a[1] == b[1]
            })
        });
    if orthogonal {
        return Vec::new();
    }
    nonorthogonal_supports(job)
}

/// The chords of a curved opening can form a rectangle. That does not
/// entitle the actual drawing to the orthogonal-grid exemption.
pub(crate) fn nonorthogonal_supports(job: &SketchLayers) -> Vec<Support> {
    let outer = doubled(&job.outer.vertices);
    if job.force_triangulation || outer.len() < 3 {
        return Vec::new();
    }
    let n = outer.len();
    let area: i64 = (0..n)
        .map(|i| outer[i][0] * outer[(i + 1) % n][1] - outer[(i + 1) % n][0] * outer[i][1])
        .sum();
    let ccw = area.signum();
    let context = Context {
        holes: job.cuts.iter().map(|(l, _)| doubled(&l.vertices)).collect(),
        levels: bridge_levels(job),
        guides: job
            .guides
            .iter()
            .map(|g| {
                let [a, b] = [g.a, g.b].map(|p| [2 * i64::from(p[0]), 2 * i64::from(p[1])]);
                (a, b)
            })
            .collect(),
        outer,
    };
    let outer = &context.outer;
    // Most acute corners first: they need the support most, and an earlier
    // support on a shared edge must not starve them. Ties keep the order.
    let mut corners: Vec<usize> = (0..n)
        .filter(|&i| orient(outer[(i + n - 1) % n], outer[i], outer[(i + 1) % n]) * ccw > 0)
        .collect();
    let cosine = |i: usize| {
        let (p, o, q) = (outer[(i + n - 1) % n], outer[i], outer[(i + 1) % n]);
        let (u, v) = (sub(q, o), sub(p, o));
        (u[0] * v[0] + u[1] * v[1]) as f64 / ((sq(u) as f64) * (sq(v) as f64)).sqrt()
    };
    corners.sort_by(|&x, &y| cosine(y).partial_cmp(&cosine(x)).unwrap().then(x.cmp(&y)));
    let mut accepted = Vec::new();
    for i in corners {
        let (p, o, q) = (outer[(i + n - 1) % n], outer[i], outer[(i + 1) % n]);
        let (e1, e2) = (sub(q, o), sub(p, o));
        let mut found = None;
        // Try representable dyadic candidates from largest to smallest.
        // Uniform scaling preserves the choice when it preserves candidate
        // availability; a coarser grid may rule out a larger fraction.
        for &(num, den) in FRACTIONS {
            let along = |e: [i64; 2]| -> Option<[i64; 2]> {
                let (x, y) = (e[0] * num, e[1] * num);
                (x % den == 0 && y % den == 0).then_some([x / den, y / den])
            };
            let (Some(d1), Some(d2)) = (along(e1), along(e2)) else {
                continue;
            };
            let sum = [d1[0] + d2[0], d1[1] + d2[1]];
            if sum[0] % 2 != 0 || sum[1] % 2 != 0 {
                continue;
            }
            let a_point = [o[0] + d1[0], o[1] + d1[1]];
            let b_point = [o[0] + d2[0], o[1] + d2[1]];
            let m = [o[0] + sum[0] / 2, o[1] + sum[1] / 2];
            let t = if ccw > 0 {
                [o, a_point, b_point]
            } else {
                [o, b_point, a_point]
            };
            if context.admissible(i, t, m, &accepted) {
                found = Some(Support {
                    o,
                    a: a_point,
                    b: b_point,
                    m,
                });
                break;
            }
        }
        if let Some(support) = found {
            accepted.push(support);
        }
    }
    accepted
}

/// Construction segments of the supports, on the doubled grid.
pub(crate) fn segments(supports: &[Support]) -> Vec<Segment> {
    let narrow = |p: [i64; 2]| [p[0] as i32, p[1] as i32];
    supports
        .iter()
        .enumerate()
        .flat_map(|(i, s)| {
            [
                Segment {
                    id: format!("support/{i}/chord"),
                    a: narrow(s.a),
                    b: narrow(s.b),
                    role: Role::Construction,
                    lineage: None,
                },
                Segment {
                    // O-M is the triangle median, an angle bisector only
                    // for equal support sides. Keep the diagnostic label.
                    id: format!("support/{i}/bisector"),
                    a: narrow(s.o),
                    b: narrow(s.m),
                    role: Role::Construction,
                    lineage: None,
                },
            ]
        })
        .collect()
}

/// Whether the XY projections of block controls on either incident edge ray
/// stay at least half a support rail away from the corner, excluding the
/// corner itself. This conservative capacity filter reads every homogeneous
/// control, not just the junctions of the bottom faces.
pub(crate) fn capacity_admissible(
    supports: &[Support],
    blocks: &[crate::bracket::BracketBlock],
) -> bool {
    capacity_controls(supports, 1, blocks.iter().flat_map(|b| &b.controls))
}

/// Apply the same control and rail test to native and block candidates.
pub(crate) fn capacity_controls<'a>(
    supports: &[Support],
    scale: i64,
    controls: impl Iterator<Item = &'a [i64; 4]>,
) -> bool {
    if supports.is_empty() {
        return true;
    }
    use num_bigint::BigInt;
    use num_traits::Zero;
    // Doubled-grid points as homogeneous integers (2 hx, 2 hy, w), w > 0.
    // Arbitrary precision: products of i64 controls and grid coordinates do
    // not fit a fixed-size integer in general.
    let points: Vec<[BigInt; 3]> = controls
        .map(|h| {
            [
                BigInt::from(2 * scale) * h[0],
                BigInt::from(2 * scale) * h[1],
                BigInt::from(h[3]),
            ]
        })
        .collect();
    supports.iter().all(|s| {
        [(s.a, 0), (s.b, 1)].into_iter().all(|(end, k)| {
            let d = sub(end, s.o);
            let (dx, dy) = (BigInt::from(d[0]), BigInt::from(d[1]));
            let required = BigInt::from(s.side_lengths_squared_on_doubled_grid()[k]); // |d|^2
            points.iter().all(|[px, py, w]| {
                let rel = [px - BigInt::from(s.o[0]) * w, py - BigInt::from(s.o[1]) * w];
                let cross = &rel[0] * &dy - &rel[1] * &dx;
                let dot = &rel[0] * &dx + &rel[1] * &dy;
                if !cross.is_zero() || dot <= BigInt::zero() {
                    return true;
                }
                // rel = t d with t > 0 (collinear, same direction) and the
                // point is at distance t |d| / w from O along the edge. The
                // requirement |rel| / w >= |d| / 4 is 4 t >= w, that is
                // 4 dot >= |d|^2 w, a linear test (w > 0).
                BigInt::from(4) * dot >= &required * w
            })
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sketch_layers::{PlannerStrategy, SketchLoop};

    fn job(outer: &[[i32; 2]], holes: &[Vec<[i32; 2]>]) -> SketchLayers {
        SketchLayers {
            outer: SketchLoop {
                id: "outer".into(),
                vertices: outer.to_vec(),
            },
            cuts: holes
                .iter()
                .enumerate()
                .map(|(i, h)| {
                    (
                        SketchLoop {
                            id: format!("hole{i}"),
                            vertices: h.clone(),
                        },
                        [0, 8],
                    )
                })
                .collect(),
            guides: Vec::new(),
            height: 8,
            force_triangulation: false,
            operations: None,
            shift: [0, 0],
            strategy: PlannerStrategy::Automatic,
            lineage: None,
        }
    }

    fn hexagon(scale: i32) -> Vec<[i32; 2]> {
        [[16, 0], [52, 0], [68, 12], [52, 24], [16, 24], [0, 12]]
            .map(|p| [p[0] * scale, p[1] * scale])
            .to_vec()
    }

    fn square(x: i32, y: i32, s: i32, scale: i32) -> Vec<[i32; 2]> {
        [[x, y], [x + s, y], [x + s, y + s], [x, y + s]]
            .map(|p| [p[0] * scale, p[1] * scale])
            .to_vec()
    }

    fn support_at(supports: &[Support], o: [i64; 2]) -> &Support {
        supports
            .iter()
            .find(|s| s.o == o)
            .expect("support at corner")
    }

    #[test]
    fn acute_hexagon_corners_get_symmetric_supports_clear_of_holes() {
        let holes = [square(12, 9, 6, 1), square(50, 9, 6, 1)];
        let supports = supports(&job(&hexagon(1), &holes));
        for o in [[0, 24], [136, 24]] {
            let s = support_at(&supports, o);
            let [ra, rb] = s.side_lengths_squared_on_doubled_grid();
            assert_eq!(ra, rb, "equal rails on the symmetric corner");
            assert_eq!(s.m[1], o[1], "chord midpoint on the bisector y = 12");
            // Up to half of the 20 mm edges, and clear of the holes.
            assert!(ra >= 4 * 5 * 5 * 4, "rail at least 5 mm (doubled grid)");
            for p in [s.a, s.b, s.m] {
                assert!(p[0] < 24 || p[0] > 112);
            }
        }
    }

    /// Invariance holds once every candidate fraction is representable on
    /// the grid, as in recipes expressed in 1/32 mm units (scale 32).
    #[test]
    fn supports_follow_uniform_scaling_on_representable_grid() {
        let one = supports(&job(&hexagon(32), &[]));
        let two = supports(&job(&hexagon(64), &[]));
        assert_eq!(one.len(), two.len());
        for s in &one {
            let t = support_at(&two, [2 * s.o[0], 2 * s.o[1]]);
            assert_eq!(t.a, [2 * s.a[0], 2 * s.a[1]]);
            assert_eq!(t.b, [2 * s.b[0], 2 * s.b[1]]);
        }
    }

    #[test]
    fn acute_corners_keep_supports_after_a_quarter_turn() {
        let turned: Vec<[i32; 2]> = hexagon(1).iter().map(|p| [-p[1], p[0]]).collect();
        let one = supports(&job(&hexagon(1), &[]));
        let rotated = supports(&job(&turned, &[]));
        // Bridges are horizontal, so the turned section may differ where a
        // bridge crosses a support; the acute corners must still be served.
        for o in [[0, 24], [136, 24]] {
            support_at(&one, o);
            let t = support_at(&rotated, [-o[1], o[0]]);
            let [a_squared, b_squared] = t.side_lengths_squared_on_doubled_grid();
            assert!(a_squared.min(b_squared) > 0);
        }
    }

    #[test]
    fn orthogonal_sections_and_forced_triangulation_get_no_support() {
        assert!(supports(&job(&square(0, 0, 10, 1), &[])).is_empty());
        let mut forced = job(&hexagon(1), &[]);
        forced.force_triangulation = true;
        assert!(supports(&forced).is_empty());
    }

    #[test]
    fn a_hole_near_the_corner_limits_or_removes_the_support() {
        // The hole's automatic bridge crosses any support spanning its
        // height (known limitation): the support shrinks or disappears, and
        // never reaches the hole.
        let near = supports(&job(&hexagon(4), &[square(5, 10, 2, 4)]));
        if let Some(s) = near.iter().find(|s| s.o == [0, 96]) {
            for p in [s.a, s.b, s.m] {
                assert!(p[0] < 40, "support stays left of the hole");
            }
        }
    }

    /// Regression (review of 0a3f30c): the former quadratic test in i128
    /// overflowed for large homogeneous weights. A point at 1 mm from the
    /// corner on the edge (doubled distance 2), with weight 2^60, is closer
    /// than a quarter of a 16-unit support side and must be inadmissible.
    #[test]
    fn capacity_is_exact_for_large_homogeneous_weights() {
        let support = Support {
            o: [0, 0],
            a: [16, 0],
            b: [0, 16],
            m: [8, 8],
        };
        let w: i64 = 1 << 60;
        let close = crate::bracket::BracketBlock {
            id: "close".into(),
            degrees: [1, 1, 1],
            controls: vec![[w, 0, 0, w]; 8],
        };
        assert!(!capacity_admissible(
            std::slice::from_ref(&support),
            &[close]
        ));
        let far = crate::bracket::BracketBlock {
            id: "far".into(),
            degrees: [1, 1, 1],
            controls: vec![[2 * w, 0, 0, w]; 8],
        };
        // Doubled distance 4 = 16 / 4: exactly at the limit, admissible.
        assert!(capacity_admissible(std::slice::from_ref(&support), &[far]));
    }
}
