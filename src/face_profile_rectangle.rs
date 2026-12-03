//! Candidate maps between a profile and its rectangular enclosure.
//! The samples rank maps; the volumetric certificate checks the stored result.
use super::{xy, SectionPatch};

type Point = [f64; 2];

fn cross(a: Point, b: Point) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1]]
}

struct Arc {
    vertex: Point,
    samples: Vec<(f64, Point, Point)>,
}

impl Arc {
    fn new(patch: &SectionPatch) -> Self {
        let controls = patch
            .controls
            .iter()
            .step_by(2)
            .map(|p| p.map(|x| x as f64))
            .collect::<Vec<_>>();
        let mut samples = Vec::new();
        for t in [0., 0.5, 1.] {
            let mut work = controls.clone();
            while work.len() > 2 {
                work = work
                    .windows(2)
                    .map(|pair| std::array::from_fn(|i| (1. - t) * pair[0][i] + t * pair[1][i]))
                    .collect();
            }
            let [a, b] = [work[0], work[1]];
            let h: [f64; 3] = std::array::from_fn(|i| (1. - t) * a[i] + t * b[i]);
            let p = [h[0] / h[2], h[1] / h[2]];
            let tangent = std::array::from_fn(|i| (b[i] - a[i] - p[i] * (b[2] - a[2])) / h[2]);
            samples.push((t, p, tangent));
        }
        Self {
            vertex: xy(patch.controls[0]),
            samples,
        }
    }

    fn score(&self, a: Point, b: Point) -> f64 {
        let tangent = sub(b, a);
        self.samples
            .iter()
            .map(|&(t, p, d)| {
                let radial = sub(p, [a[0] + t * tangent[0], a[1] + t * tangent[1]]);
                cross(d, radial).min(cross(tangent, radial))
            })
            .fold(f64::INFINITY, f64::min)
    }
}

/// Keep an existing viable layout. Otherwise match each of the four corners
/// to an ordered vertex and project intervening vertices onto the side along
/// rays from the mean profile vertex. Dynamic programming maximizes the worst
/// local score without searching quadruples of vertices.
pub(super) fn improve(
    ring: &[SectionPatch],
    corners: [Point; 4],
    initial: Vec<Point>,
) -> Vec<Point> {
    let n = ring.len();
    // Bound the cubic layout search. Larger sections keep the linear-space enclosure.
    if n > 64 {
        return initial;
    }
    let arcs = ring.iter().map(Arc::new).collect::<Vec<_>>();
    let score = |p: &[Point]| {
        (0..n)
            .map(|i| arcs[i].score(p[i], p[(i + 1) % n]))
            .fold(f64::INFINITY, f64::min)
    };
    if score(&initial) > 0. {
        return initial;
    }
    let center: Point =
        std::array::from_fn(|k| arcs.iter().map(|a| a.vertex[k]).sum::<f64>() / n as f64);
    let point = |side: usize, i: usize| {
        let normal = (side + 1) % 2;
        let delta = sub(arcs[i % n].vertex, center);
        let t = (corners[side][normal] - center[normal]) / delta[normal];
        (t > 0. && t.is_finite()).then(|| {
            let mut p = std::array::from_fn(|k| center[k] + t * delta[k]);
            p[normal] = corners[side][normal];
            p
        })
    };
    let mut scores = vec![vec![vec![f64::NEG_INFINITY; n + 1]; n]; 4];
    for side in 0..4 {
        for start in 0..n {
            let mut a = corners[side];
            let mut worst = f64::INFINITY;
            for len in 1..n {
                let arc = &arcs[(start + len - 1) % n];
                scores[side][start][len] = worst.min(arc.score(a, corners[(side + 1) % 4]));
                let Some(b) = point(side, start + len) else {
                    break;
                };
                worst = worst.min(arc.score(a, b));
                if worst <= 0. {
                    break;
                }
                a = b;
            }
        }
    }
    let mut winner = None;
    let mut best = 0.;
    for first in 0..n {
        let mut path = vec![(f64::NEG_INFINITY, [0; 4]); n + 1];
        path[0].0 = f64::INFINITY;
        for side in 0..4 {
            let mut next = vec![(f64::NEG_INFINITY, [0; 4]); n + 1];
            for (prev, &(value, ids)) in path.iter().enumerate().filter(|(_, s)| s.0 > 0.) {
                for end in prev + 1..=n - (3 - side) {
                    let v = value.min(scores[side][(first + prev) % n][end - prev]);
                    if v > next[end].0 {
                        let mut ids = ids;
                        ids[side] = first + prev;
                        next[end] = (v, ids);
                    }
                }
            }
            path = next;
        }
        if path[n].0 > best {
            best = path[n].0;
            winner = Some(path[n].1);
        }
    }
    let Some(ids) = winner else {
        return initial;
    };
    let mut result = initial;
    for side in 0..4 {
        let start = ids[side];
        let end = if side == 3 { ids[0] + n } else { ids[side + 1] };
        result[start % n] = corners[side];
        for i in start + 1..end {
            result[i % n] = point(side, i).unwrap();
        }
    }
    result
}
