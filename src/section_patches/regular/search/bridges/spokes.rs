//! Choose endpoints for cuts only. A path advances along each contour in
//! cyclic order and must use all chamber corners. The minimax score uses
//! approximate directions only for proposing cuts; it cannot admit a map.
use super::super::mobile::GRID;
use super::*;
use crate::tolerance::SECTION_ANGLE_NORMAL;

type XY = [f64; 2];

// A quadrilateral between consecutive spokes suggests a distortion from
// the larger planar singular value squared and the determinant. Penalize
// angular warnings before stretch, leaving the decision to P1 on real nets.
pub(in crate::section_patches::regular::search) fn merit(
    positions: &[XY],
    h2: f64,
) -> Option<(bool, u64)> {
    let mut peak = 0.0_f64;
    let mut warning = false;
    let n = positions.len();
    for i in 0..n {
        let [a, b, c] = [n - 1, 0, 1].map(|d| positions[(i + d) % n]);
        let (x, y) = (b[0] - a[0], b[1] - a[1]);
        let (u, v) = (c[0] - b[0], c[1] - b[1]);
        let det = x * v - y * u;
        if det <= 0.0 {
            return None;
        }
        let half = (x * x + y * y + u * u + v * v) / 2.0;
        let high = half + ((half - det) * (half + det)).max(0.0).sqrt();
        let low = det * det / high;
        peak = peak.max(high.max(h2) / low.min(h2));
        let limit = SECTION_ANGLE_NORMAL as f64;
        warning |= (limit * limit - 1.0) * det < 2.0 * limit * (x * u + y * v).abs();
    }
    peak.is_finite().then_some((warning, peak.to_bits()))
}

#[derive(Default)]
struct Walk {
    score: (usize, bool, u64),
    path: Vec<usize>,
}

/// The suffix search depends only on the next site on each contour.
/// Keep a separate state for a warned prefix: if a later warning is
/// unavoidable, discarding it early can discard the better peak score.
fn route(outer: &[XY], inner: &[XY], start: usize, h2: f64) -> Option<Walk> {
    let n = inner.len();
    let last = outer.len() - 1;
    let mut current = BTreeMap::from([((0usize, false), Walk::default())]);
    for i in 0..n {
        let mut next: BTreeMap<(usize, bool), Walk> = BTreeMap::new();
        let [a, b] = [0, 1].map(|t| inner[(start + i + t) % n]);
        for ((u, warned), prefix) in current {
            let stop = (u / GRID + 1) * GRID;
            for v in u..=stop {
                // Leave room for both treatment rails at each stock vertex.
                if v % GRID == 1 || v % GRID == GRID - 1 {
                    continue;
                }
                let left = n - i - 1;
                if (v == last) != (left == 0) || last / GRID - v / GRID > left {
                    continue;
                }
                // Two spokes may share an outer endpoint. Defer that residual
                // three-sided region to L1, preferring four sides where possible.
                let poly = [outer[u], outer[v], b, a];
                let residual = usize::from(u == v);
                let Some((warning, k)) = merit(&poly[residual..], h2) else {
                    continue;
                };
                let score = (
                    prefix.score.0 + residual,
                    warned || warning,
                    prefix.score.2.max(k),
                );
                let state = (v, score.1);
                if next.get(&state).is_none_or(|walk| score < walk.score) {
                    let mut path = prefix.path.clone();
                    path.push(u);
                    next.insert(state, Walk { score, path });
                }
            }
        }
        if next.is_empty() {
            return None;
        }
        current = next;
    }
    current.into_values().min_by_key(|walk| walk.score)
}

pub(super) fn suggest(stock: &[P], ring: &[P], h2: f64) -> Option<Vec<Cut>> {
    let mut sites: Vec<_> = edges(stock)
        .flat_map(|(a, b)| {
            (0..GRID).map(move |k| planar::lerp(a, b, &Q::new(k.into(), GRID.into())))
        })
        .collect();
    sites.push(stock[0].clone());
    let outer: Vec<_> = sites.iter().map(float_point).collect();
    let inner: Vec<_> = ring.iter().map(float_point).collect();
    let (start, walk) = (0..ring.len())
        .filter_map(|s| route(&outer, &inner, s, h2).map(|w| (s, w)))
        .min_by_key(|(_, walk)| walk.score)?;
    Some(
        walk.path
            .into_iter()
            .enumerate()
            .map(|(i, j)| Cut {
                from: sites[j].clone(),
                to: ring[(start + i) % ring.len()].clone(),
            })
            .collect(),
    )
}
