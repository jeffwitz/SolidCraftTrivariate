//! A provisional column with one opening may use cuts between existing
//! stations only. A spoke never creates an intersection parameter on
//! the boundary. The original, oriented spans are still the oracle.
use super::*;

struct Site {
    point: [Q; 2],
    directions: [[Q; 2]; 2],
}

fn stations(c: &Contour, reverse: bool) -> Vec<Site> {
    let pieces = &c.pieces;
    let mut list = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        let next = &piece.controls;
        let before = &pieces[(i + pieces.len() - 1) % pieces.len()].controls;
        let point = affine(&next[0]);
        let mut directions = [
            planar::sub(&point, &affine(&before[before.len() - 2])),
            planar::sub(&affine(&next[1]), &point),
        ];
        if reverse {
            directions = directions.map(|v| v.map(|x| -x));
        }
        list.push(Site { point, directions });
    }
    if reverse {
        list.reverse();
    }
    list
}

// Both incident rays must leave the connector strictly on the
// material side. The score just ranks proposals. The chart and exact
// boundary certificates decide whether a collection actually works.
fn clearance(a: &Site, b: &Site) -> Option<Q> {
    let mut worst = Q::one();
    for (p, q) in [(a, b), (b, a)] {
        let d = planar::sub(&q.point, &p.point);
        for t in &p.directions {
            let s = planar::cross2(t, &d);
            if s <= Q::zero() {
                return None;
            }
            worst = worst.min(s.pow(2) / (planar::dot(t, t) * planar::dot(&d, &d)));
        }
    }
    Some(worst)
}

type Link = (usize, usize);

// Each link goes forward on the outside and backward around the hole.
// A cyclic traversal of the second loop then has exactly one ascent.
fn follows(path: &[Link], next: Link) -> bool {
    let Some(&(i, last)) = path.last() else {
        return true;
    };
    if next.0 <= i || path.iter().any(|&(_, j)| j == next.1) {
        return false;
    }
    let start = path[0].1;
    if last > start {
        next.1 > start && next.1 < last
    } else {
        next.1 < last || next.1 > start
    }
}

const TRIALS: usize = 18;
const SIDES: usize = 4;
const EXPANSIONS: usize = 20_000;

fn ranked(outer: &[Site], inner: &[Site]) -> Vec<Vec<Link>> {
    let mut paths = vec![(vec![], vec![])];
    'next: for (i, a) in outer.iter().enumerate() {
        for (j, b) in inner.iter().enumerate() {
            let Some(angle) = clearance(a, b) else {
                continue;
            };
            for k in 0..paths.len() {
                let (scores, selected) = &paths[k];
                if selected.len() == SIDES || !follows(selected, (i, j)) {
                    continue;
                }
                let mut next = selected.clone();
                let mut order = scores.clone();
                next.push((i, j));
                order.push(angle.clone());
                order.sort();
                paths.push((order, next));
                if paths.len() >= EXPANSIONS {
                    break 'next;
                }
            }
        }
    }
    paths.retain(|(_, links)| links.len() >= 2);
    paths.sort_unstable_by(|a, b| a.1.len().cmp(&b.1.len()).then_with(|| a.cmp(b)));
    paths
        .into_iter()
        .rev()
        .take(TRIALS)
        .map(|(_, links)| links)
        .collect()
}

pub(super) fn plan<C: Coefficient + Copy>(
    sketch: &Sketch,
    mode: Layout,
) -> Option<RegularSection<C>> {
    if sketch.operations.len() != 1 {
        return None;
    }
    let (contours, reverse) = sections(sketch).ok()?;
    // Only spend this budget when both contours need compound sides.
    if contours
        .iter()
        .any(|c| c.pieces.len() <= SIDES || c.pieces.len() > MAX_CORNERS)
    {
        return None;
    }
    let a = stations(&contours[0], reverse[0]);
    let b = stations(&contours[1], reverse[1]);
    for links in ranked(&a, &b) {
        let cuts = links
            .into_iter()
            .map(|(i, j)| cuts::Cut {
                from: a[i].point.clone(),
                to: b[j].point.clone(),
            })
            .collect();
        let input = ArrangementInput {
            contours: contours.clone(),
            cuts,
            designated: Default::default(),
        };
        if let Ok(result) = candidate::<C>(sketch, &reverse, &input, false, mode) {
            return Some(result);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cyclic_links_are_reversed_once_regardless_of_the_seam() {
        // Exhaust the short orders against the winding of the closed
        // cycle, including duplicate endpoints and both wrap directions.
        for n in 2_usize..=SIDES {
            let count = SIDES + 1;
            for k in 0..count.pow(n as u32) {
                let seq = (0..n)
                    .map(|j| (j, k / count.pow(j as u32) % count))
                    .collect::<Vec<_>>();
                let accepted = (1..n).all(|j| follows(&seq[..j], seq[j]));
                let steps = (0..n)
                    .map(|j| (seq[j].1 + count - seq[(j + 1) % n].1) % count)
                    .collect::<Vec<_>>();
                let expected = steps.iter().all(|d| *d > 0) && steps.iter().sum::<usize>() == count;
                assert_eq!(accepted, expected, "{seq:?}");
            }
        }
        assert!(!follows(&[(1, 0)], (1, 1)));
        assert!(!follows(&[(2, 0)], (1, 1)));
    }

    fn half_plane(x: i64, y: i64, sign: i64) -> Site {
        let ray = [Q::from_integer(sign.into()), Q::zero()];
        Site {
            point: [x, y].map(|v| Q::from_integer(v.into())),
            directions: [ray.clone(), ray],
        }
    }

    #[test]
    fn visible_from_both_incident_rays_at_both_ends() {
        let start = half_plane(0, 0, 1);
        assert!(clearance(&start, &half_plane(0, 0, -1)).is_none());
        assert!(clearance(&start, &half_plane(2, 0, -1)).is_none());
        assert!(clearance(&start, &half_plane(2, 1, 1)).is_none());
        assert!(clearance(&start, &half_plane(2, -1, -1)).is_none());
        let mut end = half_plane(1_000_000, 1, -1);
        assert!(clearance(&start, &end).is_some());
        end.directions[1][0] = Q::one();
        assert!(clearance(&start, &end).is_none());
    }
}
