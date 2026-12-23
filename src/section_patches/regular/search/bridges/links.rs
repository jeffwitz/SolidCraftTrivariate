//! Wall discovery does not produce a NURBS chart. The two endpoints are
//! ordered by material winding and every pair is considered, even if a
//! different pair of sides is closer. A third loop can be entirely inside.
use super::*;

pub(super) struct Bridge {
    pub corners: [P; 4],
    owners: [usize; 2],
    gap: Q,
}
impl Bridge {
    pub fn join(&self, p: &P, q: &P) -> bool {
        let [a, b, c, d] = &self.corners;
        (p == b && q == c) || (p == d && q == a)
    }
    pub fn cuts(&self) -> [Cut; 2] {
        let [a, b, c, d] = &self.corners;
        [(b, c), (d, a)].map(|(p, q)| Cut {
            from: p.clone(),
            to: q.clone(),
        })
    }
    fn compatible(&self, other: &Self) -> bool {
        if self.owners == other.owners {
            return false;
        }
        let [_, x, _, y] = &self.corners;
        let [_, a, _, b] = &other.corners;
        if [a, b].iter().any(|p| *p == x || *p == y) {
            return false;
        }
        let overlap = planar::clip(&self.corners, &other.corners);
        planar::signed_area(&overlap).is_zero()
    }
}
fn clear(q: &[P; 4], ring: &[P]) -> bool {
    !edges(ring).any(|(a, b)| edges(q).any(|(c, d)| planar::segments_intersect(a, b, c, d)))
}
pub(super) fn convex(p: &[P]) -> bool {
    (0..p.len())
        .all(|i| planar::orient(&p[i], &p[(i + 1) % p.len()], &p[(i + 2) % p.len()]).is_positive())
}

pub(super) fn candidates(stock: &[P], holes: &[Vec<P>]) -> Vec<Bridge> {
    let mut links = vec![];
    let eligible: Vec<_> = holes.iter().map(|p| convex(p)).collect();
    for (i, u) in holes.iter().enumerate() {
        for (j, v) in holes.iter().enumerate().skip(i + 1) {
            if !eligible[i] || !eligible[j] {
                continue;
            }
            for (b, a) in edges(u) {
                for (d, c) in edges(v) {
                    let corners = [a.clone(), b.clone(), c.clone(), d.clone()];
                    if !convex(&corners) || !clear(&corners, stock) {
                        continue;
                    }
                    if holes.iter().enumerate().any(|(k, r)| {
                        k != i && k != j && (!clear(&corners, r) || planar::inside(&corners, &r[0]))
                    }) {
                        continue;
                    }
                    links.push(Bridge {
                        corners,
                        owners: [i, j],
                        gap: planar::gap_squared(a, b, c, d),
                    });
                }
            }
        }
    }
    links.sort_by(|a, b| a.gap.cmp(&b.gap));
    links
}

// Enumerate compatible subsets, including partial connectivity. For larger
// inputs descend closest-first and retain the prefix when the budget binds.
fn visit<'a>(
    links: &'a [Bridge],
    set: &mut Vec<&'a Bridge>,
    out: &mut Vec<Vec<&'a Bridge>>,
    limit: usize,
) -> bool {
    for (i, link) in links.iter().enumerate() {
        if set.iter().any(|p| !p.compatible(link)) {
            continue;
        }
        if out.len() == limit {
            return false;
        }
        set.push(link);
        out.push(set.clone());
        if !visit(&links[i + 1..], set, out, limit) {
            return false;
        }
        set.pop();
    }
    true
}

pub(super) fn sets(links: &[Bridge], n: usize) -> (Vec<Vec<&Bridge>>, bool) {
    let mut out = vec![];
    if n <= SMALL_GRAPH {
        // At most one bridge per unordered pair, hence depth at most six.
        // The small-graph reference must not inherit either large-job limit.
        let complete = visit(links, &mut vec![], &mut out, usize::MAX);
        out.sort_by_key(|s| std::cmp::Reverse(s.len()));
        return (out, !complete);
    }
    let complete = visit(links, &mut vec![], &mut out, GROUP_BUDGET);
    // The prefix follows exact gap order. Within it, prefer larger groups,
    // retaining distance and source order for ties.
    out.sort_by_key(|s| std::cmp::Reverse(s.len()));
    let limited = !complete || out.len() > TRIAL_BUDGET;
    out.truncate(TRIAL_BUDGET);
    (out, limited)
}
