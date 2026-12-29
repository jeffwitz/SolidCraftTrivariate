//! Close the number of strips, not the numerical values of the
//! parameters on opposite edges. This makes an affine circuit with a
//! contraction harmless. A path either ends on another deficit or a
//! free boundary. Every step must strictly decrease total imbalance.
use super::*;

type Side = (usize, usize);
struct Route {
    range: [Q; 2],
    link: Option<(Side, usize, bool)>,
}
type Graph = Map<Side, Vec<Route>>;

fn graph<C: Coefficient>(source: &TensorBody<C>) -> Graph {
    let names: Map<_, _> = source
        .parents
        .iter()
        .enumerate()
        .map(|(i, p)| (&p.id, i))
        .collect();
    let side = |r: &crate::nurbs_interface::BoundaryRegion| {
        (names[&r.parent_id], 2 * r.axis + r.upper as usize)
    };
    let mut g = Graph::new();
    for (j, i) in source.interfaces.iter().enumerate() {
        for fwd in [true, false] {
            let (a, b) = if fwd {
                (&i.first, &i.second)
            } else {
                (&i.second, &i.first)
            };
            g.entry(side(a)).or_default().push(Route {
                range: a.domain[0].map(rational),
                link: Some((side(b), j, fwd)),
            });
        }
    }
    for f in &source.boundary_regions {
        if f.region.axis != 2 {
            g.entry(side(&f.region)).or_default().push(Route {
                range: f.region.domain[0].map(rational),
                link: None,
            });
        }
    }
    g
}

fn deficit(cuts: &[Cuts]) -> Vec<Side> {
    let mut d = Vec::new();
    for (i, c) in cuts.iter().enumerate() {
        for j in 0..4 {
            let gap = c[j ^ 1].len().saturating_sub(c[j].len());
            d.extend(std::iter::repeat_n((i, j), gap));
        }
    }
    d
}

fn path<'a>(g: &'a Graph, d: &[Side]) -> Option<Vec<(Side, &'a Route)>> {
    let mut queue = VecDeque::new();
    let mut seen = Set::new();
    for &s in d {
        queue.push_back((s, vec![]));
    }
    while let Some((s, steps)) = queue.pop_front() {
        if !seen.insert(s) {
            continue;
        }
        for r in g.get(&s)? {
            let mut active = steps.clone();
            active.push((s, r));
            let Some(((i, j), _, _)) = r.link else {
                return Some(active);
            };
            if d.contains(&(i, j))
                && (active[0].0 != (i, j) || d.iter().filter(|&&e| e == (i, j)).count() > 1)
            {
                return Some(active);
            }
            queue.push_back(((i, j ^ 1), active));
        }
    }
    None
}

// A closed strip may have a nonzero deficit with no opposite station
// that can absorb it. In that case only the parity of the rim is needed.
// A dual path inserts one cut on each crossed wall. Each interior strip
// gains two stations. Both odd ends become even, or the path ends on an
// exterior wall. Prefer the shortest path, never double every side.
fn pair_odd<'a>(g: &'a Graph, odd: &Set<usize>) -> Option<Vec<(Side, &'a Route)>> {
    let mut queue = VecDeque::new();
    let mut seen: Map<usize, Set<usize>> = Map::new();
    for &i in odd {
        queue.push_back((i, i, vec![]));
    }
    while let Some((i, source, steps)) = queue.pop_front() {
        // Keep the two nearest distinct sources. With only one, two
        // opposing fronts stop one another before either reaches the
        // opposite end. A third cannot improve the shortest route since
        // at least one of the first two is distinct from its destination.
        let origins = seen.entry(i).or_default();
        if origins.len() >= 2 || !origins.insert(source) {
            continue;
        }
        for j in 0..4 {
            let from = (i, j);
            for r in g.get(&from)? {
                let mut active = steps.clone();
                active.push((from, r));
                let Some(((to, _), _, _)) = r.link else {
                    return Some(active);
                };
                if to != source && odd.contains(&to) {
                    return Some(active);
                }
                queue.push_back((to, source, active));
            }
        }
    }
    None
}

fn insert<C: Coefficient>(
    source: &TensorBody<C>,
    cuts: &mut [Cuts],
    path: Vec<(Side, &Route)>,
    fuel: &mut usize,
) -> Option<()> {
    for ((i, j), r) in path {
        *fuel = fuel.checked_sub(1)?;
        let nodes = cuts[i][j]
            .range(r.range[0].clone()..=r.range[1].clone())
            .collect::<Vec<_>>();
        let w = nodes.windows(2).max_by_key(|w| w[1] - w[0])?;
        let mid = (w[0] + w[1]) * fraction(1, 2);
        if !cuts[i][j].insert(mid.clone()) {
            return None;
        }
        if let Some(((a, b), link, fwd)) = r.link {
            let (_, t) = transport(&source.interfaces[link], fwd, 0, &mid)?;
            if !cuts[a][b].insert(t) {
                return None;
            }
        }
    }
    Some(())
}
pub(super) fn rectangular(c: &Cuts) -> bool {
    c[0].len() == c[1].len() && c[2].len() == c[3].len()
}

pub(super) fn balance<C: Coefficient>(
    source: &TensorBody<C>,
    cuts: &[Cuts],
    budget: usize,
) -> Option<Vec<Cuts>> {
    let g = graph(source);
    let mut cuts = cuts.to_vec();
    let mut d = deficit(&cuts);
    let mut fuel = budget.saturating_mul(2);
    while !d.is_empty() {
        let Some(p) = path(&g, &d) else {
            break;
        };
        insert(source, &mut cuts, p, &mut fuel)?;
        let next = deficit(&cuts);
        if next.len() >= d.len() {
            break;
        }
        d = next;
    }
    let odd = |cuts: &[Cuts]| {
        cuts.iter()
            .enumerate()
            .filter_map(|(i, c)| (c.iter().map(Set::len).sum::<usize>() % 2 != 0).then_some(i))
            .collect::<Set<_>>()
    };
    let mut ends = odd(&cuts);
    while !ends.is_empty() {
        insert(source, &mut cuts, pair_odd(&g, &ends)?, &mut fuel)?;
        let next = odd(&cuts);
        if next.len() >= ends.len() {
            return None;
        }
        ends = next;
    }
    let count = cuts.iter().try_fold(0usize, |sum, c| {
        let cell_count = if rectangular(c) {
            (c[0].len() - 1).checked_mul(c[2].len() - 1)?
        } else {
            (c.iter().map(Set::len).sum::<usize>() - 4).checked_mul(3)? / 2
        };
        sum.checked_add(cell_count)
    })?;
    (count <= budget).then_some(cuts)
}

/// Linear interpolation of parameter stations between opposite sides.
/// These are proposals for the internal points. The exterior restrictions
/// and exact geometry checks are the same as for the other layouts.
pub(super) fn grid<'a, C: Coefficient>(
    p: &'a TensorParent<C>,
    c: &Cuts,
    v: &mut Vertices<'a>,
) -> Result<Vec<[usize; 2]>> {
    let sides = c.each_ref().map(|s| s.iter().collect::<Vec<_>>());
    let nx = sides[2].len() - 1;
    let ny = sides[0].len() - 1;
    let mix = |a: &Q, b: &Q, i: usize, n: usize| a + (b - a) * fraction(i as i64, n as i64);
    let mut cells = vec![];
    for j in 0..=ny {
        for i in 0..=nx {
            let x = mix(sides[2][i], sides[3][i], j, ny);
            let y = mix(sides[0][j], sides[1][j], i, nx);
            cells.push(v.at(p, [x, y])?);
        }
    }
    Ok(cells)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn odd_ends_can_meet_inside_a_strip_without_a_free_side() {
        for length in 3..=52 {
            let mut g = Graph::new();
            for cell in 0..=length {
                for side in 0..4 {
                    g.insert((cell, side), vec![]);
                }
            }
            for i in 0..length {
                for (a, b) in [((i, 1), (i + 1, 0)), ((i + 1, 0), (i, 1))] {
                    g.get_mut(&a).unwrap().push(Route {
                        range: [fraction(0, 1), fraction(1, 1)],
                        link: Some((b, i, a.0 == i)),
                    });
                }
            }
            let ends = Set::from([0, length]);
            let path = pair_odd(&g, &ends).unwrap();
            assert_eq!(path.len(), length);
            let mut i = path[0].0 .0;
            let source = i;
            for ((owner, _), edge) in path {
                assert_eq!(owner, i);
                i = edge.link.unwrap().0 .0;
            }
            assert!(ends.contains(&source) && ends.contains(&i) && i != source);
            assert!(pair_odd(&g, &Set::from([source])).is_none());
        }
    }
}
