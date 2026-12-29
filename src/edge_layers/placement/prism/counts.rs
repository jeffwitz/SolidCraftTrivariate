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

pub(super) fn balance<C: Coefficient>(
    source: &TensorBody<C>,
    cuts: &[Cuts],
    budget: usize,
) -> Option<Vec<Cuts>> {
    let g = graph(source);
    let mut cuts = cuts.to_vec();
    let mut d = deficit(&cuts);
    let mut fuel = 2 * budget.min(usize::MAX / 2);
    while !d.is_empty() {
        for ((i, j), r) in path(&g, &d)? {
            fuel = fuel.checked_sub(1)?;
            let nodes = cuts[i][j]
                .range(r.range[0].clone()..=r.range[1].clone())
                .collect::<Vec<_>>();
            let w = nodes.windows(2).max_by_key(|w| w[1] - w[0])?;
            let mid = (w[0] + w[1]) * fraction(1, 2);
            cuts[i][j].insert(mid.clone());
            if let Some(((a, b), link, fwd)) = r.link {
                let (_, t) = transport(&source.interfaces[link], fwd, 0, &mid)?;
                cuts[a][b].insert(t);
            }
        }
        let next = deficit(&cuts);
        if next.len() >= d.len() {
            return None;
        }
        d = next;
    }
    let count = cuts.iter().try_fold(0usize, |sum, c| {
        sum.checked_add((c[0].len() - 1).checked_mul(c[2].len() - 1)?)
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
