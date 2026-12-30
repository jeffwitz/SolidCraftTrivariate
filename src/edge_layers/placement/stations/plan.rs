//! Contact stations are transported across opposite edges of quads.
//! Both ends of each rail must use one profile, including at a mitre.
use super::*;

pub(super) struct Closure {
    pub marked: Set<Edge>, // directed, support first
    pub first: Map<Edge, Face>,
    pub diagonal: bool,
}

impl Closure {
    pub fn new(s: &Stock, specs: &Map<Edge, (Q, Finish)>, budget: usize) -> Result<Self> {
        let m = &s.topology;
        let labels = m.supports(&s.view.turns)?;
        let mut incident: Map<usize, Vec<Edge>> = Map::new();
        let mut sides = Map::new();
        let mut marked = Set::new();
        for &e in specs.keys() {
            let [owner] = m.edge_cells[&e].iter().copied().collect::<Vec<_>>()[..] else {
                return Err("unresolved convex star");
            };
            let c = s.view.cells[owner];
            let faces = &m.boundary[&e];
            sides.insert(e, [labels[&faces[0]], labels[&faces[1]]]);
            for v in e {
                incident.entry(v).or_default().push(e);
                let i = c.iter().position(|&w| w == v).ok_or("lost sharp corner")?;
                for a in 0..3 {
                    let w = c[i ^ (1 << a)];
                    if !e.contains(&w) {
                        marked.insert([v, w]);
                    }
                }
            }
        }
        let mut diagonal = false;
        for (&v, rails) in &incident {
            let star = m.at[&v]
                .iter()
                .flat_map(|f| rim(m.cycle[f]))
                .filter(|e| e.contains(&v) && s.view.turns[e] != Turn::Smooth)
                .collect::<Set<_>>();
            if star.iter().any(|e| s.view.turns[e] != Turn::Convex)
                || !(star.len() == 3 || (star.len() == 2 && rails.len() == 2))
            {
                return Err("incomplete or nonconvex terminal star");
            }
            diagonal |= rails.len() == 2 && star.len() == 3;
        }
        let first = choose(&incident, &sides, budget)?;
        // A station must cross the whole row on both sides of each
        // interface, even if the second cell has no selected edge.
        let mut work: Vec<_> = marked.iter().copied().collect();
        while let Some([a, b]) = work.pop() {
            for &i in &m.edge_cells[&key([a, b])] {
                let c = s.view.cells[i];
                let find = |q| {
                    c.iter()
                        .position(|&v| v == q)
                        .ok_or("missing station vertex")
                };
                let (u, v) = (find(a)?, find(b)?);
                for k in 0..3 {
                    let d = 1 << k;
                    let edge = [c[u ^ d], c[v ^ d]];
                    if (u ^ v) != d && marked.insert(edge) {
                        work.push(edge);
                    }
                }
            }
        }
        let first = first
            .into_iter()
            .map(|(e, f)| {
                let q = m.boundary[&e].iter().find(|q| labels[*q] == f).unwrap();
                (e, *q)
            })
            .collect();
        Ok(Self {
            marked,
            first,
            diagonal,
        })
    }
}

// Quarter-circle midpoints over Q cannot be symmetric. Choose a clock
// jointly on all incident faces. An open pair must agree at the common
// support. Three rails admit a single stereographic chart exactly when
// the order is transitive. Deterministic bounded search, no recursion.
pub(super) fn choose(
    incident: &Map<usize, Vec<Edge>>,
    sides: &Map<Edge, [Face; 2]>,
    budget: usize,
) -> Result<Map<Edge, Face>> {
    let order: Vec<_> = sides.keys().copied().collect();
    let mut at = 0;
    let mut choice = vec![0; order.len()];
    let mut assigned = Map::new();
    for _ in 0..budget.saturating_mul(budget) {
        if at == order.len() {
            return Ok(assigned);
        }
        if choice[at] == 2 {
            choice[at] = 0;
            at = at.checked_sub(1).ok_or("incompatible mitre clocks")?;
            assigned.remove(&order[at]);
            continue;
        }
        let e = order[at];
        let f = sides[&e][choice[at]];
        choice[at] += 1;
        assigned.insert(e, f);
        let ok = e.iter().all(|v| {
            let rails = &incident[v];
            if rails.iter().any(|k| !assigned.contains_key(k)) {
                return true;
            }
            match rails.as_slice() {
                [a, b] => sides[a]
                    .iter()
                    .filter(|x| sides[b].contains(x))
                    .all(|x| (assigned[a] == *x) == (assigned[b] == *x)),
                [a, b, c] => key([assigned[a], assigned[b], assigned[c]])
                    .windows(2)
                    .any(|p| p[0] == p[1]),
                _ => true,
            }
        });
        if ok {
            at += 1;
        } else {
            assigned.remove(&e);
        }
    }
    Err("contact station search budget reached")
}
