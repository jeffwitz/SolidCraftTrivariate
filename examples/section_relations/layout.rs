//! Finite comparison class: connected bridge graphs with at most one
//! central quad, surrounded by one conforming cyclic strip.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
pub struct Bridge {
    pub key: Key,
    pub quad: Quad,
    pub k: usize,
    pub suggested: bool,
}

pub fn evaluate(s: &Scene, [i, u, j, v]: Key) -> (Quad, &'static str, Option<usize>) {
    let (a, b) = (&s.cuts[i], &s.cuts[j]);
    let q = [a[(u + 1) % a.len()], a[u], b[(v + 1) % b.len()], b[v]];
    if !convex(&q) {
        return (q, "shape", None);
    }
    if contact(&q, &s.stock) {
        return (q, "stock", None);
    }
    // Strict turns put q outside both convex source cuts. Testing the
    // two joins alone would miss a third cut lying entirely inside q.
    if s.cuts
        .iter()
        .enumerate()
        .any(|(m, l)| m != i && m != j && (contact(l, &q) || inside(&q, l[0])))
    {
        return (q, "obstacle", None);
    }
    match quality(&q, s.height) {
        Some(k) => (q, "eligible", Some(k)),
        None => (q, "stretch", None),
    }
}

pub struct Plan {
    pub keys: Vec<Key>,
    pub proposed: bool,
    pub count: usize,
    pub best_count: usize,
    pub bound: usize,
    pub cells: Vec<Quad>,
    pub middle: bool,
}
impl Plan {
    pub fn score(&self) -> (usize, usize) {
        (self.cells.len(), self.bound)
    }
    pub fn json(&self) -> Json {
        object([
            ("bridges", array(&self.keys, |k| array(*k, num))),
            ("proposed", Json::Bool(self.proposed)),
            ("placements", num(self.count)),
            ("ties", num(self.best_count)),
            ("ceiling", num(self.bound)),
            ("centre", Json::Bool(self.middle)),
            ("cells", array(&self.cells, quad_json)),
        ])
    }
}

fn cycles(s: &Scene, chosen: &[Bridge]) -> Option<(Vec<V>, Option<Quad>)> {
    // One successor per cut vertex. A bridge transposes the successors
    // of two different walls. It does not merge or move the sites.
    let mut next: BTreeMap<_, _> = s.cuts.iter().flat_map(|l| edges(l)).collect();
    for &Bridge {
        quad: [p, q, r, t], ..
    } in chosen
    {
        if next.insert(q, r) != Some(p) || next.insert(t, p) != Some(r) {
            return None;
        }
    }
    let (mut ring, mut centre) = (None, None);
    // Source order (not a spatial sort) also fixes rotation ties.
    for &p in s.cuts.iter().flatten() {
        if !next.contains_key(&p) {
            continue;
        }
        let mut path = vec![p];
        let mut q = next.remove(&p)?;
        while q != p {
            path.push(q);
            q = next.remove(&q)?;
        }
        if area2(&path) > 0 {
            if ring.replace(path).is_some() {
                return None;
            }
        } else {
            path.reverse();
            if centre.replace(path.try_into().ok()?).is_some() {
                return None;
            }
        }
    }
    if centre.is_some() != (chosen.len() == s.cuts.len()) {
        return None;
    }
    Some((ring?, centre))
}

// Enumerate all compositions of the inner length into 1..=4 equally
// spaced intervals per stock edge, pruning only impossible prefixes.
struct Strip<'a> {
    s: &'a Scene,
    ring: &'a [V],
    cells: Vec<Quad>,
    plan: Plan,
}
impl Strip<'_> {
    fn walk(&mut self, side: usize, at: usize, left: usize, bound: usize) {
        let stock = &self.s.stock;
        if side == stock.len() {
            if left != 0 {
                return;
            }
            self.plan.count += 1;
            if self.plan.cells.is_empty() || bound < self.plan.bound {
                self.plan.cells.clone_from(&self.cells);
                self.plan.bound = bound;
                self.plan.best_count = 0;
            }
            if bound == self.plan.bound {
                self.plan.best_count += 1
            }
            return;
        }
        let (a, b) = (stock[side], stock[(side + 1) % stock.len()]);
        let remaining = stock.len() - side - 1;
        let n = self.ring.len();
        for parts in 1..=4.min(left) {
            if !(remaining..=4 * remaining).contains(&(left - parts)) {
                continue;
            }
            let pos =
                |i: usize| std::array::from_fn(|k| a[k] + (b[k] - a[k]) * i as i64 / parts as i64);
            let mut k = bound;
            let old = self.cells.len();
            for i in 0..parts {
                let quad = [
                    pos(i),
                    pos(i + 1),
                    self.ring[(at + i + 1) % n],
                    self.ring[(at + i) % n],
                ];
                let Some(t) = quality(&quad, self.s.height) else {
                    break;
                };
                self.cells.push(quad);
                k = k.max(t);
            }
            if self.cells.len() == old + parts {
                self.walk(side + 1, at + parts, left - parts, k)
            }
            self.cells.truncate(old);
        }
    }
}

fn complete(s: &Scene, chosen: &[Bridge]) -> Option<Plan> {
    let (ring, centre) = cycles(s, chosen)?;
    let mut bound = chosen.iter().map(|b| b.k).max()?;
    let mut cells = chosen.iter().map(|b| b.quad).collect::<Vec<_>>();
    if let Some(q) = centre {
        bound = bound.max(quality(&q, s.height)?);
        cells.push(q);
    }
    let plan = Plan {
        keys: chosen.iter().map(|b| b.key).collect(),
        proposed: chosen.iter().all(|b| b.suggested),
        count: 0,
        best_count: 0,
        bound,
        cells: vec![],
        middle: centre.is_some(),
    };
    let mut search = Strip {
        s,
        ring: &ring,
        cells,
        plan,
    };
    for start in 0..ring.len() {
        search.walk(0, start, ring.len(), bound)
    }
    (search.plan.count > 0).then_some(search.plan)
}

fn connected(n: usize, chosen: &[Bridge]) -> bool {
    let mut seen = BTreeSet::from([0]);
    for _ in 1..n {
        for b in chosen {
            let [i, _, j, _] = b.key;
            if seen.contains(&i) || seen.contains(&j) {
                seen.extend([i, j]);
            }
        }
    }
    seen.len() == n
}

fn search(s: &Scene, rest: &[Bridge], chosen: &mut Vec<Bridge>, out: &mut Vec<Plan>) {
    let h = s.cuts.len();
    if chosen.len() >= h - 1 && connected(h, chosen) {
        if let Some(plan) = complete(s, chosen) {
            out.push(plan);
        }
    }
    if chosen.len() == h {
        return;
    }
    for (m, b) in rest.iter().enumerate() {
        let [i, u, j, v] = b.key;
        if chosen.iter().any(|old| {
            let [a, x, c, y] = old.key;
            (i == a && j == c)
                || [(i, u), (j, v)]
                    .iter()
                    .any(|w| [(a, x), (c, y)].contains(w))
        }) {
            continue;
        }
        chosen.push(*b);
        search(s, &rest[m + 1..], chosen, out);
        chosen.pop();
    }
}

pub fn solve(s: &Scene, bridges: &[Bridge]) -> Vec<Plan> {
    let mut out = Vec::new();
    search(s, bridges, &mut vec![], &mut out);
    out.sort_by_key(|p| p.score());
    out
}
