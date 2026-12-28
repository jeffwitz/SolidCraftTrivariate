//! Finite comparison class: connected bridge graphs with at most one
//! central quad, surrounded by one conforming cyclic strip.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, PartialEq)]
pub enum Rail {
    Uniform,
    Slide,
    Redistribute,
}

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
    pub count: u64,
    pub best_count: u64,
    pub bound: usize,
    pub cells: Vec<Quad>,
    pub middle: bool,
}
impl Plan {
    pub fn score(&self) -> (usize, usize) {
        (self.cells.len(), self.bound)
    }
    fn record(&mut self, cells: &[Quad], bound: usize, count: u64) {
        self.count += count;
        if self.cells.is_empty() || bound < self.bound {
            self.cells = cells.to_vec();
            self.bound = bound;
            self.best_count = 0;
        }
        if bound == self.bound {
            self.best_count += count;
        }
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
            self.plan.record(&self.cells, bound, 1);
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

// Separate exploratory policies. One layer per inner edge. Prefixes with
// identical stock side, site, interval count and running peak have the
// same continuations. Keep one witness and the full multiplicity. For up
// to 8 stock sides and 16 ring sites, even 16 * C(72, 8) fits in u64.
impl Strip<'_> {
    fn slide(&mut self, start: usize, bound: usize, policy: Rail) {
        let stock = &self.s.stock;
        let n = self.ring.len();
        let mut layer = BTreeMap::from([((0, 0, 0, bound), (1u64, self.cells.clone()))]);
        for step in 0..n {
            let mut successors = BTreeMap::new();
            let (a, b) = (
                self.ring[(start + step) % n],
                self.ring[(start + step + 1) % n],
            );
            for ((side, t, used, peak), (count, cells)) in layer {
                let (p, q) = (stock[side], stock[(side + 1) % stock.len()]);
                let pos = |r: i64| std::array::from_fn(|k| p[k] + (q[k] - p[k]) * r / GRID);
                for end in (t + 1)..=GRID {
                    let corner = end == GRID;
                    if !corner && (end < 2 || end > GRID - 2 || used == 3) {
                        continue;
                    }
                    let next = side + usize::from(corner);
                    let left = n - step - 1;
                    if stock.len() - next > left || (next == stock.len() && left > 0) {
                        continue;
                    }
                    let q = [pos(t), pos(end), b, a];
                    let Some(k) = quality(&q, self.s.height) else {
                        continue;
                    };
                    let parts = if corner || policy == Rail::Redistribute {
                        0
                    } else {
                        used + 1
                    };
                    let state = (next, end % GRID, parts, peak.max(k));
                    let entry = successors.entry(state).or_insert_with(|| {
                        let mut witness = cells.clone();
                        witness.push(q);
                        (0u64, witness)
                    });
                    entry.0 += count;
                }
            }
            if successors.is_empty() {
                return;
            }
            layer = successors;
        }
        for ((_, _, _, peak), (count, cells)) in layer {
            self.plan.record(&cells, peak, count)
        }
    }
}

fn complete(s: &Scene, chosen: &[Bridge], rail: Rail) -> Option<Plan> {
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
        match rail {
            Rail::Uniform => search.walk(0, start, ring.len(), bound),
            _ => search.slide(start, bound, rail),
        }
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

fn search(s: &Scene, rest: &[Bridge], chosen: &mut Vec<Bridge>, out: &mut Vec<Plan>, rail: Rail) {
    let h = s.cuts.len();
    if chosen.len() >= h - 1 && connected(h, chosen) {
        if let Some(plan) = complete(s, chosen, rail) {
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
        search(s, &rest[m + 1..], chosen, out, rail);
        chosen.pop();
    }
}

pub fn solve(s: &Scene, bridges: &[Bridge], rail: Rail) -> Vec<Plan> {
    let mut out = Vec::new();
    search(s, bridges, &mut vec![], &mut out, rail);
    out.sort_by_key(|p| p.score());
    out
}
