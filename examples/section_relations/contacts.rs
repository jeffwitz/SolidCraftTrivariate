//! Source indices only. A disk is a witness for ordering, never a new site.
use super::*;
use num_traits::Zero;
use solidcraft_trivariate::exact::{
    bezier::Q,
    planar::{lerp, sub as delta, Point},
};
use std::collections::BTreeMap;

type Disk = (Point, Point, Point); // centre and points of tangency
pub type Key = [usize; 4]; // cut, side, cut, side
pub struct Cue {
    pub kind: &'static str,
    pub clear: bool,
    disks: Vec<Disk>,
}
impl Cue {
    pub fn witnesses(&self) -> Json {
        let xy = |p: &Point| {
            Json::Array(
                p.iter()
                    .map(|x| text((x / int(GRID)).to_string()))
                    .collect(),
            )
        };
        Json::Array(
            self.disks
                .iter()
                .map(|(c, a, b)| Json::Array(vec![xy(c), xy(a), xy(b)]))
                .collect(),
        )
    }
}
fn int(x: impl Into<num_bigint::BigInt>) -> Q {
    Q::from_integer(x.into())
}
fn norm(u: &Point) -> Q {
    u.iter().map(|x| x * x).sum()
}
fn disk(p: Point, q: Point) -> Disk {
    (lerp(&p, &q, &(int(1) / int(2))), p, q)
}

// For each possible obstacle point X, |X-C|²-|P-C|² is affine in C.
// The two endpoint disks therefore protect an entire two-tip interval.
fn empty(s: &Scene, i: usize, j: usize, (c, p, _): &Disk) -> bool {
    let r2 = norm(&delta(p, c));
    let outside = |loop_: &[V]| {
        edges(loop_).all(|(a, b)| {
            let d = sub(b, a);
            let t = (0..2).map(|k| (&c[k] - int(a[k])) * int(d[k])).sum::<Q>() / int(dot(d, d));
            let x = lerp(&pt(a), &pt(b), &t.clamp(Q::zero(), int(1)));
            norm(&delta(&x, c)) > r2
        })
    };
    outside(&s.stock)
        && s.cuts
            .iter()
            .enumerate()
            .all(|(k, l)| k == i || k == j || outside(l))
}

// C(t)=(P+Q)/2+t*perp(Q-P). Intersect the two normal cones with this
// line, retaining *all* incident sides active at each limiting event.
fn switches(a: &[V], b: &[V], u: usize, v: usize) -> Option<(Vec<[usize; 2]>, Vec<Disk>)> {
    let (p, q) = (a[u], b[v]);
    let [x, y] = sub(q, p);
    let dir = [-y, x];
    let mut bounds = [Vec::new(), Vec::new()];
    for (cut, l, k, r) in [(0, a, u, q), (1, b, v, p)] {
        let prev = (k + l.len() - 1) % l.len();
        for (side, next) in [(prev, prev), (k, (k + 1) % l.len())] {
            let e = sub(l[next], l[k]);
            let c = dot(sub(r, l[k]), e);
            if c > 0 {
                return None;
            }
            let m = 2 * dot(dir, e);
            if m != 0 {
                bounds[usize::from(m > 0)].push((int(-c) / int(m), cut, side));
            }
        }
    }
    let lo = &bounds[0].iter().max()?.0;
    let hi = &bounds[1].iter().min()?.0;
    if lo >= hi {
        return None;
    }
    let mut pairs = Vec::new();
    for (t, c, e) in &bounds[0] {
        for (w, f, g) in &bounds[1] {
            if t == lo && w == hi && c != f {
                pairs.push(if *c == 0 { [*e, *g] } else { [*g, *e] });
            }
        }
    }
    let centre = |t: &Q| std::array::from_fn(|k| int(p[k] + q[k]) / int(2) + t * int(dir[k]));
    Some((pairs, [lo, hi].map(|t| (centre(t), pt(p), pt(q))).to_vec()))
}

fn band(a: V, b: V, c: V, d: V) -> Option<Disk> {
    let (u, v) = (sub(b, a), sub(d, c));
    if turn([0, 0], u, v) != 0 || dot(u, v) >= 0 || turn(a, b, c) >= 0 {
        return None;
    }
    let first = dot(sub(c, a), u);
    let low = dot(sub(d, a), u).max(0);
    let high = first.min(dot(u, u));
    if low >= high {
        return None;
    }
    let mid = int(low + high) / int(2);
    let p = lerp(&pt(a), &pt(b), &(&mid / int(dot(u, u))));
    let q = lerp(&pt(c), &pt(d), &((mid - int(first)) / int(dot(v, u))));
    Some(disk(p, q))
}

fn foot(l: &[V], k: usize, a: V, b: V) -> Option<Disk> {
    let p = l[k];
    let u = sub(b, a);
    let t = dot(sub(p, a), u);
    let n = [-u[1], u[0]];
    if t <= 0
        || t >= dot(u, u)
        || turn(a, b, p) >= 0
        || l.iter().any(|&v| v != p && dot(sub(v, p), n) >= 0)
    {
        return None;
    }
    Some(disk(
        pt(p),
        lerp(&pt(a), &pt(b), &(int(t) / int(dot(u, u)))),
    ))
}

pub fn detect(s: &Scene) -> BTreeMap<Key, Cue> {
    let mut out = BTreeMap::new();
    for (i, a) in s.cuts.iter().enumerate() {
        for (j, b) in s.cuts.iter().enumerate().skip(i + 1) {
            let mut add = |u, v, kind, ds: Vec<Disk>| {
                let clear = ds.iter().all(|d| empty(s, i, j, d));
                let key = [i, u, j, v];
                if clear || !out.contains_key(&key) {
                    out.insert(
                        key,
                        Cue {
                            kind,
                            clear,
                            disks: ds,
                        },
                    );
                }
            };
            for (u, (p, q)) in edges(a).enumerate() {
                for (v, (r, t)) in edges(b).enumerate() {
                    if let Some((pairs, ds)) = switches(a, b, u, v) {
                        for [x, y] in pairs {
                            add(x, y, "switch", ds.clone())
                        }
                    }
                    if let Some(d) = foot(a, u, r, t) {
                        for x in [u, (u + a.len() - 1) % a.len()] {
                            add(x, v, "foot", vec![d.clone()])
                        }
                    }
                    if let Some(d) = foot(b, v, p, q) {
                        for y in [v, (v + b.len() - 1) % b.len()] {
                            add(u, y, "foot", vec![d.clone()])
                        }
                    }
                    if let Some(d) = band(p, q, r, t) {
                        add(u, v, "band", vec![d]);
                    }
                }
            }
        }
    }
    out
}

// Exploratory second list, distinct from the disk hypothesis. For disjoint
// convex polygons a minimizer is a vertex against a closed side (take an
// end of a parallel overlap). Keep *all* source sides incident at a tie.
pub fn nearest(s: &Scene) -> std::collections::BTreeSet<Key> {
    let mut keys = std::collections::BTreeSet::new();
    for (i, p) in s.cuts.iter().enumerate() {
        for (j, q) in s.cuts.iter().enumerate().filter(|(j, _)| *j != i) {
            for (u, &x) in p.iter().enumerate() {
                for (v, (a, b)) in edges(q).enumerate() {
                    let d = sub(b, a);
                    let n = dot(d, d);
                    let t = dot(d, sub(x, a)).clamp(0, n);
                    // e/n = (a+t*d/n)-x. The endpoint tests are exactly
                    // the two support half-planes of this candidate gap.
                    let e: [i128; 2] =
                        std::array::from_fn(|k| i128::from(a[k] - x[k]) * n + i128::from(d[k]) * t);
                    let project = |w: V| (0..2).map(|k| e[k] * i128::from(w[k])).sum::<i128>();
                    if p.iter().any(|&y| project(sub(y, x)) > 0)
                        || q.iter().any(|&y| n * project(sub(y, a)) < t * project(d))
                    {
                        continue;
                    }
                    for k in [u, (u + p.len() - 1) % p.len()] {
                        keys.insert(if i < j { [i, k, j, v] } else { [j, v, i, k] });
                    }
                }
            }
        }
    }
    keys
}
