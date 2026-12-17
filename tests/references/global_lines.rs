//! Check the final extraction, independently of the layout selector.
use super::*;
use std::time::Instant;

fn supports(s: &Spline) -> (usize, usize) {
    let mut sets = vec![BTreeSet::new(); s.controls.len()];
    let mut neighbours = vec![vec![]; s.elements.len()];
    for f in &s.faces {
        let [a, b] = f.pair;
        neighbours[a].push(b);
        neighbours[b].push(a);
    }
    for (i, e) in s.elements.iter().enumerate() {
        for row in &s.rows[e.first..e.first + e.len()] {
            assert!(row.iter().all(|(_, w)| *w > q(0)));
            assert_eq!(row.iter().map(|(_, w)| w).sum::<Q>(), q(1));
            for (j, _) in row {
                sets[*j].insert(i);
            }
        }
    }
    let mut sizes = vec![];
    for mut set in sets {
        sizes.push(set.len());
        let mut stack = vec![set.pop_first().unwrap()];
        while let Some(i) = stack.pop() {
            stack.extend(neighbours[i].iter().copied().filter(|j| set.remove(j)));
        }
        assert!(set.is_empty());
    }
    sizes.sort_unstable();
    (sizes[sizes.len() / 2], *sizes.last().unwrap())
}

use solidcraft_trivariate::section_patches::mixed_sweep::post::{Element, GlobalNet, Layout};

// Independent binomial formula for every control on a half-interval,
// including all simplex rows in both orientations.
fn halves(a: &Element, p: &[H], b_el: &Element, r: &[H]) {
    let [l, h] = &a.window[0];
    let mid = (l + h) / q(2);
    let mut high = &b_el.window[0][0] != l;
    assert_eq!(
        b_el.window[0],
        if high {
            [mid, h.clone()]
        } else {
            [l.clone(), mid]
        }
    );
    high ^= a.kind == Kind::Prism { right: true };
    let mut offset = 0;
    for x in 0..4 {
        let n = if a.kind == Kind::Hex { 3 } else { x };
        for j in 0..=n {
            let degree = if high { n - j } else { j };
            for z in 0..4 {
                let target = std::array::from_fn(|c| {
                    (0..=degree)
                        .map(|k| {
                            let src = if high { j + k } else { k };
                            &p[offset + src * 4 + z][c] * b(degree, k, &(q(1) / q(2)))
                        })
                        .sum::<Q>()
                });
                assert_eq!(r[offset + 4 * j + z], target);
            }
        }
        offset += 4 * (n + 1);
    }
}

fn partition(old: &Spline, g: &GlobalNet, frame: &PocketFrame) {
    let s = &g.spline;
    let mut hits = vec![0; old.elements.len()];
    for (i, &j) in g.element_sources.iter().enumerate() {
        let a = &old.elements[j];
        let b = &s.elements[i];
        assert_eq!(
            (a.parent, a.kind, &a.window[1]),
            (b.parent, b.kind, &b.window[1])
        );
        if a.window == b.window {
            assert_eq!(i, j);
            hits[j] += 2;
            compare_element(a, b, old, s, frame);
        } else {
            hits[j] += 1;
            assert_eq!(i == j, b.window[0][0] == a.window[0][0]);
            halves(a, &old.bernstein(a), b, &s.bernstein(b));
        }
    }
    assert!(hits.iter().all(|v| *v == 2));
    let mut orders = vec![None; old.faces.len()];
    for (f, source) in s.faces.iter().zip(&g.face_sources) {
        let [i, j] = f.pair.map(|k| g.element_sources[k]);
        if let Some(k) = *source {
            let item = &old.faces[k];
            assert_eq!((item.pair, item.axis), ([i, j], f.axis));
            orders[k] = Some(f.order.min(orders[k].unwrap_or(2)));
        } else {
            assert_eq!((i, f.axis), (j, 1));
            if old.elements[i].kind == Kind::Hex {
                assert_eq!(f.order, 2);
            }
        }
    }
    assert_eq!(
        orders.into_iter().map(Option::unwrap).collect::<Vec<_>>(),
        g.original_orders
    );
}

fn census(p: &Plan, name: Option<usize>) -> ([[usize; 3]; 2], bool) {
    let old = p.compatible(4096).unwrap();
    let t = Instant::now();
    let g = p.global(4096).unwrap();
    let dt = t.elapsed();
    let s = &g.spline;
    let sizes = supports(s);
    check_columns(s);
    assert!(s.controls.iter().all(|h| h[3] > q(0)));
    partition(
        &p.prepare(4096).unwrap().extract().unwrap(),
        &g,
        p.sweep_frame(),
    );
    let a = counts(&old);
    let b = g.counts();
    let same = g.layout == Layout::Compatible;
    if same {
        assert_eq!(old.rows, s.rows);
        assert_eq!(old.controls, s.controls);
    }
    for (f, &order) in old.faces.iter().zip(&g.original_orders) {
        let [a, b] = f.pair.map(|i| old.elements[i].parent);
        if a != b {
            assert!(order >= f.order);
        }
    }
    assert!(s.controls.len() <= old.controls.len());
    if let Some(key) = name {
        let mut axis = [[0; 3]; 3];
        let mut gains = [[0; 3]; 3];
        let mut added = [0; 3];
        for (f, source) in s.faces.iter().zip(&g.face_sources) {
            if source.is_none() {
                added[f.order] += 1;
            }
        }
        for (f, &order) in old.faces.iter().zip(&g.original_orders) {
            let [i, j] = f.pair;
            let [x, y] = f.pair.map(|e| old.elements[e].parent);
            if x != y {
                axis[f.axis][order] += 1;
                gains[f.order][order] += 1;
            }
            if f.order != order {
                println!("F {key} {} {x} {y} {i} {j} {} {order}", f.axis, f.order);
            }
        }
        eprintln!("net {key} {:?} {a:?} -> {b:?} axis {axis:?} transitions {gains:?} controls {} -> {} support {sizes:?} added {added:?} time {dt:?}",g.layout,old.controls.len(),s.controls.len());
        if key == 0 {
            eprintln!(
                "sweep audit before {:?} after (all fragments) {:?}",
                audit(&old),
                audit(s)
            );
            assert!(
                b[0] < 228 && b[2] >= 479 && s.controls.len() * 100 <= 6535 * 105 && sizes.1 <= 64
            );
        }
    }
    assert!(b[0] <= a[0] && b[2] >= a[2]);
    assert!(matches!(
        p.global(p.cells.len() - 1),
        Err("post_cell_budget")
    ));
    ([a, b], same)
}

#[test]
fn histories() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let req = request(doc.field("side").unwrap().clone(), -25, 40);
    for (name, round) in [Some(q(2)), None].into_iter().enumerate() {
        let p = plan(doc.field("base").unwrap(), &req, round).unwrap();
        census(&p, Some(name));
    }
}

#[test]
fn circles() {
    for turn in [false, true] {
        let (base, req, _) = fixture(1, 2, turn, 31, true);
        census(&plan(&base, &req, None).unwrap(), Some(2 + turn as usize));
    }
}

fn batch(mut seed: u32, n: i64, held: bool) {
    let mut total = [[0; 3]; 2];
    let mut same = 0;
    for i in 0..n {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let shift = if held { 29 - 7 * i } else { i * 3 - 41 };
        let (base, req, _) = fixture(seed, scale, i % 2 == 0, shift, false);
        for radius in [None, Some(q(scale))] {
            let (counts, unchanged) = census(&plan(&base, &req, radius).unwrap(), None);
            for j in 0..2 {
                for k in 0..3 {
                    total[j][k] += counts[j][k];
                }
            }
            same += usize::from(unchanged);
        }
    }
    eprintln!(
        "global {} bodies, held={held} {total:?} unchanged={same}",
        2 * n
    );
}

#[test]
#[ignore = "T3 global"]
fn development() {
    batch(0x9322_d107, 50, false);
}

#[test]
#[ignore = "global holdout"]
fn reserved() {
    batch(0x159e63ad, 10, true);
}
// Sweep creases: a single nonparallel Cartesian corner jet refutes
// proportionality. A positive verdict checks the entire homogeneous net.
type Vector = [Q; 3];
fn delta(a: &H, b: &H) -> Vector {
    std::array::from_fn(|i| &a[i] * &b[3] - &b[i] * &a[3])
}
fn cross(a: &Vector, b: &Vector) -> Vector {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &a[j] * &b[k] - &a[k] * &b[j]
    })
}

fn physical(a: &[H], b: &[H], open: [[bool; 2]; 2]) -> usize {
    let mut mismatch = false;
    for k in [0, 3, 12, 15] {
        let l = delta(&a[48 + k], &a[32 + k]);
        let r = delta(&b[16 + k], &b[k]);
        let n = cross(&l, &r);
        if n.iter().all(Q::is_zero) {
            continue;
        }
        mismatch = true;
        // Toggle the low bit of the tangential cubic coordinate.
        // This takes 0 to 1 and 3 to 2, the adjacent tangent handle.
        for (dir, tangent) in [(0, 1), (1, 4)] {
            if open[dir][k / [4, 1][dir] % 4 / 3] {
                let v = delta(&b[k ^ tangent], &b[k]);
                if !(0..3).map(|d| &v[d] * &n[d]).sum::<Q>().is_zero() {
                    return 0;
                }
            }
        }
    }
    if mismatch {
        return 1;
    }
    let mut scale = None;
    for k in 0..16 {
        for j in 0..4 {
            let l = &a[48 + k][j] - &a[32 + k][j];
            let r = &b[16 + k][j] - &b[k][j];
            if l.is_zero() && r.is_zero() {
                continue;
            }
            if &l * &r <= q(0) {
                return 3;
            }
            let t = l / r;
            if scale.as_ref().is_some_and(|s| *s != t) {
                return 3;
            }
            scale = Some(t);
        }
    }
    if scale.is_some() {
        2
    } else {
        3
    }
}

fn audit(s: &Spline) -> [usize; 5] {
    let mut occupied = BTreeSet::new();
    let mut out = [0; 5];
    for f in &s.faces {
        for (k, i) in f.pair.iter().enumerate() {
            occupied.insert((*i, f.axis, 1 - k));
        }
    }
    let nets: Vec<_> = s.elements.iter().map(|e| s.bernstein(e)).collect();
    for f in &s.faces {
        if f.axis != 0 || f.order != 0 {
            continue;
        }
        let [i, j] = f.pair;
        let [a, b] = f.pair.map(|x| &s.elements[x]);
        if a.parent == b.parent {
            continue;
        }
        if a.kind != Kind::Hex || b.kind != Kind::Hex {
            out[4] += 1;
            continue;
        }
        let open = std::array::from_fn(|d| {
            std::array::from_fn(|k| [i, j].iter().all(|l| !occupied.contains(&(*l, d + 1, k))))
        });
        out[physical(&nets[i], &nets[j], open)] += 1;
    }
    out
}

#[test]
fn no_extra_knots() {
    let (base, req, _) = fixture(1, 2, false, 31, true);
    let p = plan(&base, &req, None).unwrap();
    let reference = p.compatible(4096).unwrap();
    let limit = reference.elements.len();
    let g = p.global(limit).unwrap();
    assert_eq!(g.spline.elements.len(), limit);
    assert_ne!(g.layout, Layout::Midpoint);
    assert!(g.face_sources.iter().all(Option::is_some));
    let a = counts(&reference);
    let b = g.counts();
    assert!(b[0] <= a[0] && b[2] >= a[2]);
    check_columns(&g.spline);
    supports(&g.spline);
    partition(
        &p.prepare(limit).unwrap().extract().unwrap(),
        &g,
        p.sweep_frame(),
    );
}

// Diamond pairs can terminate with adjacent prisms and no interior box.
// Force the variable-speed branch on additional curved inputs as well.
#[test]
#[ignore = "T3 curved bridge admission"]
fn curved_bridges() {
    let mut seed = 0x739c58d1_u32;
    let jobs = (0..50)
        .map(|i| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (i, seed)
        })
        .collect::<Vec<_>>();
    std::thread::scope(|scope| {
        for batch in jobs.chunks(10) {
            scope.spawn(move || {
                for &(i, seed) in batch {
                    let scale = 1 + i % 3;
                    let (base, req, _) = fixture(seed, scale, i % 2 == 0, i * 5 - 127, true);
                    let r = (i % 3 != 0).then(|| q(scale));
                    let p = plan(&base, &req, r).unwrap();
                    let (_, same) = census(&p, None);
                    assert!(!same, "unexercised bridge {i} seed {seed}");
                }
            });
        }
    });
}

#[test]
#[ignore = "supplementary global holdout"]
fn reserved_supplement() {
    batch(0xc543bf02, 10, true);
    let mut seed = 0xc543bf02_u32;
    let mut same = 0;
    let mut totals = [[0; 3]; 2];
    for i in 0..10 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let (base, req, _) = fixture(seed, scale, i % 2 == 0, 29 - 7 * i, true);
        for radius in [None, Some(q(scale))] {
            let (counts, unchanged) = census(&plan(&base, &req, radius).unwrap(), None);
            for (row, values) in totals.iter_mut().zip(counts) {
                for (entry, n) in row.iter_mut().zip(values) {
                    *entry += n;
                }
            }
            same += usize::from(unchanged);
        }
    }
    eprintln!("supplementary circular pairs {totals:?} unchanged={same}");
}

#[path = "sketch_rails.rs"]
mod rails;
