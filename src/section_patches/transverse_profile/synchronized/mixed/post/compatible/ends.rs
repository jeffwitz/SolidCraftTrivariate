//! At a reentrant edge a height string can continue on one side of a
//! depth join and stop on the other. Express the free end in the basis
//! restricted from the longer string. No trace crosses the empty quadrant.
use super::*;

// The adjacent *algebraic* ordinates D,E are forced by the one-sided
// derivatives of A,B,F. Use them only in the cubic change of basis.
fn restrict(
    s: &mut Spline,
    f: usize,
    (a, b, high, order, t): (usize, usize, bool, usize, Q),
) -> Joint {
    let v = if high { t.clone() } else { Q::one() - &t };
    let k = (Q::one() - &v) / v;
    let d = s.controls.len();
    let next =
        std::array::from_fn(|i| &s.controls[f][i] + &k * (&s.controls[f][i] - &s.controls[b][i]));
    s.controls.push(next);
    let mut e = d;
    if order == 2 {
        e += 1;
        s.controls.push(std::array::from_fn(|i| {
            let [a, b, c, d] = [a, b, f, d].map(|j| &s.controls[j][i]);
            d + d - c + &k * &k * (c - b - b + a)
        }));
    }
    let site = if high { [a, b, d, e] } else { [e, d, b, a] };
    Joint { site, t, order }
}

pub(super) fn extend(
    s: &mut Spline,
    previous: &[usize],
    js: &mut BTreeMap<usize, Joint>,
) -> Result<()> {
    let mut groups: Vec<_> = (0..s.elements.len()).collect();
    for f in s.faces.iter().filter(|f| f.axis == 2) {
        let [a, b] = f.pair.map(|i| root(&mut groups, i));
        groups[b] = a;
    }
    let mut used = BTreeSet::new();
    let mut options = Options::new();
    let mut closed = BTreeSet::new();
    for f in s.faces.iter().filter(|f| f.axis == 1) {
        for (i, high) in [(f.pair[0], true), (f.pair[1], false)] {
            used.insert((i, high));
            for j in s.elements[i].face(1, high)? {
                closed.insert(s.rows[j][0].0);
            }
            if f.order > 0 {
                options
                    .entry((root(&mut groups, i), high))
                    .or_default()
                    .insert((f.order, f.left.clone()));
            }
        }
    }
    propagate(s, previous, &mut groups, &used, &mut options);
    let mut proposals = BTreeMap::<usize, BTreeSet<(usize, usize, bool, usize, Q)>>::new();
    for (i, e) in s
        .elements
        .iter()
        .enumerate()
        .filter(|(_, e)| e.kind == Kind::Hex)
    {
        for high in [false, true] {
            if used.contains(&(i, high)) {
                continue;
            }
            let Some(set) = options.get(&(root(&mut groups, i), high)) else {
                continue;
            };
            if set.len() != 1 {
                continue;
            }
            let (order, t) = set.first().unwrap();
            let d = STRIDE[1];
            for j in super::fibres::starts(e, d) {
                let [a, b, f] =
                    if high { [1, 2, 3] } else { [2, 1, 0] }.map(|k| s.rows[j + k * d][0].0);
                if !closed.contains(&f) {
                    proposals
                        .entry(f)
                        .or_default()
                        .insert((a, b, high, *order, t.clone()));
                }
            }
        }
    }
    for (f, set) in proposals {
        if set.len() == 1 {
            js.insert(f, restrict(s, f, set.into_iter().next().unwrap()));
        }
    }
    Ok(())
}

// A continuation of the same length across a simple midpoint knot has
// one more interval in the blossom. Match its restriction at the free
// end by an invertible, row-stochastic change of the extreme column.
// The end combination w*Q becomes w*(Q' + h*B)/(1+h).
pub(super) fn adjacent(p: &mut [H], rows: &mut [Row], js: &BTreeMap<usize, Joint>, real: usize) {
    for (&f, j) in js {
        let [a, b, _, e] = j.site;
        if j.order != 2 || (a < real && e < real) {
            continue;
        }
        let (q, h) = if a >= real {
            (a, j.t.clone())
        } else {
            (e, Q::one() - &j.t)
        };
        let k = Q::one() + &h;
        p[q] = std::array::from_fn(|i| &p[q][i] * &k - &h * &p[b][i]);
        if let Some((_, w)) = rows[f].iter().find(|(i, _)| *i == q) {
            let part = w * &h / &k;
            for (i, t) in &mut rows[f] {
                if *i == b {
                    *t += &part;
                }
                if *i == q {
                    *t /= &k;
                }
            }
        }
    }
}

// Carry a missing depth prescription only over an already smooth
// sweep join. A closed end blocks propagation. Local data take
// priority and a conflicting pool supplies no new restriction.
type Options = BTreeMap<(usize, bool), BTreeSet<(usize, Q)>>;
fn propagate(
    s: &Spline,
    previous: &[usize],
    groups: &mut [usize],
    used: &BTreeSet<(usize, bool)>,
    options: &mut Options,
) {
    for high in [false, true] {
        let mut link: Vec<_> = (0..s.elements.len()).collect();
        // Only original faces are zipped here. New fragments are on
        // the pinned sheet, whose two height ends are both occupied.
        for (f, old) in s.faces.iter().zip(previous) {
            if f.axis != 0 || *old == 0 || f.pair.iter().any(|&i| used.contains(&(i, high))) {
                continue;
            }
            let [a, b] = f.pair.map(|i| root(&mut link, root(groups, i)));
            link[b] = a;
        }
        let mut pool = BTreeMap::<usize, BTreeSet<(usize, Q)>>::new();
        for (&(i, h), set) in options.iter() {
            if high == h {
                pool.entry(root(&mut link, i))
                    .or_default()
                    .extend(set.iter().cloned());
            }
        }
        for i in 0..s.elements.len() {
            if root(groups, i) != i {
                continue;
            }
            if let Some(set) = pool.get(&root(&mut link, i)).filter(|set| set.len() == 1) {
                options.entry((i, high)).or_insert_with(|| set.clone());
            }
        }
    }
}
