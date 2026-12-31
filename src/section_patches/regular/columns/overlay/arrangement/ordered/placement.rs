//! A root is an isolating interval on each incident clock. Its midpoint
//! is only a key and an interior witness delimiter, never a geometric snap.
use super::*;
mod joint;

type Key = (usize, usize);
type Interval = [Q; 2];
type Wall = (Edge, Vec<Band>, Vec<Band>);
#[derive(Debug)]
pub struct Contact {
    pub line: String,
    pub arc: String,
    pub original_line: [P; 2],
    pub original_parameter: Interval,
    pub position: P,
    pub arc_parameter: Q,
    pub bound_mm2: Q,
    pub local_mm2: Q,
    pub split_plane: bool,
}

fn span(loops: &[Loop], (i, j): Key) -> &Span {
    &loops[i].spans[j]
}
fn mid([a, b]: &Interval) -> Q {
    (a + b) / Q::from_integer(2.into())
}
fn limits(mut x: Vec<Q>) -> Interval {
    x.sort();
    [x[0].clone(), x.pop().unwrap()]
}
fn intersect([lo, hi]: &Interval) -> Result<bool> {
    if hi < &Q::zero() || lo > &Q::one() {
        return Ok(false);
    }
    if lo <= &Q::zero() || hi >= &Q::one() {
        return Err("unresolved contact at endpoint".into());
    }
    Ok(true)
}
struct Crossing {
    line: Key,
    arc: Key,
    u: Interval,
    t: Interval,
}
#[derive(Default)]
pub(super) struct Plan {
    roots: Vec<Crossing>,
    single: BTreeSet<Key>,
    pins: BTreeMap<(Key, Q), usize>,
    windows: BTreeMap<usize, Interval>,
    hidden: BTreeMap<(Key, Q), Interval>,
    partners: BTreeMap<(Key, Q), (Key, Q)>,
}
impl Plan {
    pub(super) fn pin(&self, key: Key, t: &Q) -> Option<usize> {
        self.pins.get(&(key, t.clone())).copied()
    }

    pub(super) fn marked(&self, key: Key, t: &Q) -> bool {
        self.pin(key, t).is_some() || self.hidden.contains_key(&(key, t.clone()))
    }
    // The two roots on the radical line lie on opposite sides of the
    // centre line. Its sign pairs the clocks without any distance test.
    pub(super) fn circles(&mut self, loops: &[Loop], x: Key, y: Key) -> Result<Vec<[Q; 2]>> {
        let (p, r) = support(span(loops, x))?;
        let (q, s) = support(span(loops, y))?;
        let intervals = |key| -> Result<Vec<(bool, Interval)>> {
            let arc = span(loops, key);
            let d: Vec<_> = arc
                .controls
                .iter()
                .map(|h| {
                    let a = affine(h);
                    (distance(&a, &p) - &r - distance(&a, &q) + &s) * &h[2]
                })
                .collect();
            let mut out = vec![];
            for t in polynomial::irrational_intervals(&d, 128)? {
                if !intersect(&t)? {
                    continue;
                }
                let hull = bezier::restrict(&arc.controls, &t[0], &t[1])?;
                let [lo, hi] = limits(
                    hull.iter()
                        .map(|h| planar::orient(&p, &q, &affine(h)))
                        .collect(),
                );
                if !lo.is_positive() && !hi.is_negative() {
                    return Err("unresolved circular root pair".into());
                }
                out.push((lo.is_positive(), t));
            }
            Ok(out)
        };
        let mut hits = vec![];
        let second = intervals(y)?;
        for (sign, a) in intervals(x)? {
            for (_, b) in second.iter().filter(|(other, _)| *other == sign) {
                for (key, t) in [(x, &a), (y, b)] {
                    if self.hidden.insert((key, mid(t)), t.clone()).is_some() {
                        return Err("multiple circular incidence".into());
                    }
                }
                self.partners.insert((x, mid(&a)), (y, mid(b)));
                self.partners.insert((y, mid(b)), (x, mid(&a)));
                hits.push([mid(&a), mid(b)]);
            }
        }
        Ok(hits)
    }

    pub(super) fn isolate(&mut self, loops: &[Loop], x: Key, y: Key) -> Result<Vec<[Q; 2]>> {
        let flip = span(loops, x).controls.len() != 2;
        let (line, arc) = if flip { (y, x) } else { (x, y) };
        let [a, b] = ends(span(loops, line));
        let v = planar::sub(&b, &a);
        let s = span(loops, arc);
        let d: Vec<_> = s
            .controls
            .iter()
            .map(|h| planar::orient(&a, &b, &affine(h)) * &h[2])
            .collect();
        let mut hits = vec![];
        for t in polynomial::irrational_intervals(&d, 128)? {
            if !intersect(&t)? {
                continue;
            }
            // A linear functional on the positive rational arc lies
            // between its values on the restricted affine control hull.
            let net = bezier::restrict(&s.controls, &t[0], &t[1])?;
            let u = limits(
                net.iter()
                    .map(|h| planar::dot(&planar::sub(&affine(h), &a), &v) / norm(&v))
                    .collect(),
            );
            if !intersect(&u)? {
                continue;
            }
            let mut pair = [mid(&u), mid(&t)];
            for (key, value) in [line, arc].into_iter().zip(pair.clone()) {
                if self.pins.insert((key, value), self.roots.len()).is_some() {
                    return Err("multiple irrational incidence".into());
                }
            }
            // Remember both clocks, also for a straight/curved pair.
            // If either tool disappears *on both sides* of this crossing,
            // continue_hidden may then restore the other unbroken span.
            let a = (line, pair[0].clone());
            let b = (arc, pair[1].clone());
            self.partners.insert(a.clone(), b.clone());
            self.partners.insert(b, a);
            self.roots.push(Crossing { line, arc, u, t });
            if flip {
                pair.reverse()
            }
            hits.push(pair);
        }
        Ok(hits)
    }

    pub(super) fn check_order(&mut self, marks: &Marks) -> Result<()> {
        for (i, l) in marks.iter().enumerate() {
            for (j, m) in l.iter().enumerate() {
                if m.len() == 3 {
                    self.single.insert((i, j));
                }
                let mut last: Option<(Q, Q)> = None;
                for t in m {
                    let [lo, hi] = if let Some(bounds) = self.hidden.get(&((i, j), t.clone())) {
                        bounds
                    } else if let Some(k) = self.pin((i, j), t) {
                        let r = &self.roots[k];
                        if r.line == (i, j) {
                            &r.u
                        } else {
                            &r.t
                        }
                    } else {
                        &[t.clone(), t.clone()]
                    };
                    if let Some((prev, upper)) = last {
                        let witness = mid(&[prev.clone(), t.clone()]);
                        for (v, side) in [(&prev, 1), (t, 0)] {
                            if let Some(k) = self.pin((i, j), v) {
                                if self.roots[k].arc == (i, j) {
                                    self.windows.entry(k).or_insert_with(unit)[side] =
                                        witness.clone();
                                }
                            }
                        }
                        if upper >= witness || &witness >= lo {
                            return Err("unresolved root order or interior witness".into());
                        }
                    }
                    last = Some((t.clone(), hi.clone()));
                }
            }
        }
        Ok(())
    }
}

fn distance(a: &P, b: &P) -> Q {
    norm(&planar::sub(a, b))
}
fn segment_gap(p: &P, [a, b]: [P; 2]) -> Q {
    let v = planar::sub(&b, &a);
    let u = (planar::dot(&planar::sub(p, &a), &v) / norm(&v))
        .max(Q::zero())
        .min(Q::one());
    distance(p, &[&a[0] + &v[0] * &u, &a[1] + &v[1] * u])
}
impl Crossing {
    fn local(&self, loops: &[Loop]) -> Result<Q> {
        let [a, b] = ends(span(loops, self.line));
        let (center, r) = support(span(loops, self.arc))?;
        let p = point(span(loops, self.line), &mid(&self.u));
        let error = distance(&a, &b) * (&self.u[1] - &self.u[0]).pow(2);
        let mut size = r.clone().min(distance(&a, &b));
        for (i, l) in loops.iter().enumerate() {
            for (j, s) in l.spans.iter().enumerate() {
                if (i, j) == self.line {
                    continue;
                }
                let gap = if s.controls.len() == 2 {
                    segment_gap(&p, ends(s))
                } else {
                    let (c, r2) = support(s)?;
                    if c == center && r2 == r {
                        continue;
                    }
                    let d = distance(&p, &c);
                    // (d^0.5 + r)^2 <= 2(d+r^2).
                    (&d - &r2).pow(2) / ((&d + r2) * Q::from_integer(2.into()))
                };
                size = size.min(gap)
            }
        }
        let (lo, _) = polynomial::sqrt_enclosure(&size, 128)?;
        let (_, hi) = polynomial::sqrt_enclosure(&error, 128)?;
        if lo <= hi {
            return Err("unproved local clearance".into());
        }
        Ok((lo - hi).pow(2))
    }

    fn choose(&self, loops: &[Loop], cap2: Option<&Q>) -> Result<Contact> {
        let local = self.local(loops)?;
        let rel = relative();
        let mut limit = rel.pow(2) * &local;
        if let Some(maximum) = cap2 {
            limit = limit.min(maximum.clone());
        }
        let arc = span(loops, self.arc);
        let line = span(loops, self.line);
        let tip = self.t.clone().map(|t| point(arc, &t));
        // Chord length on the quadrant increases with angular separation.
        let mut interval = unit();
        for (i, x) in interval.iter_mut().enumerate() {
            let inside = crate::exact::projective::disk_test(&arc.controls, &tip[1 - i], &limit)?;
            let mut good = mid(&self.t);
            let mut bad = x.clone();
            for _ in 0..56 {
                let m = mid(&[good.clone(), bad.clone()]);
                if inside(&m) {
                    good = m
                } else {
                    bad = m
                }
            }
            *x = good;
        }
        let t = polynomial::simplest_between(interval[0].clone(), interval[1].clone())?;
        let p = point(arc, &t);
        let bound = tip.iter().map(|v| distance(v, &p)).max().unwrap();
        if bound > limit || t.is_zero() || t.is_one() {
            return Err("unproved displacement".into());
        }
        Ok(Contact {
            line: line.entity_id.clone(),
            arc: arc.entity_id.clone(),
            original_line: ends(line),
            original_parameter: self.u.clone(),
            position: p,
            arc_parameter: t,
            bound_mm2: bound,
            local_mm2: local,
            split_plane: false,
        })
    }
}

// Hull of a moving endpoint for the whole continuous trim, including
// the exact root. A straight side follows by convex interpolation.
struct Ray {
    p: P,
    hull: Vec<P>,
}
type Segment = [Ray; 2];
fn apart(a: &[P], b: &[P]) -> bool {
    // A separating axis can be the normal of any hull edge (also try
    // coordinate axes for point/point and degenerate segments).
    let axes = [[Q::one(), Q::zero()], [Q::zero(), Q::one()]];
    let all: Vec<_> = a.iter().chain(b).collect();
    axes.into_iter()
        .chain(all.iter().enumerate().flat_map(|(i, x)| {
            all[i + 1..].iter().map(move |y| {
                let [u, v] = planar::sub(x, y);
                [-v, u]
            })
        }))
        .any(|n| {
            let bounds = |s: &[P]| limits(s.iter().map(|p| planar::dot(p, &n)).collect());
            let ([x, y], [u, v]) = (bounds(a), bounds(b));
            y < u || v < x
        })
}
fn separate_lines(a: &Segment, b: &Segment) -> bool {
    for i in 0..2 {
        for j in 0..2 {
            if a[i].p != b[j].p {
                continue;
            }
            // Common point, disjoint open rays. Check a multi-affine
            // orientation or negative scalar product on the control hulls.
            let mut positive = true;
            let mut negative = true;
            let mut opposite = true;
            for x in &a[i].hull {
                for y in &a[1 - i].hull {
                    for z in &b[1 - j].hull {
                        let side = planar::orient(x, y, z);
                        positive &= side.is_positive();
                        negative &= side.is_negative();
                        for w in &a[i].hull {
                            opposite &=
                                planar::dot(&planar::sub(y, x), &planar::sub(z, w)).is_negative();
                        }
                    }
                }
            }
            return positive || negative || opposite;
        }
    }
    let cover = |s: &Segment| s.iter().flat_map(|r| r.hull.clone()).collect::<Vec<_>>();
    apart(&cover(a), &cover(b))
}
// A complete circle is a safe obstacle but a stationary profile
// arc may only use the other side of a common endpoint. Cover every
// possible trim by the positive-weight control hull of its source.
// At a shared fixed endpoint the open arc stays in the convex cone
// of the other poles. A strict separator of that cone and the whole
// swept segment establishes separation throughout the movement.
fn separate_arc(segment: &Segment, source: &Span) -> bool {
    let poles: Vec<_> = source.controls.iter().map(affine).collect();
    for (i, p) in poles.iter().enumerate() {
        if i != 0 && i + 1 != poles.len() {
            continue;
        }
        let Some(joint) = segment.iter().find(|r| r.p == *p) else {
            continue;
        };
        if !joint.hull.iter().all(|q| q == p)
            || segment.iter().any(|r| r.p == poles[poles.len() - 1 - i])
        {
            return false;
        }
        let fixed = Ray {
            p: p.clone(),
            hull: vec![p.clone()],
        };
        let far = Ray {
            p: poles[poles.len() - 1 - i].clone(),
            hull: poles
                .iter()
                .enumerate()
                .filter(|(k, _)| *k != i)
                .map(|(_, q)| q.clone())
                .collect(),
        };
        return separate_lines(segment, &[fixed, far]);
    }
    let cover: Vec<_> = segment.iter().flat_map(|r| r.hull.clone()).collect();
    apart(&cover, &poles)
}

// A pin on a moving trim stays on this same finite source arc.
// With opposite strict endpoint signs a quadratic line equation
// has just one root on the entire parameter interval. Thus the
// segment cannot meet any other part of the same arc, even when
// the second intersection with its supporting circle is nearby.
// Orientation is affine in each moving endpoint separately.
fn unique_trim(segment: &Segment, source: &Span) -> bool {
    let [a, b] = ends(source);
    let mut positive = true;
    let mut negative = true;
    for x in &segment[0].hull {
        for y in &segment[1].hull {
            let from = planar::orient(x, y, &a);
            let to = planar::orient(x, y, &b);
            positive &= from.is_positive() && to.is_negative();
            negative &= from.is_negative() && to.is_positive();
        }
    }
    positive || negative
}

fn separate_disk(s: &Segment, c: &P, r: &Q) -> bool {
    // A chord stays inside. An exterior ray at a shared endpoint
    // must point strictly out. Otherwise certify the entire swept hull.
    if s.iter()
        .all(|x| distance(&x.p, c) == *r || x.hull.iter().all(|p| distance(p, c) < *r))
    {
        return true;
    }
    for i in 0..2 {
        if distance(&s[i].p, c) == *r {
            return s[i].hull.iter().all(|x| {
                s[i].hull.iter().all(|y| {
                    s[1 - i]
                        .hull
                        .iter()
                        .all(|z| planar::dot(&planar::sub(x, c), &planar::sub(z, y)).is_positive())
                })
            });
        }
    }
    let hull: Vec<_> = s.iter().flat_map(|x| x.hull.iter()).collect();
    outside(&hull, c, r)
}

pub(super) fn outside(hull: &[&P], c: &P, r: &Q) -> bool {
    // Separate by the normal of a supporting line through one or two points.
    hull.iter().all(|x| distance(x, c) > *r)
        && hull.iter().any(|a| {
            hull.iter().any(|b| {
                let v = planar::sub(a, b);
                let n = if a == b {
                    planar::sub(a, c)
                } else {
                    [-&v[1], v[0].clone()]
                };
                let d = planar::dot(&n, &planar::sub(a, c));
                d.pow(2) > r * norm(&n)
                    && hull
                        .iter()
                        .all(|x| planar::dot(&n, &planar::sub(x, c)) >= d)
                    && d.is_positive()
            })
        })
}

impl Plan {
    fn sweep(
        &self,
        e: &Edge,
        loops: &[Loop],
        points: &BTreeMap<usize, Contact>,
    ) -> Result<Segment> {
        let mut rays = vec![];
        for (p, pin) in ends(&e.span).into_iter().zip(e.pins) {
            if let Some(k) = pin {
                let r = &self.roots[k];
                let t = &points[&k].arc_parameter;
                let (lo, hi) = (t.min(&r.t[0]), t.max(&r.t[1]));
                let h = bezier::restrict(&span(loops, r.arc).controls, lo, hi)?;
                let mut hull: Vec<_> = h.iter().map(affine).collect();
                let c = &points[&k];
                if c.original_parameter != r.u {
                    let [a, b] = &c.original_line;
                    hull.extend(c.original_parameter.iter().map(|u| planar::lerp(a, b, u)));
                }
                rays.push(Ray { p, hull });
            } else {
                rays.push(Ray {
                    p: p.clone(),
                    hull: vec![p],
                })
            }
        }
        Ok(rays.try_into().ok().unwrap())
    }

    fn certify(
        &self,
        history: &[Feature],
        loops: &[Loop],
        walls: &[Wall],
        points: &BTreeMap<usize, Contact>,
    ) -> Result<()> {
        let mut segments = vec![];
        let mut disks = BTreeMap::<_, BTreeSet<Key>>::new();
        for (e, _, _) in walls {
            if e.span.controls.len() == 2 {
                segments.push((e, self.sweep(e, loops, points)?))
            } else {
                disks
                    .entry(support(span(loops, e.source))?)
                    .or_default()
                    .insert(e.source);
            }
        }
        for (i, (e, s)) in segments.iter().enumerate() {
            if e.pins == [None, None] {
                continue;
            }
            if history.iter().any(|f| !f.enclosures.is_empty()) {
                let sweep: Vec<_> = s.iter().flat_map(|r| r.hull.iter().cloned()).collect();
                clear_except(history, std::iter::once(sweep.as_slice()), |arc, pad| {
                    if !e
                        .pins
                        .iter()
                        .flatten()
                        .any(|k| points[k].arc == arc.entity_id)
                    {
                        return Ok(false);
                    }
                    if !joint::exclusive(s, arc, pad) {
                        return Err("unproved crossing throughout the radial enclosure".into());
                    }
                    Ok(true)
                })?;
            }
            if !apart(&s[0].hull, &s[1].hull) {
                return Err("collapsed moving wall".into());
            }
            for (j, (_, t)) in segments.iter().enumerate() {
                if i != j && !separate_lines(s, t) {
                    return Err("unproved swept line separation".into());
                }
            }
            for ((c, r), curves) in &disks {
                if !separate_disk(s, c, r)
                    && !curves.iter().all(|&id| {
                        let source = span(loops, id);
                        if e.pins.iter().flatten().any(|&k| self.roots[k].arc == id) {
                            unique_trim(s, source)
                        } else {
                            separate_arc(s, source)
                        }
                    })
                {
                    return Err("unproved swept circle separation".into());
                }
            }
        }
        Ok(())
    }

    // An isolated irrational event is invisible when one support has
    // vanished and both one-sided labels continue across the other.
    // Restore the original rational restriction without storing the
    // isolation midpoint as a geometric vertex.
    pub(super) fn continue_hidden(&self, loops: &[Loop], walls: &mut Vec<Wall>) -> Result<()> {
        for ((key, t), (other, u)) in &self.partners {
            if walls
                .iter()
                .any(|(e, _, _)| e.source == *other && e.range.contains(u))
            {
                continue;
            }
            let Some(i) = walls
                .iter()
                .position(|(e, _, _)| e.source == *key && e.range[1] == *t)
            else {
                continue;
            };
            let Some(j) = walls
                .iter()
                .position(|(e, _, _)| e.source == *key && e.range[0] == *t)
            else {
                continue;
            };
            if walls[i].1 != walls[j].1
                || walls[i].2 != walls[j].2
                || walls[i].0.owners != walls[j].0.owners
            {
                continue;
            }
            let hi = walls[j].0.range[1].clone();
            let pin = walls[j].0.pins[1];
            let e = &mut walls[i].0;
            e.span = atom(span(loops, *key), &e.range[0], &hi)?;
            e.range[1] = hi;
            e.pins[1] = pin;
            walls.remove(j);
        }
        Ok(())
    }

    pub(super) fn place(
        self,
        history: &[Feature],
        loops: &[Loop],
        walls: &mut [Wall],
        cap2: Option<&Q>,
    ) -> Result<Vec<Contact>> {
        let mut active = BTreeMap::<usize, BTreeSet<Key>>::new();
        for (e, _, _) in walls.iter() {
            if e.range
                .iter()
                .any(|t| self.hidden.contains_key(&(e.source, t.clone())))
            {
                return Err("irrational event on retained circular boundary".into());
            }
            for k in e.pins.into_iter().flatten() {
                active.entry(k).or_default().insert(e.source);
            }
        }
        let mut points = BTreeMap::new();
        for (k, owners) in active {
            let r = &self.roots[k];
            if owners != BTreeSet::from([r.line, r.arc]) {
                return Err("unresolved one-sided vertex".into());
            }
            let c = self.place_contact(r, history, loops, cap2)?;
            let [lo, hi] = &self.windows[&k];
            if &c.arc_parameter <= lo || &c.arc_parameter >= hi {
                return Err("arc trim leaves its isolating window".into());
            }
            points.insert(k, c);
        }
        if points.is_empty() {
            return Ok(vec![]);
        }
        let mut planes: BTreeMap<Key, Vec<[P; 2]>> = BTreeMap::new();
        for (e, _, _) in walls.iter_mut() {
            let src = span(loops, e.source);
            if src.controls.len() == 2 {
                if e.pins != [None, None] {
                    // Line lineage follows the orthogonal projection of the
                    // new endpoint, never the temporary isolation key.
                    let [a, b] = ends(src);
                    let v = planar::sub(&b, &a);
                    let [l, h] = [0, 1].map(|i| {
                        e.pins[i]
                            .map(|k| {
                                planar::dot(&planar::sub(&points[&k].position, &a), &v) / norm(&v)
                            })
                            .unwrap_or_else(|| e.range[i].clone())
                    });
                    if l.is_negative() || h > Q::one() || l >= h {
                        return Err("reversed projected wall".into());
                    }
                    e.span = atom(src, &l, &h)?;
                }
                for (p, k) in e.span.controls.iter_mut().zip(e.pins) {
                    if let Some(k) = k {
                        let [x, y] = &points[&k].position;
                        *p = [x * &p[2], y * &p[2], p[2].clone()];
                        e.span.exact_line = false;
                    }
                }
                planes.entry(e.source).or_default().push(ends(&e.span));
            } else if e.pins != [None, None] {
                let [a, b] = [0, 1].map(|i| {
                    e.pins[i]
                        .map(|k| points[&k].arc_parameter.clone())
                        .unwrap_or_else(|| e.range[i].clone())
                });
                if a >= b {
                    return Err("reversed circular trim".into());
                }
                e.span = atom(src, &a, &b)?;
            }
        }
        for (k, c) in &mut points {
            let edges = &planes[&self.roots[*k].line];
            let [a, b] = &edges[0];
            c.split_plane = edges
                .iter()
                .flatten()
                .any(|x| !planar::orient(a, b, x).is_zero());
        }
        self.certify(history, loops, walls, &points)?;
        Ok(points.into_values().collect())
    }
}

pub(super) fn profile_hull(s: &Span, pad: Option<&Q>) -> Vec<P> {
    let Some(radius) = pad else {
        return s.controls.iter().map(affine).collect();
    };
    let mut cover = vec![];
    for h in &s.controls {
        let [x, y] = affine(h);
        for u in [&x - radius, &x + radius] {
            for v in [&y - radius, &y + radius] {
                cover.push([u.clone(), v]);
            }
        }
    }
    cover
}

// A rational arc with positive weights is contained in its control hull.
// Inflate that hull by a square covering the proven radial correction.
// A single separating axis per sweep and per arc proves there is no
// overlap between the two changes at any intermediate position.
pub(super) fn clear_enclosures<'a>(
    history: &[Feature],
    sweeps: impl Iterator<Item = &'a [P]>,
) -> Result<()> {
    clear_except(history, sweeps, |_, _| Ok(false))
}

fn clear_except<'a>(
    history: &[Feature],
    sweeps: impl Iterator<Item = &'a [P]>,
    incident: impl Fn(&Span, &Q) -> Result<bool>,
) -> Result<()> {
    let sweeps: Vec<_> = sweeps.collect();
    for f in history.iter().filter(|f| !f.enclosures.is_empty()) {
        for s in f.loops.iter().flat_map(|l| &l.spans) {
            let Some(radius) = f.enclosures.get(&s.entity_id) else {
                continue;
            };
            if incident(s, radius)? {
                continue;
            }
            let cover = profile_hull(s, Some(radius));
            if !sweeps.iter().all(|hull| apart(hull, &cover)) {
                return Err("unproved separation of a moved contact and enclosed arc".into());
            }
        }
    }
    Ok(())
}

// An irrational trim next to a saved joint must not rotate the straight
// tangent, even by less than the displacement tolerance. Leave one exact
// interval at that end. Only the other interval can follow the trim.
// Both inherit the source clock and material labels and go through the
// ordinary sweep test, including their common stationary endpoint.
pub(super) fn protect_joints(
    history: &[Feature],
    loops: &[Loop],
    walls: &mut Vec<Wall>,
) -> Result<()> {
    if !walls.iter().any(|(e, _, _)| e.pins != [None, None]) {
        return Ok(());
    }
    let mut guards = vec![];
    for (e, left, right) in walls.iter_mut() {
        let fixed = match e.pins {
            [None, Some(_)] => 0,
            [Some(_), None] => 1,
            _ => continue,
        };
        let src = span(loops, e.source);
        if src.controls.len() != 2 {
            continue;
        }
        let at = ends(&e.span)[fixed].clone();
        if !history.iter().any(|f| {
            f.joints
                .iter()
                .any(|j| j.at == at && j.curves.contains(&src.entity_id))
                || f.tangencies
                    .iter()
                    .any(|t| t.line == src.entity_id && ends(src).contains(&at))
        }) {
            continue;
        }
        let [a, b] = &e.range;
        let third = (b - a) / Q::from_integer(3.into());
        let cut = polynomial::simplest_between(a + &third, b - &third)?;
        let mut range = e.range.clone();
        range[1 - fixed] = cut.clone();
        let other = Edge {
            span: atom(src, &range[0], &range[1])?,
            owners: e.owners.clone(),
            pins: [None, None],
            source: e.source,
            range,
        };
        e.range[fixed] = cut;
        e.span = atom(src, &e.range[0], &e.range[1])?;
        guards.push((other, left.clone(), right.clone()));
    }
    walls.extend(guards);
    Ok(())
}
