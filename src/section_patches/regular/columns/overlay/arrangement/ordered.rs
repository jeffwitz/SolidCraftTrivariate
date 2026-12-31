//! Ordered Boolean labels on both sides of each open support atom.
//! The timeline adapter supplies straight edges and rational minor circular arcs.
use super::*;
use crate::section_patches::solidcraft_columns::Feature;

mod placement;
pub use placement::Contact;

fn point(s: &Span, t: &Q) -> P {
    affine(&bezier::evaluate(&s.controls, t))
}
fn ends(s: &Span) -> [P; 2] {
    [affine(&s.controls[0]), affine(s.controls.last().unwrap())]
}
fn norm(v: &P) -> Q {
    planar::dot(v, v)
}
fn support(s: &Span) -> Result<(P, Q)> {
    let [a, b, c] = s.controls.as_slice() else {
        return Err("expected a rational quadratic arc".into());
    };
    let (p, r, q) = (affine(a), affine(b), affine(c));
    let u = planar::sub(&p, &r);
    let v = planar::sub(&q, &r);
    // Equal tangent lengths and the half-angle identity certify a circle.
    // The squared middle weight divided by the end weights equals
    // (len-dot)/(2*len). Positive weights and -len < dot < len select
    // the minor arc and strictly positive angular speed. A fitted
    // tangent can cross 90 degrees without changing this certificate.
    // Intersection tests use finite parameter intervals, never quadrants.
    let len = norm(&u);
    let dot = planar::dot(&u, &v);
    if len.is_zero()
        || len != norm(&v)
        || dot.abs() >= len
        || s.controls.iter().any(|h| !h[2].is_positive())
        || &b[2] * &b[2] * Q::from_integer(2.into()) * &len != &a[2] * &c[2] * (&len - &dot)
    {
        return Err("unsupported circular clock".into());
    }
    let factor = &len / (&len + dot);
    let center = [0, 1].map(|i| &r[i] + &factor * (&u[i] + &v[i]));
    let radius2 = norm(&planar::sub(&p, &center));
    Ok((center, radius2))
}
const UNRESOLVED: &str = "irrational event or coincident support";
fn roots(s: &Span, side: impl Fn(&P) -> Q) -> Result<Vec<Q>> {
    let d: Vec<_> = s
        .controls
        .iter()
        .map(|h| side(&affine(h)) * &h[2])
        .collect();
    if d.iter().all(Signed::is_positive) || d.iter().all(Signed::is_negative) {
        return Ok(vec![]);
    }
    let mut r = polynomial::rational_contacts(&d).ok_or(UNRESOLVED)?;
    r.retain(|t| !t.is_negative() && *t <= Q::one());
    Ok(r)
}
fn line_events(line: &Span, s: &Span) -> Result<Vec<[Q; 2]>> {
    let [a, b] = ends(line);
    let v = planar::sub(&b, &a);
    let den = norm(&v);
    if den.is_zero() {
        return Err("zero length edge".into());
    }
    let side = |p: &P| planar::orient(&a, &b, p);
    let project = |p: &P| planar::dot(&v, &planar::sub(p, &a)) / &den;
    let mut hits = vec![];
    if s.controls.len() == 2 && ends(s).iter().all(|p| side(p).is_zero()) {
        let [lo, hi] = ends(s).map(|p| project(&p));
        if lo == hi {
            return Err("collapsed overlap".into());
        }
        for u in [Q::zero(), Q::one(), lo.clone(), hi.clone()] {
            let t = (&u - &lo) / (&hi - &lo);
            if [t.clone(), u.clone()]
                .iter()
                .all(|x| !x.is_negative() && x <= &Q::one())
            {
                hits.push([u, t])
            }
        }
    } else {
        // A finite segment that misses the whole support circle has no event,
        // whatever the infinite line does. Both tests are exact.
        if s.controls.len() == 3 {
            let (c, r2) = support(s)?;
            let zero = Q::zero();
            let u = project(&c).max(zero).min(Q::one());
            let foot = [&a[0] + &v[0] * &u, &a[1] + &v[1] * &u];
            let d2 = |p: &P| norm(&planar::sub(p, &c));
            if (d2(&a) < r2 && d2(&b) < r2) || d2(&foot) > r2 {
                return Ok(hits);
            }
        }
        for t in roots(s, side)? {
            let u = project(&point(s, &t));
            if !u.is_negative() && u <= Q::one() {
                hits.push([u, t])
            }
        }
    }
    Ok(hits)
}
fn events(a: &Span, b: &Span) -> Result<Vec<[Q; 2]>> {
    if separated(a, b) {
        return Ok(vec![]);
    }
    if a.controls.len() == 2 {
        return line_events(a, b);
    }
    if b.controls.len() == 2 {
        return Ok(line_events(b, a)?
            .into_iter()
            .map(|[t, u]| [u, t])
            .collect());
    }
    let (p, r) = support(a)?;
    let (q, s) = support(b)?;
    if p == q && r == s {
        // Partially coincident arcs may have different clocks. They must
        // be split at the same endpoints before atom ownership can be shared.
        for (arc, other) in [(a, b), (b, a)] {
            let [u, v] = ends(arc);
            let d = planar::orient(&p, &u, &v).signum();
            for x in ends(other) {
                if planar::orient(&p, &u, &x).signum() == d
                    && planar::orient(&p, &x, &v).signum() == d
                {
                    return Err("partially coincident circular spans".into());
                }
            }
        }
    }
    if p == q {
        return Ok(vec![]);
    }
    let side = |x: &P| norm(&planar::sub(x, &p)) - &r - norm(&planar::sub(x, &q)) + &s;
    let mut out = vec![];
    let second = roots(b, side)?;
    for t in roots(a, side)? {
        for u in &second {
            if point(a, &t) == point(b, u) {
                out.push([t.clone(), u.clone()])
            }
        }
    }
    Ok(out)
}

struct Edge {
    span: Span,
    owners: BTreeMap<usize, bool>,
    pins: [Option<usize>; 2],
    source: (usize, usize),
    range: [Q; 2],
}
fn atoms(
    loops: &[Loop],
    groups: &[usize],
    mut plan: Option<&mut placement::Plan>,
) -> Result<Vec<Edge>> {
    let mut marks: Marks = loops
        .iter()
        .map(|l| vec![BTreeSet::from(unit()); l.spans.len()])
        .collect();
    for (i, l) in loops.iter().enumerate() {
        for (j, m) in loops.iter().enumerate().skip(i + 1) {
            for (a, x) in l.spans.iter().enumerate() {
                for (b, y) in m.spans.iter().enumerate() {
                    let contacts = match events(x, y) {
                        Ok(v) => v,
                        Err(e)
                            if e == UNRESOLVED
                                && x.controls.len() != y.controls.len()
                                && plan.is_some() =>
                        {
                            if groups[i] == groups[j] {
                                return Err("ambiguous sketch contact".into());
                            }
                            plan.as_deref_mut()
                                .unwrap()
                                .isolate(loops, (i, a), (j, b))?
                        }
                        Err(e)
                            if e == UNRESOLVED
                                && x.controls.len() == 3
                                && y.controls.len() == 3
                                && plan.is_some() =>
                        {
                            plan.as_deref_mut()
                                .unwrap()
                                .circles(loops, (i, a), (j, b))?
                        }
                        Err(e) => return Err(e),
                    };
                    for [u, v] in contacts {
                        if groups[i] == groups[j] {
                            return Err("intersecting regions within a single sketch".into());
                        }
                        for ((k, h), t) in [((i, a), u), ((j, b), v)] {
                            if !marks[k][h].insert(t.clone())
                                && plan.as_ref().is_some_and(|p| p.marked((k, h), &t))
                            {
                                return Err("unresolved multiple contact".into());
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some(p) = &mut plan {
        p.check_order(&marks)?;
    }
    let mut edges = BTreeMap::new();
    for (i, outline) in marks.into_iter().enumerate() {
        for (j, set) in outline.into_iter().enumerate() {
            let src = &loops[i].spans[j];
            for w in set.into_iter().collect::<Vec<_>>().windows(2) {
                let s = atom(src, &w[0], &w[1])?;
                let [a, b] = ends(&s);
                let mut key = [a.clone(), b];
                key.sort();
                let circle = if src.controls.len() > 2 {
                    Some(support(src)?)
                } else {
                    None
                };
                let edge = edges.entry((key, circle)).or_insert_with(|| Edge {
                    pins: [&w[0], &w[1]].map(|t| plan.as_ref().and_then(|p| p.pin((i, j), t))),
                    source: (i, j),
                    range: [w[0].clone(), w[1].clone()],
                    span: s,
                    owners: BTreeMap::new(),
                });
                if edge.owners.insert(i, a == ends(&edge.span)[0]).is_some() {
                    return Err("repeated contour atom".into());
                }
            }
        }
    }
    Ok(edges.into_values().collect())
}

fn bands(history: &[Feature], active: &[bool], levels: &[Q]) -> Vec<Band> {
    let mut out: Vec<Band> = vec![];
    for pair in levels.windows(2) {
        let occupied = history
            .iter()
            .zip(active)
            .rev()
            .find(|(f, on)| **on && f.z[0] <= pair[0] && pair[1] <= f.z[1])
            .is_some_and(|(f, _)| f.add);
        if !occupied {
            continue;
        }
        let caps = [0, 1].map(|i| {
            history
                .iter()
                .zip(active)
                .rev()
                .find(|(f, on)| **on && f.z[if f.add { i } else { 1 - i }] == pair[i])
                .map(|(f, _)| f.id.clone())
                .unwrap_or_default()
        });
        if let Some((z, c)) = out.last_mut() {
            if z[1] == pair[0] {
                z[1] = pair[1].clone();
                c[1] = caps[1].clone();
                continue;
            }
        }
        out.push(([pair[0].clone(), pair[1].clone()], caps));
    }
    out
}
// If incident material has identical height, a change of cap author alone
// need not create a geometric wall. Keep the union of possible authors.
// Work with whole band labels so unrelated elevations never alias.
fn continue_bands(walls: &mut Vec<(Edge, Vec<Band>, Vec<Band>)>) {
    let mut links = BTreeMap::<Band, BTreeSet<Band>>::new();
    for (_, left, right) in walls.iter() {
        for a in left {
            for b in right {
                if a.0 == b.0 && a.1 != b.1 {
                    links.entry(a.clone()).or_default().insert(b.clone());
                    links.entry(b.clone()).or_default().insert(a.clone());
                }
            }
        }
    }
    let mut labels = BTreeMap::new();
    while let Some(first) = links.keys().next().cloned() {
        let mut todo = vec![first];
        let mut component = vec![];
        while let Some(key) = todo.pop() {
            if let Some(adj) = links.remove(&key) {
                todo.extend(adj);
                component.push(key);
            }
        }
        let caps: [String; 2] = [0, 1].map(|i| {
            let ids = component
                .iter()
                .map(|b| b.1[i].clone())
                .collect::<BTreeSet<_>>();
            ids.into_iter().collect::<Vec<_>>().join(",")
        });
        for key in component {
            labels.insert(key, caps.clone());
        }
    }
    for (_, left, right) in walls.iter_mut() {
        for band in left.iter_mut().chain(right.iter_mut()) {
            if let Some(caps) = labels.get(band) {
                band.1 = caps.clone();
            }
        }
    }
    walls.retain(|(_, left, right)| left != right);
}

fn boundary(
    history: &[Feature],
    loops: &[Loop],
    ids: &[usize],
    coalesce: bool,
    contacts: Option<(Option<&Q>, &mut Vec<Contact>)>,
    mut forks: Option<&mut BTreeMap<Band, Span>>,
) -> Result<(Groups, BTreeSet<String>)> {
    let levels: Vec<_> = history
        .iter()
        .flat_map(|f| f.z.clone())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut groups = Groups::new();
    let mut shared = BTreeSet::new();
    let mut plan = contacts.as_ref().map(|_| placement::Plan::default());
    let edges = atoms(loops, ids, plan.as_mut())?;
    let mut retained = vec![];
    // Within a sketch, disjoint or nested loops delimit selectable
    // regions. The innermost containing loop owns the open point.
    let selected: Vec<_> = history
        .iter()
        .flat_map(|f| f.selected.iter().copied())
        .collect();
    let mut order = vec![];
    for (i, l) in loops.iter().enumerate() {
        let mut depth = 0;
        for (j, m) in loops.iter().enumerate() {
            if i != j && ids[i] == ids[j] && inside(m, &ends(&l.spans[0])[0])? {
                depth += 1
            }
        }
        order.push((depth, i));
    }
    order.sort();
    for edge in edges {
        let Edge { span, owners, .. } = &edge;
        let mid = point(span, &Q::new(1.into(), 2.into()));
        let mut sides = [vec![false; history.len()], vec![false; history.len()]];
        for &(_, i) in &order {
            let l = &loops[i];
            let membership = if let Some(&left) = owners.get(&i) {
                [left, !left]
            } else {
                [inside(l, &mid)?; 2]
            };
            for k in 0..2 {
                if membership[k] {
                    sides[k][ids[i]] = selected[i]
                }
            }
        }
        let [left, right] = sides.map(|s| bands(history, &s, &levels));
        if left == right {
            continue;
        }
        retained.push((edge, left, right));
    }
    if coalesce {
        continue_bands(&mut retained);
    }
    if let (Some(p), Some((cap2, out))) = (plan, contacts) {
        if coalesce {
            p.continue_hidden(loops, &mut retained)?;
        }
        placement::protect_joints(history, loops, &mut retained)?;
        *out = p.place(history, loops, &mut retained, cap2)?;
    }
    for (Edge { mut span, .. }, left, right) in retained {
        if !left.is_empty() && !right.is_empty() {
            shared.insert(span.entity_id.clone());
        }
        for (a, b) in [(&left, &right), (&right, &left)] {
            for band in a.iter().filter(|v| !b.contains(v)) {
                let at = affine(&span.controls[0]);
                if let Some(other) = groups
                    .entry(band.clone())
                    .or_default()
                    .insert(at, span.clone())
                {
                    let extra = forks
                        .as_deref_mut()
                        .ok_or("nonmanifold material continuation")?;
                    if extra.insert(band.clone(), other).is_some() {
                        return Err("multiple repeated stations in a material band".into());
                    }
                }
            }
            reverse(&mut span)
        }
    }
    Ok((groups, shared))
}

pub(in crate::section_patches::regular::columns) fn build<C: Coefficient + Copy>(
    history: Vec<Feature>,
    bounded_events: bool,
    reverse_clock: bool,
    coalesce: bool,
    contacts: Option<(Option<&Q>, &mut Vec<Contact>)>,
) -> Result<(LayeredSection<C>, Vec<TranslationCertificate>)> {
    let Prepared {
        skeleton,
        loops,
        ids,
        sources,
        certs,
    } = prepare_loops(&history, bounded_events, reverse_clock)?;
    let retry = contacts.is_some();
    let (regions, shared) = boundary(&history, &loops, &ids, coalesce, contacts, None)?;
    let mut columns = vec![];
    for (band, edges) in regions {
        columns.extend(cells(&skeleton, band, edges)?)
    }
    if columns.is_empty() {
        return Err("empty material".into());
    }
    Ok((
        assemble_columns(columns, shared, sources, false, true, retry)?,
        certs,
    ))
}

struct Prepared {
    skeleton: Sketch,
    loops: Vec<Loop>,
    ids: Vec<usize>,
    sources: Sources,
    certs: Vec<TranslationCertificate>,
}

fn prepare_loops(
    history: &[Feature],
    bounded_events: bool,
    reverse_clock: bool,
) -> Result<Prepared> {
    let stock = &history[0];
    let mut skeleton = Sketch {
        base_operation_id: stock.id.clone(),
        height: &stock.z[1] - &stock.z[0],
        outer: stock.loops[0].clone(),
        operations: vec![],
    };
    let mut ids = vec![];
    for (i, f) in history.iter().enumerate() {
        for outline in &f.loops {
            if !ids.is_empty() {
                skeleton.operations.push(Operation {
                    operation_id: f.id.clone(),
                    contour: outline.clone(),
                    add: f.add,
                    z: f.z.clone(),
                });
            }
            ids.push(i)
        }
    }
    let sources = prepare(&mut skeleton)?;
    let certs = if bounded_events {
        if history.iter().any(|f| f.loops.len() != 1) {
            return Err("bounded placement needs independent profiles".into());
        }
        bounded::relative(&mut skeleton)?
    } else {
        vec![]
    };
    let mut loops: Vec<_> = std::iter::once(skeleton.outer.clone())
        .chain(skeleton.operations.iter().map(|o| o.contour.clone()))
        .collect();
    for l in &mut loops {
        if !orientation(&skeleton, l)? {
            l.spans.reverse();
            for s in &mut l.spans {
                reverse(s)
            }
        }
        for s in &mut l.spans {
            s.controls = bezier::remove_common_factor(&s.controls);
            if s.controls.iter().any(|h| !h[2].is_positive()) {
                return Err("nonpositive primitive weight".into());
            }
            if s.controls.len() == 2 {
                if s.controls[0][2] != s.controls[1][2] {
                    return Err("non-affine segment".into());
                }
            } else {
                support(s)?;
                if reverse_clock {
                    let lambda = &s.controls[0][2] / &s.controls[2][2];
                    s.controls = crate::exact::speed::change_clock(&s.controls, &lambda);
                }
            }
        }
    }
    Ok(Prepared {
        skeleton,
        loops,
        ids,
        sources,
        certs,
    })
}

mod tangent;
pub(crate) use tangent::sketch_transition;
pub use tangent::{tangent_review, GuideContact, GuideSupport, TangentReview, TipChange};

fn relative() -> Q {
    Q::new(
        crate::tolerance::COLUMN_RELATIVE.numerator.into(),
        crate::tolerance::COLUMN_RELATIVE.denominator.into(),
    )
}
