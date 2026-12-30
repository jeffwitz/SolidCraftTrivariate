use super::*;

/// Follow each exterior quad to the surviving side and to the side walls
/// swept by its rim. Every new patch inherits its source by incidence.
fn follow(s: &Stock, p: &Plan) -> Result<Map<Face, usize>> {
    let mut tags = Map::new();
    for (&f, &id) in &s.view.regions {
        if p.sheet.contains_key(&f) {
            tags.insert(f, id);
            continue;
        }
        let c = s.topology.owners[&f][0];
        let q = s.topology.cycle[&f];
        let image = q.map(|v| p.cells[c][s.view.cells[c].iter().position(|&w| w == v).unwrap()]);
        tags.insert(key(image), id);
        for i in 0..4 {
            let j = (i + 1) % 4;
            if q[i] != image[i] && q[j] != image[j] {
                let wall = key([q[i], q[j], image[i], image[j]]);
                tags.entry(wall).or_insert(id);
            }
        }
    }
    let m = Complex::build(&p.cells)?;
    tags.retain(|f, _| m.owners.get(f).is_some_and(|x| x.len() == 1));
    if tags.len() != m.owners.values().filter(|o| o.len() == 1).count() {
        return Err("missing layer rim identity");
    }
    Ok(tags)
}

fn direction(s: &Stock, p: &Plan, id: usize, v: usize) -> Result<Point3> {
    let mut offsets = Set::new();
    for (&f, &c) in &p.sheet {
        if !f.contains(&v) {
            continue;
        }
        if s.view.regions.contains_key(&f) {
            offsets.insert(mul(&s.outward(&f, v), &-Q::one()));
            continue;
        }
        let q = cycles(&s.view.cells[c])
            .into_iter()
            .find(|q| key(*q) == f)
            .unwrap();
        let k = q.iter().position(|&a| a == v).unwrap();
        let at = |i: usize| difference(&s.view.points[q[(i + k) % 4]], &s.view.points[v]);
        let n = cross(&at(1), &at(3));
        let len = dot(&n, &n);
        if len.is_zero() {
            return Err("flat sharp corner");
        }
        let scale = crate::exact::polynomial::rational_sqrt(&len).unwrap_or_else(|| {
            let longest = offset_scale(&s.view.points, q);
            let scaled = &len / (&longest * &longest);
            longest
                * crate::exact::polynomial::sqrt_enclosure(&scaled, 8)
                    .unwrap()
                    .1
        });
        offsets.insert(mul(&n, &-scale.recip()));
    }
    let mut d = offsets
        .into_iter()
        .fold(from_fn(|_| Q::zero()), |d, n| add(&d, &n));
    for f in s.topology.at.get(&v).into_iter().flatten() {
        let c = s.topology.owners[f][0];
        if !p.sheet.contains_key(f) && p.cells[c].contains(&id) {
            let n = &s.outward(f, v);
            d = difference(&d, &mul(n, &(dot(&d, n) / dot(n, n))));
        }
    }
    if dot(&d, &d).is_zero() {
        return Err("constrained inset has zero width");
    }
    Ok(d)
}

fn offset_scale(points: &[Point3], q: Face) -> Q {
    rim(q)
        .map(|[a, b]| {
            let d = difference(&points[a], &points[b]);
            dot(&d, &d)
        })
        .into_iter()
        .max()
        .unwrap()
}

pub(super) fn insert(s: Stock, p: Plan, r: &Q, ancestry: &mut Map<Edge, Edge>) -> Result<Stock> {
    let tags = follow(&s, &p)?;
    let x = place(&s, &p, r)?;
    // A provisional inset can be inverted. Keep each support's original
    // normal during placement, then certify on the finished spans.
    let mut planes = Map::new();
    for (&f, &j) in &s.view.regions {
        let n = &s.normals[&f];
        planes.insert(j, (n, dot(n, &s.view.points[f[0]])));
    }
    let mut normals = Map::new();
    for (&f, &j) in &tags {
        let (n, level) = &planes[&j];
        if let Some(t) = s.tubes.get(&j) {
            if f.iter().any(|&v| !t.contains(&x[v])) {
                return Err("inset leaves original cylinder");
            }
        } else if f.iter().any(|&v| dot(n, &x[v]) != *level) {
            return Err("inset leaves original plane");
        }
        normals.insert(f, (*n).clone());
    }
    let mut next = Stock {
        topology: Complex::build(&p.cells)?,
        normals,
        tubes: s.tubes.clone(),
        bows: Map::new(),
        view: SharpView {
            points: x,
            cells: p.cells,
            regions: tags,
            turns: Map::new(),
        },
    };
    // A chord across the offset can cut back through the curved wall.
    // Carry a circular rail to each coaxial image of its two ends.
    let copies: Map<_, _> = p.copies.iter().map(|(&w, &v)| (v, w)).collect();
    for (e, t) in s.angular()? {
        for k in [e, e.map(|v| copies.get(&v).copied().unwrap_or(v))] {
            if !next.topology.edge_cells.contains_key(&key(k)) {
                continue;
            }
            let [a, b] = k.map(|v| &next.view.points[v]);
            let (u, w) = (t.radial(a), t.radial(b));
            if t.projection(a) == t.projection(b)
                && dot(&u, &u) == dot(&w, &w)
                && e.into_iter().zip([u, w]).all(|(i, x)| {
                    let z = t.radial(&s.view.points[i]);
                    cross(&z, &x).iter().all(Zero::is_zero) && dot(&z, &x).is_positive()
                })
            {
                next.bows.insert(key(k), t.clone());
            }
        }
    }
    for (e, pair) in &next.topology.boundary {
        let a = &next.outward(&pair[0], e[0]);
        let b = &next.outward(&pair[1], e[0]);
        let turn = if a == b {
            Turn::Smooth
        } else {
            if !dot(a, b).is_zero() && pair.iter().any(|f| next.tube(f).is_some()) {
                return Err("non-orthogonal layer supports");
            }
            let q = next.topology.cycle[&pair[0]];
            let i = rim(q).iter().position(|edge| edge == e).unwrap();
            let t = difference(&next.view.points[q[(i + 1) % 4]], &next.view.points[q[i]]);
            // The two planes may meet at an oblique, unselected crease.
            // Their oriented triple product is independent of normal scale.
            let turn = dot(&cross(a, b), &t);
            if turn.is_zero() {
                return Err("degenerate layer turn");
            }
            if turn.is_positive() {
                Turn::Convex
            } else {
                Turn::Reentrant
            }
        };
        next.view.turns.insert(*e, turn);
    }
    *ancestry = inherit(&s, &next, &p.copies, ancestry)?;
    Ok(next)
}

/// A cut at a cap can subdivide another selected rail. Trace its image
/// through the copy map and both boundary identities, never by distance.
fn inherit(
    old: &Stock,
    new: &Stock,
    copies: &Map<usize, usize>,
    ancestry: &Map<Edge, Edge>,
) -> Result<Map<Edge, Edge>> {
    let labels = |s: &Stock, e: Edge| {
        let f = &s.topology.boundary[&e];
        key([s.view.regions[&f[0]], s.view.regions[&f[1]]])
    };
    let mut children = Map::new();
    for (&e, &source) in ancestry {
        let mut path = Map::<usize, Vec<usize>>::new();
        for (&k, &turn) in &new.view.turns {
            if turn != old.view.turns[&e]
                || !k.iter().all(|v| e.contains(copies.get(v).unwrap_or(v)))
                || labels(new, k) != labels(old, e)
            {
                continue;
            }
            path.entry(k[0]).or_default().push(k[1]);
            path.entry(k[1]).or_default().push(k[0]);
        }
        let mut v = e[0];
        let mut previous = None;
        while v != e[1] {
            let mut steps = path.remove(&v).unwrap_or_default();
            steps.retain(|w| Some(*w) != previous);
            if steps.len() != 1 || children.insert(key([v, steps[0]]), source).is_some() {
                return Err("unresolved crease lineage");
            }
            previous = Some(v);
            v = steps[0];
        }
        if path.len() != 1 || path[&v].len() != 1 {
            return Err("ambiguous crease lineage");
        }
    }
    Ok(children)
}

fn place(s: &Stock, p: &Plan, r: &Q) -> Result<Vec<Point3>> {
    let mut x = s.view.points.clone();
    let h = if p.sites.values().any(|a| a.land.is_some()) {
        r * fraction(3, 2)
    } else {
        r.clone()
    };
    let mut shifts = Map::new();
    for (&id, &v) in &p.copies {
        let d = direction(s, p, id, v)?;
        let mut step = h.clone();
        for e in s.topology.edge_cells.keys().filter(|e| e.contains(&v)) {
            let l = difference(&x[e[0]], &x[e[1]]);
            let proj = dot(&l, &d).abs();
            if !proj.is_zero() {
                step = step.min(fraction(2, 5) * dot(&l, &l) / proj);
            }
        }
        // An angular sheet has one radial displacement. Clipping it
        // locally to a short chord would put the next row inside the
        // contact arc. Allow the free interior controls to move instead.
        if s.topology
            .at
            .get(&v)
            .is_some_and(|fs| fs.iter().any(|f| s.tube(f).is_some()))
        {
            step = h.clone();
        }
        shifts.insert(v, (d, step));
    }
    // A different local clip at each end would turn a concentric copy
    // into a chord. Couple the step along each connected angular chain.
    let mut neighbours = Map::<usize, Vec<usize>>::new();
    for [a, b] in s.angular()?.into_keys() {
        if shifts.contains_key(&a) && shifts.contains_key(&b) {
            neighbours.entry(a).or_default().push(b);
            neighbours.entry(b).or_default().push(a);
        }
    }
    let mut seen = Set::new();
    for &seed in neighbours.keys() {
        if seen.contains(&seed) {
            continue;
        }
        let mut group = vec![];
        let mut todo = vec![seed];
        while let Some(v) = todo.pop() {
            if seen.insert(v) {
                todo.extend(&neighbours[&v]);
                group.push(v);
            }
        }
        let step = group.iter().map(|v| &shifts[v].1).min().unwrap().clone();
        for v in group {
            shifts.get_mut(&v).unwrap().1 = step.clone();
        }
    }
    for (&id, &v) in &p.copies {
        if id != x.len() {
            return Err("non-contiguous inset copies");
        }
        let (d, step) = &shifts[&v];
        x.push(add(&x[v], &mul(d, step)));
    }
    Ok(x)
}
