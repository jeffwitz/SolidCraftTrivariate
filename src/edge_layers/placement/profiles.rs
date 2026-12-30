use super::*;

/// A station of the ruling. At a mitre, the second offset includes
/// the axial displacement from the other support.
struct Section {
    origin: Point3,
    a: Point3,
    b: Point3,
    start: Q,
    kind: Finish,
}

impl Section {
    /// The terminal design plane can comprise several coplanar quads.
    /// No arbitrary plane choice at an unresolved corner.
    fn at_end(
        &mut self,
        s: &Stock,
        labels: &Map<Face, Face>,
        e: Edge,
        v: usize,
    ) -> Result<Option<Point3>> {
        let faces = &s.topology.boundary[&e];
        let mut cap = None;
        for f in &s.topology.at[&v] {
            if faces.iter().any(|g| labels[g] == labels[f]) || s.tube(f).is_some() {
                continue;
            }
            let n = &s.normals[f];
            if cap.replace(n).is_some_and(|c| c != n) {
                return Err("ambiguous terminal plane");
            }
        }
        if let Some(n) = cap {
            if !dot(n, &self.a).is_zero() || !dot(n, &self.b).is_zero() {
                let t = difference(&s.view.points[e[1]], &s.view.points[e[0]]);
                self.trim(n, &t)?;
            }
        }
        Ok(cap.cloned())
    }

    /// Intersect both transverse offsets with the terminal plane along
    /// the ruling. Linearity trims the entire rational profile this way.
    /// The two transverse coordinates, including the radius, are unchanged.
    fn trim(&mut self, n: &Point3, axis: &Point3) -> Result<()> {
        let span = dot(n, axis);
        if span.is_zero() {
            return Err("terminal plane parallel to the ruling");
        }
        for d in [&mut self.a, &mut self.b] {
            let square = dot(d, d);
            *d = difference(d, &mul(axis, &(dot(n, d) / &span)));
            // Keep the circumscribed ball used to prove separation. Every
            // profile point is a convex combination of these offsets and 0.
            if dot(d, d) > fraction(3, 1) * square {
                return Err("oblique end exceeds the finish clearance bound");
            }
        }
        Ok(())
    }

    /// Polar form of the half-angle parameterisation. Its normal components
    /// after subtracting the centre are (1-t²,2t)/(1+t²), up to signs.
    fn polar(&self, t: &Q, u: &Q) -> H {
        let product = t * u;
        let (w, x, y) = match self.kind {
            Finish::Round => (
                Q::one() + &product,
                &product + &product,
                (Q::one() - t) * (Q::one() - u),
            ),
            Finish::Bevel => {
                let x = (t + u) * fraction(1, 2);
                (Q::one(), x.clone(), Q::one() - x)
            }
        };
        let p = add(
            &mul(&self.origin, &w),
            &add(&mul(&self.a, &x), &mul(&self.b, &y)),
        );
        let mut h = lift(&p);
        h[3] = w;
        h
    }

    fn tip(&self) -> Point3 {
        let h = self.polar(&self.start, &self.start);
        from_fn(|i| &h[i] / &h[3])
    }

    fn segment(&self, end: &Q) -> Result<Vec<H>> {
        let t = &self.start;
        let a = self.polar(t, t);
        let b = self.polar(end, end);
        if self.kind == Finish::Bevel {
            return Ok(vec![a, b]);
        }
        // Unit end weights are shared even when adjacent cells use
        // different profile intervals. This changes no geometric point.
        let (l, r) = (a[3].clone().recip(), b[3].clone().recip());
        bezier::multiply_linear(&[a, self.polar(t, end), b], &l, &r)
    }
}

/// Homogeneous depth and setback along the full contact in a local
/// normal plane. Both end weights are one for the adjacent straight rails.
pub(super) fn contact(kind: Finish, size: &Q) -> Result<Vec<H>> {
    let zero = Q::zero();
    Section {
        origin: from_fn(|_| Q::zero()),
        a: [size.clone(), zero.clone(), zero.clone()],
        b: [zero.clone(), size.clone(), zero],
        start: Q::zero(),
        kind,
    }
    .segment(&Q::one())
}

pub(super) struct Profiles {
    pub bounds: Map<Edge, Q>,
    pub denominator: i64,
    pub rebalanced: bool,
    pub vertices: Vec<Point3>,
    pub arcs: Map<(Edge, usize), Vec<H>>,
    pub angular: Map<Edge, support::Tube>,
    pub charts: Map<Face, cap::Chart>,
    pub strips: Map<Face, Vec<Edge>>,
}

impl Profiles {
    pub(super) fn new(
        s: &Stock,
        p: &Plan,
        ancestry: &Map<Edge, Edge>,
        specs: &Map<Edge, (Q, Finish)>,
    ) -> Result<Self> {
        let mut result = Self {
            bounds: Map::new(),
            denominator: 3,
            rebalanced: false,
            vertices: s.view.points.clone(),
            arcs: Map::new(),
            strips: Map::new(),
            charts: Map::new(),
            angular: s.angular()?,
        };
        let labels = s.topology.supports(&s.view.turns)?;
        let mut frame = Map::new();
        let active = cap::prepare(s, p, ancestry, specs, &mut result)?;
        for (&v, joint) in &p.joints {
            if active.iter().any(|e| e.contains(&v)) {
                if !matches!(joint, Joint::Corner | Joint::End { .. }) {
                    return Err("incomplete spherical rail");
                }
                continue;
            }
            let incident: Vec<_> = p.sites.iter().filter(|(e, _)| e.contains(&v)).collect();
            let spec = &specs[&ancestry[incident[0].0]];
            if incident.iter().any(|(k, _)| &specs[&ancestry[*k]] != spec) {
                return Err("unequal profile size or type at a joint");
            }
            let (first, sec) = result.station(s, &labels, ancestry, spec, &incident, v, *joint)?;
            result.vertices[v] = sec.tip();
            frame.insert(v, (first, sec));
        }
        for (&e, site) in &p.sites {
            if active.contains(&e) {
                continue;
            }
            if frame[&e[0]].0 != frame[&e[1]].0 {
                return Err("inconsistent chain orientation");
            }
            for &f in &s.topology.boundary[&e] {
                if site.land != Some(labels[&f]) {
                    let end = if labels[&f] == frame[&e[0]].0 {
                        Q::zero()
                    } else {
                        Q::one()
                    };
                    result.strip(s, f, e, e.map(|v| frame[&v].1.segment(&end)), ancestry[&e])?;
                }
            }
        }
        result.check(s)?;
        Ok(result)
    }

    fn supports(
        s: &Stock,
        labels: &Map<Face, Face>,
        incident: &[(&Edge, &Site)],
        v: usize,
        joint: Joint,
    ) -> Result<(Face, Face, Vec<Face>)> {
        let (&e, site) = incident[0];

        let faces = &s.topology.boundary[&e];
        let first = site
            .land
            .unwrap_or_else(|| labels[&faces[0]].min(labels[&faces[1]]));
        let mut other = Set::new();
        for &(&k, _) in incident {
            if s.view.turns[&e] != s.view.turns[&k] {
                return Err("mixed-turn mitre");
            }
            for f in &s.topology.boundary[&k] {
                if labels[f] != first {
                    other.insert(labels[f]);
                }
            }
        }
        if other.len() != if joint == Joint::Mitre { 2 } else { 1 } {
            return Err("incompatible joint supports");
        }
        let local = |support| {
            s.topology.at[&v]
                .iter()
                .find(|f| labels[*f] == support)
                .copied()
                .ok_or("missing joint support")
        };
        Ok((
            first,
            local(first)?,
            other.into_iter().map(local).collect::<Result<Vec<_>>>()?,
        ))
    }

    fn station(
        &mut self,
        s: &Stock,
        labels: &Map<Face, Face>,
        ancestry: &Map<Edge, Edge>,
        spec: &(Q, Finish),
        incident: &[(&Edge, &Site)],
        v: usize,
        joint: Joint,
    ) -> Result<(Face, Section)> {
        let (first, base, other) = Self::supports(s, labels, incident, v, joint)?;
        let (&e, site) = incident[0];
        let (r, kind) = spec;
        let n = metric::direction(s.outward(&base, v))?;
        let walls = other
            .iter()
            .map(|f| metric::direction(s.outward(f, v)))
            .collect::<Result<Vec<_>>>()?;
        if walls.iter().any(|b| !dot(&n, b).is_zero()) {
            return Err("profile requires perpendicular supports");
        }
        let m = match walls.as_slice() {
            [b] => b.clone(),
            [a, b] => metric::meet(a, b)?,
            _ => return Err("unresolved profile walls"),
        };
        let scale = if s.view.turns[&e] == Turn::Convex {
            -r
        } else {
            r.clone()
        };
        let start = if site.land.is_some() {
            Q::zero()
        } else {
            fraction(1, 2)
        };
        let mut sec = Section {
            origin: s.view.points[v].clone(),
            a: mul(&n, &scale),
            b: mul(&m, &scale),
            start,
            kind: *kind,
        };
        let cap = if matches!(joint, Joint::End { .. } | Joint::Runout { .. })
            && !self.angular.contains_key(&e)
        {
            sec.at_end(s, labels, e, v)?
        } else {
            None
        };
        let bounded = !dot(&n, &n).is_one() || walls.iter().any(|b| !dot(b, b).is_one());
        if bounded || walls.len() == 2 && !dot(&walls[0], &walls[1]).is_zero() {
            if incident.iter().any(|&(k, _)| self.angular.contains_key(k))
                || s.tube(&base).is_some()
                || other.iter().any(|f| s.tube(f).is_some())
            {
                return Err("offset frame needs straight planar supports");
            }
            let end = match joint {
                Joint::Mitre => walls[1].clone(),
                Joint::Through => cross(&n, &walls[0]),
                _ => cap.ok_or("bounded profile needs a planar end")?,
            };
            let limit = metric::certify(
                [&n, &walls[0], &end],
                &sec.a,
                &sec.b,
                &scale,
                joint == Joint::Mitre,
            )?;
            if bounded {
                for (&k, _) in incident {
                    self.bounds.insert(ancestry[&k], limit.clone());
                }
            }
        }
        Ok((first, sec))
    }

    fn strip(
        &mut self,
        s: &Stock,
        f: Face,
        e: Edge,
        ends: [Result<Vec<H>>; 2],
        source: Edge,
    ) -> Result<()> {
        let [a, b] = ends;
        let arcs = [a?, b?];
        let axis = difference(&s.view.points[e[1]], &s.view.points[e[0]]);
        for (u, v) in arcs[0].iter().zip(&arcs[1]) {
            // With a common positive denominator the transverse profile
            // is invariant along the strip. Positive axial Bernstein
            // coefficients certify strict ordering even at a mitre.
            let d = from_fn(|i| &v[i] - &u[i]);
            if let Some(b) = self.bounds.get(&source) {
                let t = dot(&d, &axis);
                let gap = fraction(2, 1) * b * &u[3];
                if &t * &t <= &gap * &gap * dot(&axis, &axis) {
                    return Err("profile bound does not separate both end stations");
                }
            }
            if u[3] != v[3]
                || !u[3].is_positive()
                || !dot(&d, &axis).is_positive()
                || cross(&axis, &d).iter().any(|x| !x.is_zero())
            {
                return Err("unordered or skew profile rulings");
            }
        }
        for (v, arc) in e.into_iter().zip(arcs) {
            let k = rim(s.topology.cycle[&f])
                .into_iter()
                .find(|k| *k != e && k.contains(&v))
                .unwrap();

            if self
                .arcs
                .insert((k, v), arc.clone())
                .is_some_and(|prev| prev != arc)
            {
                return Err("unequal profile traces at a shared rim");
            }
        }
        self.strips.entry(f).or_default().push(e);
        Ok(())
    }

    pub(super) fn check(&self, s: &Stock) -> Result<()> {
        for (&f, n) in &s.normals {
            if self.charts.contains_key(&f) {
                continue;
            }
            let sides = rim(s.topology.cycle[&f]);
            let tube = s.tube(&f);
            let on_support = |x: &Point3| {
                tube.map_or_else(
                    || dot(n, x) == dot(n, &s.view.points[f[0]]),
                    |t| t.contains(x),
                )
            };
            let level = dot(n, &s.view.points[f[0]]);
            for e in sides {
                for v in e {
                    let curved = self
                        .strips
                        .get(&f)
                        .is_some_and(|rails| rails.iter().any(|k| k.contains(&v)));
                    if let Some(arc) = self.arcs.get(&(e, v)) {
                        if curved && self.strips[&f].contains(&e) {
                            return Err("intersecting bands");
                        }
                        let h = arc.last().unwrap();
                        let pt = from_fn(|i| h[i].clone());
                        if !on_support(&pt)
                            || (!curved
                                && tube.is_none()
                                && arc
                                    .iter()
                                    .any(|p| dot(n, &from_fn(|i| p[i].clone())) != &level * &p[3]))
                        {
                            return Err("profile leaves adjacent support");
                        }
                    } else if !curved && !on_support(&self.vertices[v]) {
                        return Err("uncovered edge transition");
                    }
                }
            }
        }
        Ok(())
    }
}
