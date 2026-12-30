use super::*;

pub(crate) fn allowance(scale: &Q) -> Q {
    (scale
        * Q::new(
            COLUMN_RELATIVE.numerator.into(),
            COLUMN_RELATIVE.denominator.into(),
        ))
    .min(Q::new(APPROX.numerator.into(), APPROX.denominator.into()))
}

type Range = [Q; 2];
fn positive(p: &poly::Polynomial) -> Result<()> {
    let a = poly::power_to_bernstein(p, p.len() - 1)?;
    poly::certify_strict_positive_bernstein(&a, 256, 12)
        .map(|_| ())
        .map_err(|_| "unproved radial margin")
}

pub(super) fn certify_arc(
    a: &poly::Polynomial,
    b: &poly::Polynomial,
    w: &poly::Polynomial,
    r: &Q,
    d: &Q,
) -> Result<bool> {
    let bound = allowance(d) * r / (r + d);
    let lo = r - &bound;
    let hi = r + &bound;
    let rho = poly::add(&poly::mul(a, a), &poly::mul(b, b));
    let den = poly::mul(w, w);
    positive(&poly::sub(&rho, &poly::scale(&den, &(&lo * &lo))))?;
    positive(&poly::sub(&poly::scale(&den, &(&hi * &hi)), &rho))?;
    let spin = poly::sub(
        &poly::mul(a, &poly::derivative(b)),
        &poly::mul(b, &poly::derivative(a)),
    );
    let forward = spin.first().is_some_and(|x| x.is_positive());
    positive(&poly::scale(&spin, &inward(!forward)))?;
    Ok(forward)
}

/// Dilation carries the profile defect with it. Bound the full norm
/// polynomial before moving any point. The signed angular derivative
/// and the cover of the two branches certify one trip around the axis.
fn radial(s: &Strip, chart: &Chart, c: &Point3, r: &Q, d: &Q, deg: usize) -> Result<()> {
    let l = 3 - s.depth;
    let x = chart.rows[0][0]
        .iter()
        .map(|u| u - &c[0])
        .collect::<Vec<_>>();
    let z = chart.rows[l][s.upper as usize]
        .iter()
        .map(|u| u - &c[l])
        .collect::<Vec<_>>();
    for start in (0..x.len() - 1).step_by(deg) {
        let a = poly::bernstein_to_power(&x[start..=start + deg]);
        let b = poly::bernstein_to_power(&z[start..=start + deg]);
        let forward = certify_arc(&a, &b, &vec![Q::one()], r, d)?;
        if forward != s.upper {
            return Err("reversed wall trace");
        }
    }
    for (u, v) in x.iter().zip(z) {
        if u.abs() > *r
            || (v.clone() * inward(s.upper)).is_negative()
            || (u.abs() == *r && !v.is_zero())
        {
            return Err("unmatched radial pole");
        }
    }
    Ok(())
}

impl Grid {
    fn plane(&self, n: &Point3, point: &Point3) -> Result<(usize, bool)> {
        for k in 1..=2 {
            for top in [false, true] {
                if &mul(&self.frame[k], &inward(!top)) == n
                    && point[k] == self.limits[k][top as usize]
                {
                    return Ok((k, top));
                }
            }
        }
        Err("witness outside the named transverse stock support")
    }
    pub(super) fn resolve(&mut self, seed: &Seed, treatment: &Treatment) -> Result<()> {
        let mut faces = seed.faces.each_ref();
        if !matches!(faces[0].1, NamedSupport::Plane(_)) {
            faces.swap(0, 1)
        }
        let [(entry, NamedSupport::Plane(n)), (wall, second)] = faces else {
            return Err("missing planar entry support");
        };
        let p = self.frame.each_ref().map(|e| dot(e, &seed.point));
        let (k, front) = self.plane(n, &p)?;
        if let NamedSupport::Plane(next) = second {
            let (j, _) = self.plane(next, &p)?;
            if j < k {
                // Both support orders must induce the same depth direction.
                let rev = Seed {
                    point: seed.point.clone(),
                    faces: [
                        (wall.clone(), NamedSupport::Plane(next.clone())),
                        (entry.clone(), NamedSupport::Plane(n.clone())),
                    ],
                };
                return self.resolve(&rev, treatment);
            }
        }
        let l = 3 - k;
        if self.guards.insert((k, front), true) == Some(false) {
            return Err("intersecting guard depths");
        }
        let motion = match second {
            NamedSupport::Plane(normal) => {
                let (axis, t) = self.plane(normal, &p)?;
                if axis != l
                    || p[0] < self.limits[0][0]
                    || p[0] > self.limits[0][1]
                    || self.guards.insert((l, t), false) == Some(true)
                {
                    return Err("incompatible side limits");
                }
                Motion::Slide(t)
            }
            NamedSupport::Cylinder(Some(tool)) => {
                let center = self.frame.each_ref().map(|e| dot(e, &tool.center));
                let radius = tool.radius.clone();
                let delta = |i: usize| &p[i] - &center[i];
                if radius <= treatment.d
                    || dot(&support::unit(tool.axis.clone())?, &self.frame[k]).abs() != Q::one()
                    || delta(0) * delta(0) + delta(l) * delta(l) != &radius * &radius
                    || &center[0] - &radius <= self.limits[0][0]
                    || &center[0] + &radius >= self.limits[0][1]
                {
                    return Err("unverified circular margin or witness");
                }
                Motion::Radial { center, radius }
            }
            _ => return Err("unavailable margin normal"),
        };
        let side = match &motion {
            Motion::Slide(u) => Some(*u),
            Motion::Radial { .. } => None,
        };
        let slot = (k, front, side);
        if self.jobs.contains_key(&slot)
            || self
                .jobs
                .keys()
                .any(|&(a, _, s)| a == k && s.is_some() != side.is_some())
        {
            return Err("repeated or intersecting guard walls");
        }
        self.jobs.insert(
            slot,
            Job {
                treatment: treatment.clone(),
                front,
                entry: entry.clone(),
                wall: wall.clone(),
                motion,
            },
        );
        Ok(())
    }
    pub(super) fn supports(&self, source: &WideNurbsBody, charts: &[Chart]) -> Result<Vec<Strip>> {
        let mut sides = Map::new();
        for (i, s) in source.boundary_regions.iter().enumerate() {
            let a = &s.region;
            if a.domain != [unit(); 2] || sides.insert((&a.parent_id, a.axis, a.upper), i).is_some()
            {
                return Err("unresolved split support");
            }
        }
        let mut out = vec![];
        for (&slot, job) in &self.jobs {
            let k = slot.0;
            let l = 3 - k;
            let mut cover: Map<bool, Vec<Range>> = Map::new();
            for (p, (parent, grid)) in source.parents.iter().zip(charts).enumerate() {
                if grid.rows[k][job.front as usize]
                    .iter()
                    .any(|q| q != &self.limits[k][job.front as usize])
                {
                    continue;
                }
                let named = |axis, side, op: &String| {
                    sides.get(&(&parent.id, axis, side)).copied().filter(|&id| {
                        source.boundary_regions[id]
                            .lineage
                            .field("operation_id")
                            .and_then(|v| v.text())
                            == Ok(op.as_str())
                    })
                };
                named(k, job.front, &job.entry).ok_or("entry owner differs across margin")?;
                let x = &grid.rows[0][0];
                for upper in [false, true] {
                    let Some(region) = named(l, upper, &job.wall) else {
                        continue;
                    };
                    let strip = Strip {
                        slot,
                        parent: p,
                        depth: k,
                        upper,
                        region,
                    };
                    match &job.motion {
                        Motion::Slide(t) => {
                            if *t != upper
                                || grid.rows[l][upper as usize]
                                    .iter()
                                    .any(|v| v != &self.limits[l][upper as usize])
                            {
                                continue;
                            }
                        }
                        Motion::Radial { center, radius } => radial(
                            &strip,
                            grid,
                            center,
                            radius,
                            &job.treatment.d,
                            parent.degrees[0],
                        )?,
                    }
                    cover
                        .entry(upper)
                        .or_default()
                        .push([x[0].clone(), x.last().unwrap().clone()]);
                    out.push(strip)
                }
            }
            let expect = match &job.motion {
                Motion::Slide(u) => vec![(*u, self.limits[0].clone())],
                Motion::Radial { center, radius } => [false, true]
                    .map(|u| (u, [&center[0] - radius, &center[0] + radius]))
                    .to_vec(),
            };
            for (side, [mut start, end]) in expect {
                let spans = cover.get_mut(&side).ok_or("missing margin branch")?;
                spans.sort();
                for [a, b] in spans.iter() {
                    if *a != start {
                        return Err("discontinuous margin");
                    }
                    start = b.clone();
                }
                if start != end {
                    return Err("truncated margin");
                }
            }
        }
        Ok(out)
    }
}
