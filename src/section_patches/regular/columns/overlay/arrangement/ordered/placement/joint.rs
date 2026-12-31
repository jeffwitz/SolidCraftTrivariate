//! Joint certificate for a transverse cut on a radially enclosed arc.
//! The existing profile bound is valid on every original ray. Enclose
//! all possible intersections with the actual finite line before moving
//! its endpoint to a short rational parameter on the fitted circle.
use super::*;

fn roots(line: &Span, arc: &Span, pad: &Q) -> Result<Interval> {
    let [a, b] = ends(line);
    let direction = planar::sub(&b, &a);
    let length2 = norm(&direction);
    if length2.is_zero() {
        return Err("zero length on enclosable trim".into());
    }
    let projection = |p: &P| planar::dot(&planar::sub(p, &a), &direction) / &length2;
    let (c, r2) = support(arc)?;
    let center = projection(&c);
    let offset2 = planar::orient(&a, &b, &c).pow(2) / &length2;
    let (lo, hi) = polynomial::sqrt_enclosure(&r2, 128)?;
    if lo <= *pad || (&lo - pad).pow(2) <= offset2 {
        return Err("unproved transversality through the radial enclosure".into());
    }
    let near = polynomial::sqrt_enclosure(&(((&lo - pad).pow(2) - &offset2) / &length2), 128)?.0;
    let far =
        polynomial::sqrt_enclosure(&(((hi + pad).pow(2) - offset2) / length2.clone()), 128)?.1;
    // The annulus contains the entire swept arc. The projected
    // enlarged control hull excludes the other circle intersection.
    let [min, max] = limits(
        profile_hull(arc, Some(pad))
            .iter()
            .map(projection)
            .collect(),
    );
    let mut hits = [
        [&center - &far, &center - &near],
        [&center + near, center + far],
    ]
    .into_iter()
    .filter(|[l, r]| r >= &min && l <= &max);
    let Some(interval) = hits.next() else {
        return Err("missing joint intersection".into());
    };
    if hits.next().is_some() || !intersect(&interval)? {
        return Err("unresolved second intersection on an enclosed arc".into());
    }
    Ok(interval)
}

impl Crossing {
    pub(super) fn joint(
        &self,
        loops: &[Loop],
        pad: &Q,
        profiles: &Q,
        cap2: Option<&Q>,
    ) -> Result<Contact> {
        let line = span(loops, self.line);
        let arc = span(loops, self.arc);
        let range = roots(line, arc, pad)?;
        if range[0] > self.u[0] || range[1] < self.u[1] {
            return Err("joint interval lost the nominal crossing".into());
        }
        let [a, b] = ends(line);
        let delta = (&range[1] - &self.u[0]).max(&self.u[1] - &range[0]);
        let drift = polynomial::sqrt_enclosure(&(delta.pow(2) * distance(&a, &b)), 128)?.1;
        // Distance to a set is 1-Lipschitz. Deduct both the drift
        // of the root and the largest change in other supports.
        let size = polynomial::sqrt_enclosure(&self.local(loops)?, 128)?.0 - &drift - profiles;
        let mut budget = &size * relative();
        if let Some(cap) = cap2 {
            budget = budget.min(polynomial::sqrt_enclosure(cap, 128)?.0);
        }
        if budget <= drift {
            return Err("moving an enclosed arc exceeds its local joint budget".into());
        }
        let mut c = self.choose(loops, Some(&(&budget - &drift).pow(2)))?;
        c.local_mm2 = size.pow(2);
        c.original_parameter = range;
        // Squared distance to a fixed point is convex on a segment.
        for u in &c.original_parameter {
            c.bound_mm2 = c
                .bound_mm2
                .max(distance(&c.position, &planar::lerp(&a, &b, u)));
        }
        if c.bound_mm2 > budget.pow(2) {
            return Err("unproved joint displacement".into());
        }
        Ok(c)
    }
}

/// A strict sign margin at the two ends of the arc gives exactly
/// one intersection with the supporting line for every possible
/// pair of endpoints of this moving segment. The oriented area is
/// separately affine and length is convex in either endpoint.
pub(super) fn exclusive(s: &Segment, arc: &Span, pad: &Q) -> bool {
    if !unique_trim(s, arc) {
        return false;
    }
    let delta2 = pad.pow(2);
    s[0].hull.iter().all(|a| {
        s[1].hull.iter().all(|b| {
            let need = &delta2 * distance(a, b);
            ends(arc)
                .iter()
                .all(|p| planar::orient(a, b, p).pow(2) > need)
        })
    })
}

impl Plan {
    pub(super) fn place_contact(
        &self,
        r: &Crossing,
        history: &[Feature],
        loops: &[Loop],
        cap2: Option<&Q>,
    ) -> Result<Contact> {
        let arc = span(loops, r.arc);
        let Some(pad) = history
            .iter()
            .find_map(|f| f.enclosures.get(&arc.entity_id))
        else {
            return r.choose(loops, cap2);
        };
        // The safety argument uses the two ends of the full authored
        // arc. More than one span with the same lineage would need a
        // certificate over the complete support and every crossing.
        let mut authored = history
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|l| &l.spans)
            .filter(|s| s.entity_id == arc.entity_id);
        let source = authored.next().ok_or("missing enclosed support")?;
        let [a, b] = ends(source);
        let [x, y] = ends(arc);
        if authored.next().is_some()
            || source.controls.len() != 3
            || arc.controls.len() != 3
            || support(source)? != support(arc)?
            || !((x == a && y == b) || (x == b && y == a))
        {
            return Err("joint bound needs one complete arc support".into());
        }
        if !self.single.contains(&r.line) || !self.single.contains(&r.arc) {
            return Err("moving an enclosed arc with other events".into());
        }
        let max = history
            .iter()
            .flat_map(|f| f.enclosures.values())
            .max()
            .unwrap_or(pad);
        r.joint(loops, pad, max, cap2)
    }
}
