//! Reconcile two radii without moving a shared endpoint. This is a profile
//! enclosure on the saved rays, not a bound for a later Boolean intersection.
use super::{Point, Result, Q};
use crate::{
    exact::{
        planar::{cross2, dot, sub},
        polynomial::{rational_sqrt, simplest_between, sqrt_enclosure},
    },
    tolerance::COLUMN_RELATIVE,
};
use num_traits::{One, Signed, Zero};

#[derive(Default)]
pub(super) struct Envelope {
    pub maximum: Option<Q>,
    pub by_arc: super::BTreeMap<String, Q>,
}

struct Arc<'a> {
    center: &'a Point,
    start: &'a Point,
    end: &'a Point,
    lower2: Q,
    upper2: Q,
}

struct Fit {
    center: Point,
    radius2: Q,
    offset2: Q,
    far: bool,
    near: bool,
}

impl Fit {
    /// Tighten the reported limit using the same two radial extrema. Keep
    /// outward rounding. Only simplify inside the already certified budget.
    fn report(&self, small: &Q, big: &Q, eps: &Q) -> Result<Q> {
        let root = |r: &Q| match rational_sqrt(r) {
            Some(x) => Ok((x.clone(), x)),
            None => sqrt_enclosure(r, 128),
        };
        let (min, ceiling) = root(small)?;
        let max = root(big)?.1;
        let mut delta = &max - &min;
        if self.far || self.near {
            let (lo, hi) = root(&self.radius2)?;
            let shift = root(&self.offset2)?.1;
            if self.far {
                delta = delta.max(hi + &shift - &min);
            }
            if self.near {
                delta = delta.max(max - lo + shift);
            }
        }
        let limit = min * eps;
        if delta > limit {
            // The exact squared test already proved the bound. The two
            // outward root intervals can overlap at the limiting value.
            return Ok(ceiling * eps);
        }
        let end = limit.min(&delta * (Q::one() + eps));
        simplest_between(delta, end)
    }
}

impl Arc<'_> {
    // For a major sweep the perpendicular feet can be interior extrema.
    // Moving a centre by d changes both its radius and its distance to the
    // old centre by at most d. Compute the remaining slack of the entire
    // projected circle in units of the smaller radius.
    fn major_slack(&self, chord2: &Q, s: &Q, small: &Q, big: &Q) -> Result<Q> {
        let span2 = chord2 / small;
        let (lo, hi) = sqrt_enclosure(&span2, 128)?;
        if lo.is_zero() {
            return Ok(Q::zero());
        }
        let two = Q::one() + Q::one();
        let delta = (big / small - Q::one()) / (&two * lo);
        let (r0, r1) = sqrt_enclosure(&(span2 * (Q::one() + s.pow(2)) / two.pow(2)), 128)?;
        let room = (r0 - sqrt_enclosure(&(&self.lower2 / small), 128)?.1)
            .min(sqrt_enclosure(&(&self.upper2 / small), 128)?.0 - r1);
        Ok((room - delta).max(Q::zero()) / hi)
    }

    // All possible centres lie on the perpendicular bisector. The signed
    // dimensionless parameter is cot(half the counterclockwise sweep).
    fn fit(&self, chord: &Point, s: &Q) -> Option<Fit> {
        let two = Q::one() + Q::one();
        let normal = [-&chord[1], chord[0].clone()];
        let c = [0, 1].map(|i| (&self.start[i] + &self.end[i] + &normal[i] * s) / &two);
        let a = sub(self.start, &c);
        let b = sub(self.end, &c);
        let h = sub(&c, self.center);
        let rr = dot(&a, &a);
        let hh = dot(&h, &h);
        // The polar angle around the recorded centre is strictly increasing.
        // This excludes a fold or a complementary sweep for very short chords.
        if hh >= rr {
            return None;
        }
        let major = cross2(&a, &b).is_negative();
        let included = |p: &Point| {
            let from = !cross2(&a, p).is_negative();
            let to = !cross2(p, &b).is_negative();
            if major {
                from || to
            } else {
                from && to
            }
        };
        // Distance extrema on the arc occur at the endpoints or in the
        // directions +/-h. Test R² + |h|² +/- 2R|h| with exact signs.
        let sum = &rr + &hh;
        let product = two.pow(2) * &rr * &hh;
        let far = included(&h);
        let near = included(&h.clone().map(|x| -x));
        let enough = |gap: Q| !gap.is_negative() && gap.pow(2) >= product;
        if far && !enough(&self.upper2 - &sum) {
            return None;
        }
        if near && !enough(&sum - &self.lower2) {
            return None;
        }
        Some(Fit {
            center: c,
            radius2: rr,
            offset2: hh,
            far,
            near,
        })
    }
}

impl Envelope {
    pub(super) fn reconcile(
        &mut self,
        id: &str,
        center: Point,
        a: &Point,
        b: &Point,
    ) -> Result<(Point, Q)> {
        self.enclose(id, center, a, b, None)
    }

    pub(super) fn tangent(
        &mut self,
        id: &str,
        center: Point,
        a: &Point,
        b: &Point,
        slope: &Q,
    ) -> Result<Option<Point>> {
        // A saved tangent also constrains the adjacent support. Its
        // direction can lose digits while both endpoint radii remain
        // identical. Require the same radial certificate in either case.
        Ok(self
            .enclose(id, center, a, b, Some(slope))
            .ok()
            .map(|(c, _)| c))
    }

    fn enclose(
        &mut self,
        id: &str,
        center: Point,
        a: &Point,
        b: &Point,
        required: Option<&Q>,
    ) -> Result<(Point, Q)> {
        let u = sub(a, &center);
        let v = sub(b, &center);
        let (x, y) = (dot(&u, &u), dot(&v, &v));
        if a == b || x.is_zero() || y.is_zero() {
            return Err("arc needs distinct endpoints at positive radii");
        }
        if x == y && required.is_none() {
            return Ok((center, Q::one()));
        }
        let (small, big) = if x < y { (x, y) } else { (y, x) };
        let eps = Q::new(
            COLUMN_RELATIVE.numerator.into(),
            COLUMN_RELATIVE.denominator.into(),
        );
        let limit = Q::one() + &eps;
        let upper2 = &small * limit.pow(2);
        if big > upper2 {
            return Err("arc radii differ by more than the local profile tolerance");
        }
        // Both nominal radii must be within eps * r_min of every point
        // reached along the same ray. Work in units of r_min.
        let ratio = sqrt_enclosure(&(&big / &small), 128)?.1.min(limit);
        let lower2 = &small * (ratio - &eps).pow(2);
        let chord = sub(b, a);
        let length2 = dot(&chord, &chord);
        let two = Q::one() + Q::one();
        let projected = &two * cross2(&u, &v) / &length2;
        // Prefer a small denominator in the radial slack. This helps the
        // homogeneous storage budget. Only the full arc test admits it.
        let arc = Arc {
            center: &center,
            start: a,
            end: b,
            lower2,
            upper2,
        };
        let slack = if projected.is_negative() {
            arc.major_slack(&length2, &projected, &small, &big)?
        } else {
            // On the minor sweep the chord projection remains between its
            // endpoints. The squared radial error beyond their range is
            // at most 2 * centre shift * sagitta, with sagitta <= half chord.
            (&arc.upper2 - &big).min(&small - &arc.lower2) * two / &length2
        };
        let proposal = |room: &Q| -> Result<Q> {
            let s = simplest_between(
                (projected.abs() - room).max(Q::zero()),
                projected.abs() + room,
            )?;
            Ok(if projected.is_negative() { -s } else { s })
        };
        // At the limiting radial difference the sufficient slack is zero.
        // An arc monotone in radial distance may still use a simple pole.
        // Try that proposal first, subject to the same exact extremum test.
        let broad = proposal(&slack.clone().max(&eps * &small / length2))?;
        let signed = proposal(&slack)?;
        let candidates = [&broad, &signed, &projected];
        let (fit, slope) = required
            .into_iter()
            .chain(candidates.into_iter().filter(|_| required.is_none()))
            .find_map(|s| arc.fit(&chord, s).map(|p| (p, s)))
            .ok_or("arc cannot certify the full sweep within the local profile tolerance")?;
        let maximum = fit.report(&small, &big, &eps)?;
        self.by_arc.insert(id.to_owned(), maximum.clone());
        self.maximum = Some(self.maximum.take().unwrap_or_default().max(maximum));
        // For an even number of spans the last half-angle tangent has
        // denominator p+q, while the preceding spans use q for |s|=p/q.
        // Cancel that denominator in the final weights. The endpoint and
        // the source interval are unchanged. Keep 1/2 < clock <= 1.
        let sum = Q::one() + slope.abs();
        Ok((fit.center, &sum / sum.ceil()))
    }
}
