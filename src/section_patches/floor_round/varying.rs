//! An affine radius on the physical rail, not a linear interpolation of
//! radii on control points. The end sections of each span share a gauge.
use super::*;
use crate::exact::{polynomial as poly, spline::SplineError, spline_tensor};

/// Radius at an origin in model coordinates and its dimensionless gradient.
/// Only the in-plane gradient is admissible. All inputs are rational.
#[derive(Clone, Copy)]
pub struct FloorRadius {
    pub origin: [Ratio; 3],
    pub radius: Ratio,
    pub gradient: [Ratio; 3],
}

pub(super) struct Profile {
    pub field: FloorRadius,
    pub eased: bool,
    pub bounded: bool,
}

impl Profile {
    pub(super) fn at(&self, e: &Edit, h: &H) -> Q {
        let mut value = rational(self.field.radius);
        for i in 0..2 {
            let a = e.frame.axes[i];
            value +=
                rational(self.field.gradient[a]) * (&h[i] / &h[2] - rational(self.field.origin[a]));
        }
        value
    }
    fn rail(&self, e: &Edit, p: &Parent, side: Side) -> Vec<H> {
        let mut ids = side.indices(p, false);
        ids.sort_unstable();
        ids.into_iter()
            .map(|i| e.frame.xy(p.controls[i * p.shape[2]]))
            .collect()
    }
    // Cubic Hermite with zero endpoint slopes. Reversing the span reverses
    // these coefficients. Identical physical anchors share one radius.
    pub(super) fn hermite(&self, e: &Edit, a: &H, b: &H) -> [Q; 4] {
        let (u, v) = (self.at(e, a), self.at(e, b));
        [u.clone(), u, v.clone(), v]
    }

    pub(super) fn factors(&self, e: &Edit, p: &Parent, side: Side) -> (usize, Vec<[Q; 2]>) {
        let rail = self.rail(e, p, side);
        let d = p.degrees[1 - side.axis];
        if self.eased {
            let mut factors = Vec::new();
            for i in (0..rail.len() - 1).step_by(d) {
                let r = self.hermite(e, &rail[i], &rail[i + d]);
                factors.extend(r.into_iter().skip(usize::from(i > 0)).map(|r| {
                    let f = r / &e.radius;
                    [q(1) - &f, f]
                }));
            }
            return (3, factors);
        }
        (
            d,
            rail.iter()
                .map(|h| {
                    let f = &h[2] * self.at(e, h) / &e.radius;
                    [&h[2] - &f, f]
                })
                .collect(),
        )
    }
}

/// Sample the affine field only at source Bezier stations, with a
/// zero-slope Hermite law in each normalized span. This is a distinct
/// design choice. Changing the source stations can change the shape.
pub fn round_floor_eased(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
) -> Result<WideNurbsBody> {
    sweep(body, floor, operation, law, true, false)
}

/// Normal sections are exact tangent quarter circles. This construction
/// does not claim a rolling sphere envelope. Work on one smooth paired loop.
pub fn round_floor_varying(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
) -> Result<WideNurbsBody> {
    sweep(body, floor, operation, law, false, false)
}

fn sweep(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
    eased: bool,
    bounded: bool,
) -> Result<WideNurbsBody> {
    pose::oriented(body, law, |local, law| {
        axial_sweep(local, floor, operation, law, eased, bounded)
    })
}

fn axial_sweep(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
    eased: bool,
    bounded: bool,
) -> Result<WideNurbsBody> {
    let (seed, heights) = context(body, floor, operation, law.radius)?;
    require(
        rational(law.gradient[seed.frame.axes[2]]).is_zero(),
        "expected an in-plane radius gradient",
    )?;
    if !bounded && law.gradient.iter().all(|g| g.numerator() == 0) {
        return axial_floor(body, floor, operation, law.radius);
    }
    let sides = supports(body, &seed, &heights, floor)?;
    let aligned;
    let body = if eased {
        aligned = stations(body, &sides)?;
        &aligned
    } else {
        body
    };
    let law = Profile {
        field: law,
        eased,
        bounded,
    };
    let mut max = q(0);
    for p in &body.parents {
        if let Some(&side) = sides.get(&p.id) {
            let step = if eased { p.degrees[1 - side.axis] } else { 1 };
            for h in law.rail(&seed, p, side).into_iter().step_by(step) {
                let r = law.at(&seed, &h);
                require(r.is_positive(), "nonpositive radius bound on rail")?;
                max = max.max(r);
            }
        }
    }
    // A convex hull bound on each rational rail is sufficient for depth
    // and curvature. The maximum supplies a common knot, never a local size.
    let bound = stored_ratio(max).map_err(|_| "radius bound exceeds storage")?;
    let (e, _) = context(body, floor, operation, bound)?;
    if bounded || frame::needed(body, &sides) {
        return frame::sweep(body, floor, operation, e, &heights, &sides, Some(&law));
    }
    let corners = continuation(body, &e, &sides, &heights)?;
    paired(
        body,
        floor,
        operation,
        &e,
        &heights,
        &sides,
        &corners,
        Some(&law),
    )
}

// Both nets are affine in the reference size before projective scaling.
// For r=R/W and reference b the composed net is
// (W - R/b) P(0) + (R/b) P(b). Each scalar occurs in every coordinate,
// including the weight. Apply on the full transverse row, not just its edge.
pub(super) fn transport(
    shape: [usize; 3],
    axis: usize,
    [d, m]: [usize; 2],
    base: &[Point],
    full: &[Point],
    factors: &[[Q; 2]],
) -> Result<([usize; 3], Vec<Point>)> {
    require(
        (1..=2).contains(&d)
            && (shape[axis] - 1) % d == 0
            && factors.len() == 1 + (shape[axis] - 1) / d * m,
        "invalid radius product spans",
    )?;
    let product = |net: &[Point], slot: usize| {
        spline_tensor::map_axis(shape, net, axis, |line| {
            let mut result = Vec::new();
            for i in (0..line.len() - 1).step_by(d) {
                let j = i / d * m;
                let factor = poly::bernstein_to_power(
                    &factors[j..=j + m]
                        .iter()
                        .map(|h| h[slot].clone())
                        .collect::<Vec<_>>(),
                );
                let span =
                    crate::exact::bezier::multiply_polynomial(&line[i..=i + d], &factor, d + m)
                        .map_err(|_| SplineError::InvalidDegree)?;
                if i > 0 && result.pop().as_ref() != span.first() {
                    return Err(SplineError::InvalidKnots);
                }
                result.extend(span);
            }
            Ok(result)
        })
        .map_err(|_| "inconsistent radius product")
    };
    let (dims, mut out) = product(base, 0)?;
    let (_, term) = product(full, 1)?;
    for (a, b) in out.iter_mut().zip(term) {
        for j in 0..4 {
            a[j] += &b[j];
        }
    }
    Ok((dims, out))
}

// A station belongs to both sides of each positive-area contact.
// Pull the common partition back to each parent before sampling radii.
// Only the two selected rail rows participate. A transverse side shared
// with an unrelated parent does not propagate any new design station.
fn stations(body: &WideNurbsBody, sides: &Sides) -> Result<WideNurbsBody> {
    let parents: BTreeMap<_, _> = body.parents.iter().map(|p| (&p.id, p)).collect();
    let mut marks: BTreeMap<_, BTreeSet<Q>> = BTreeMap::new();
    for j in &body.interfaces {
        let (a, b) = (&j.first, &j.second);
        if ![a, b].iter().all(|r| {
            sides
                .get(&r.parent_id)
                .is_some_and(|s| s.axis == r.axis && s.upper == r.upper)
        }) {
            continue;
        }
        require(
            !j.orientation.swap,
            "unsupported mixed height and rail parameters",
        )?;
        let proof = j
            .compare(parents[&a.parent_id], parents[&b.parent_id])
            .map_err(|_| "invalid contact for radius stations")?;
        for knot in &proof.common_knots[0] {
            let t = rational(knot.parameter);
            for (r, flip) in [(a, false), (b, j.orientation.flip_first)] {
                let [lo, hi] = r.domain[0].map(rational);
                let u = if flip { q(1) - &t } else { t.clone() };
                let x = &lo + u * (hi - &lo);
                if x > q(0) && x < q(1) {
                    marks.entry(&r.parent_id).or_default().insert(x);
                }
            }
        }
    }
    let mut out = body.clone();
    for p in &mut out.parents {
        if let Some(set) = marks.get(&p.id) {
            let axis = 1 - sides[&p.id].axis;
            for x in set {
                let r = stored_ratio(x.clone()).map_err(|_| "radius station storage")?;
                *p = p
                    .insert_knot(axis, r, p.degrees[axis])
                    .map_err(|_| "radius station insertion failed")?;
            }
        }
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    Ok(out)
}

/// Explicitly permit a certified approximation of non-square rail
/// speeds. Each affected finish carries the method, domain and bound.
pub fn round_floor_eased_bounded(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
) -> Result<WideNurbsBody> {
    sweep(body, floor, operation, law, true, true)
}
