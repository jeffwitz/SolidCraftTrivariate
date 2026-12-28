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

impl FloorRadius {
    pub(super) fn at(&self, e: &Edit, h: &H) -> Q {
        let mut value = rational(self.radius);
        for i in 0..2 {
            let a = e.frame.axes[i];
            value += rational(self.gradient[a]) * (&h[i] / &h[2] - rational(self.origin[a]));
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
    pub(super) fn factors(&self, e: &Edit, p: &Parent, side: Side) -> Vec<[Q; 2]> {
        self.rail(e, p, side)
            .iter()
            .map(|h| {
                let f = &h[2] * self.at(e, h) / &e.radius;
                [&h[2] - &f, f]
            })
            .collect()
    }
}

/// Normal sections are exact tangent quarter circles. This construction
/// does not claim a rolling sphere envelope. Work on one smooth paired loop.
pub fn round_floor_varying(
    body: &WideNurbsBody,
    floor: &str,
    operation: &str,
    law: FloorRadius,
) -> Result<WideNurbsBody> {
    let (seed, heights) = context(body, floor, operation, law.radius)?;
    require(
        rational(law.gradient[seed.frame.axes[2]]).is_zero(),
        "expected an in-plane radius gradient",
    )?;
    if law.gradient.iter().all(|g| g.numerator() == 0) {
        return round_floor(body, floor, operation, law.radius);
    }
    let sides = supports(body, &seed, &heights, floor)?;
    let mut max = q(0);
    for p in &body.parents {
        if let Some(&side) = sides.get(&p.id) {
            for h in law.rail(&seed, p, side) {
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
    d: usize,
    base: &[Point],
    full: &[Point],
    factors: &[[Q; 2]],
) -> Result<([usize; 3], Vec<Point>)> {
    require(
        (1..=2).contains(&d) && factors.len() == shape[axis] && (factors.len() - 1) % d == 0,
        "invalid radius product spans",
    )?;
    let product = |net: &[Point], slot: usize| {
        spline_tensor::map_axis(shape, net, axis, |line| {
            let mut result = Vec::new();
            for i in (0..line.len() - 1).step_by(d) {
                let factor = poly::bernstein_to_power(
                    &factors[i..=i + d]
                        .iter()
                        .map(|h| h[slot].clone())
                        .collect::<Vec<_>>(),
                );
                let mut span: Vec<Point> = vec![std::array::from_fn(|_| q(0)); 2 * d + 1];
                for j in 0..4 {
                    let v = poly::bernstein_to_power(
                        &line[i..=i + d]
                            .iter()
                            .map(|h| h[j].clone())
                            .collect::<Vec<_>>(),
                    );
                    let c = poly::power_to_bernstein(&poly::mul(&factor, &v), 2 * d)
                        .map_err(|_| SplineError::InvalidDegree)?;
                    for (h, w) in span.iter_mut().zip(c) {
                        h[j] = w;
                    }
                }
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
