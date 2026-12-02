//! Exact planar frame and offset adapter for native curved collar spans.

use super::{Curve, CurvedBandRefusal};
use crate::{
    edge_ops::{
        curves::RationalBezierSpan,
        offset::{offset_planar_bezier, OffsetRefusal, OffsetRequest, OffsetSide},
        offset_approx::{approximate_planar_bezier, ApproximationRequest},
        RationalMeasure,
    },
    exact::{
        bezier::{evaluate, restrict, Q},
        vector::{cross3_q, dot3_q, encode_homogeneous_q},
    },
};
use num_traits::{One, Signed, ToPrimitive, Zero};

const MAX_OFFSET_DEPTH: usize = 20;

#[derive(Clone, Debug)]
pub(crate) struct NormalOffsetSpan {
    pub interval: [Q; 2],
    pub source: Curve,
    pub offset: Curve,
    pub back: Curve,
    pub error_bound: Q,
}

struct Frame {
    origin: [Q; 3],
    u: [Q; 3],
    v: [Q; 3],
    n: [Q; 3],
}

pub(crate) fn unit_direction(v: &[Q; 3]) -> Result<([Q; 3], Q), CurvedBandRefusal> {
    let squared = dot3_q(v, v);
    if squared.is_zero() {
        return Err(CurvedBandRefusal::DegenerateAxialDirection);
    }
    let numerator = squared
        .numer()
        .to_biguint()
        .ok_or(CurvedBandRefusal::ArithmeticOverflow)?;
    let denominator = squared
        .denom()
        .to_biguint()
        .ok_or(CurvedBandRefusal::ArithmeticOverflow)?;
    let (sn, sd) = (numerator.sqrt(), denominator.sqrt());
    if &sn * &sn != numerator || &sd * &sd != denominator {
        return Err(CurvedBandRefusal::IrrationalAxialLength);
    }
    let length = Q::new(sn.into(), sd.into());
    Ok((std::array::from_fn(|k| &v[k] / &length), length))
}

/// Offset in a rational orthonormal frame. An exact polynomial-square normal
/// is preferred; otherwise the existing certified approximation supplies its
/// original source subintervals and whole-span deviation bounds.
pub(crate) fn offset_span(
    curve: &Curve,
    back: &Curve,
    inward: &[Q; 3],
    size: &Q,
    deviation: &Q,
) -> Result<Vec<NormalOffsetSpan>, CurvedBandRefusal> {
    if size <= &Q::zero() || deviation <= &Q::zero() {
        return Err(CurvedBandRefusal::NonPositiveDistance);
    }
    if curve.len() < 2 || back.len() < 2 {
        return Err(CurvedBandRefusal::InvalidCurve);
    }
    let frame = frame(curve, inward)?;
    let planar = project(curve, &frame)?;
    let planar_back = project(back, &frame)?;
    let side = material_side(&planar, &planar_back)?;
    let controls =
        encode_homogeneous_q(&planar).map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
    let source = RationalBezierSpan {
        degree: controls.len() - 1,
        controls: controls.into_iter().map(|h| h.map(i128::from)).collect(),
    };
    let interval = [measure(&Q::zero())?, measure(&Q::one())?];
    let distance_mm = measure(size)?;
    let exact = offset_planar_bezier(OffsetRequest {
        source: source.clone(),
        interval,
        side,
        distance_mm,
    });
    let spans = match exact {
        Ok(result) => result
            .spans
            .into_iter()
            .map(|s| (s.interval, s.controls, Q::zero()))
            .collect::<Vec<_>>(),
        Err(OffsetRefusal::NormalLengthNotPolynomialSquare) => {
            approximate_planar_bezier(ApproximationRequest {
                source,
                interval,
                side,
                distance_mm,
                max_deviation_mm: measure(deviation)?,
                max_depth: MAX_OFFSET_DEPTH,
            })
            .map_err(CurvedBandRefusal::Approximation)?
            .spans
            .into_iter()
            .map(|s| (s.interval, s.controls, rational(s.error_bound_mm)))
            .collect()
        }
        Err(reason) => return Err(CurvedBandRefusal::Offset(reason)),
    };
    spans
        .into_iter()
        .map(|(domain, controls, error_bound)| {
            let interval = domain.map(rational);
            let source = restrict(curve, &interval[0], &interval[1])
                .map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
            let back = restrict(back, &interval[0], &interval[1])
                .map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
            let offset = controls.into_iter().map(|h| lift(h, &frame)).collect();
            Ok(NormalOffsetSpan {
                interval,
                source,
                offset,
                back,
                error_bound,
            })
        })
        .collect()
}

fn frame(curve: &Curve, inward: &[Q; 3]) -> Result<Frame, CurvedBandRefusal> {
    let n = unit_direction(inward)?.0;
    // Every span on this plane uses the same frame and rounding grid. A
    // per-span endpoint origin would make separately approximated joins
    // differ after lifting, even when both endpoint bounds are respected.
    let plane_height = dot3_q(&point(&curve[0])?, &n);
    let origin = std::array::from_fn(|k| &n[k] * &plane_height);
    // Rational Householder reflection of e_z into n. The exceptional identity
    // case is exact; every vector and norm below remains in the same field.
    let ez: [Q; 3] = [Q::zero(), Q::zero(), Q::one()];
    let delta: [Q; 3] = std::array::from_fn(|k| &ez[k] - &n[k]);
    let norm = dot3_q(&delta, &delta);
    let u = if norm.is_zero() {
        [Q::one(), Q::zero(), Q::zero()]
    } else {
        std::array::from_fn(|k| {
            let initial = if k == 0 { Q::one() } else { Q::zero() };
            initial - Q::from_integer(2.into()) * &delta[k] * &delta[0] / &norm
        })
    };
    let v = cross3_q(&n, &u);
    Ok(Frame { origin, u, v, n })
}

fn project(curve: &Curve, frame: &Frame) -> Result<Curve, CurvedBandRefusal> {
    curve
        .iter()
        .map(|h| {
            if h[3] <= Q::zero() {
                return Err(CurvedBandRefusal::NonPositiveWeight);
            }
            let relative = std::array::from_fn(|k| &h[k] - &frame.origin[k] * &h[3]);
            if !dot3_q(&relative, &frame.n).is_zero() {
                return Err(CurvedBandRefusal::NonPlanarCurve);
            }
            Ok([
                dot3_q(&relative, &frame.u),
                dot3_q(&relative, &frame.v),
                Q::zero(),
                h[3].clone(),
            ])
        })
        .collect()
}

fn material_side(curve: &Curve, back: &Curve) -> Result<OffsetSide, CurvedBandRefusal> {
    let zero = Q::zero();
    let c = point(&evaluate(curve, &zero))?;
    let d = point(&evaluate(back, &zero))?;
    let h = &curve[0];
    let next = &curve[1];
    let tangent: [Q; 2] = std::array::from_fn(|k| &next[k] * &h[3] - &h[k] * &next[3]);
    let signed = &tangent[0] * (&d[1] - &c[1]) - &tangent[1] * (&d[0] - &c[0]);
    if signed.is_zero() {
        Err(CurvedBandRefusal::DegenerateMaterialSide)
    } else if signed.is_positive() {
        Ok(OffsetSide::Left)
    } else {
        Ok(OffsetSide::Right)
    }
}

fn lift(h: [i64; 4], frame: &Frame) -> [Q; 4] {
    let h = h.map(|v| Q::from_integer(v.into()));
    std::array::from_fn(|k| {
        if k == 3 {
            h[3].clone()
        } else {
            &frame.origin[k] * &h[3] + &frame.u[k] * &h[0] + &frame.v[k] * &h[1]
        }
    })
}

fn point(h: &[Q; 4]) -> Result<[Q; 3], CurvedBandRefusal> {
    if h[3] <= Q::zero() {
        return Err(CurvedBandRefusal::NonPositiveWeight);
    }
    Ok(std::array::from_fn(|k| &h[k] / &h[3]))
}

fn measure(q: &Q) -> Result<RationalMeasure, CurvedBandRefusal> {
    Ok(RationalMeasure {
        numerator: q
            .numer()
            .to_i128()
            .ok_or(CurvedBandRefusal::ArithmeticOverflow)?,
        denominator: q
            .denom()
            .to_i128()
            .ok_or(CurvedBandRefusal::ArithmeticOverflow)?,
    })
}

fn rational(value: RationalMeasure) -> Q {
    Q::new(value.numerator.into(), value.denominator.into())
}
