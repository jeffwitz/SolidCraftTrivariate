use super::{geometry::SourceFold, *};
use crate::{
    exact::{bezier, planar, spline_tensor::index},
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileKind, ProfileOperation, RationalLength, TangentSegment, Vector2,
    },
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};

fn length(value: &Q) -> Result<RationalLength> {
    Ok(RationalLength::new(
        value
            .numer()
            .to_i128()
            .ok_or(FoldEditError::CoefficientOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(FoldEditError::CoefficientOverflow)?,
    ))
}

fn integer_direction(point: &[Q; 2]) -> Result<Vector2> {
    let denominator = point[0].denom().lcm(point[1].denom());
    let coordinates = point
        .each_ref()
        .map(|x| x.numer() * (&denominator / x.denom()));
    let common = coordinates[0].gcd(&coordinates[1]);
    let values = coordinates.map(|x| {
        (x / &common)
            .to_i128()
            .ok_or(FoldEditError::CoefficientOverflow)
    });
    Ok(Vector2 {
        x: values[0].clone()?,
        y: values[1].clone()?,
    })
}

fn metric_profile(source: &SourceFold, operation: EdgeOperation) -> Result<LocalEdgeProfile> {
    let operation = match operation {
        EdgeOperation::Fillet { radius_mm: r } => ProfileOperation::Fillet {
            radius: RationalLength::new(r.numerator, r.denominator),
        },
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } => ProfileOperation::Chamfer {
            distance_first: RationalLength::new(a.numerator, a.denominator),
            distance_second: RationalLength::new(b.numerator, b.denominator),
        },
    };
    let rails = [0, 2].map(|i| source.project(&source.outer[i]));
    let segment = |i: usize, name: &str| -> Result<TangentSegment> {
        Ok(TangentSegment {
            name: name.into(),
            corner: Point2 { x: 0, y: 0 },
            direction: integer_direction(&rails[i])?,
            extent: Some(length(&source.extents[i])?),
        })
    };
    Ok(construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: segment(0, "first")?,
        second: segment(1, "second")?,
        operation,
        material: if planar::cross2(&rails[0], &rails[1]) > Q::zero() {
            MaterialOrientation::LeftOfFirstRail
        } else {
            MaterialOrientation::RightOfFirstRail
        },
    })?)
}

fn projected(h: &[Q; 3]) -> [Q; 2] {
    [&h[0] / &h[2], &h[1] / &h[2]]
}

/// A positive-weight rational quadratic on a straight rail is monotone when
/// its projected middle pole lies strictly between its endpoint poles.
fn tail_monotone(tail: &[[Q; 3]]) -> bool {
    if tail.iter().any(|h| h[2] <= Q::zero()) {
        return false;
    }
    let p: Vec<_> = tail.iter().map(projected).collect();
    p[0] != p[1] && p[1] != p[2] && planar::on_segment(&p[0], &p[2], &p[1])
}

struct BoundaryProfile {
    composite: Vec<[Q; 4]>,
    contacts: [Point3; 2],
    contact_knots: [Ratio; 2],
    center: Option<Point3>,
    radius: Option<Q>,
    metric: LocalEdgeProfile,
}

fn parameter_ratio(value: Q) -> Result<Ratio> {
    Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or(FoldEditError::CoefficientOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(FoldEditError::CoefficientOverflow)?,
    )
    .map_err(|_| FoldEditError::CoefficientOverflow)
}

fn contact_fraction(source: &SourceFold, rail_index: usize, contact: &[Q; 2]) -> Result<Q> {
    let zero = [Q::zero(), Q::zero()];
    let rail = source.project(&source.outer[rail_index]);
    if rail.iter().all(|v| v.is_zero())
        || planar::cross2(&rail, contact) != Q::zero()
        || !planar::on_segment(&zero, &rail, contact)
    {
        return Err(FoldEditError::ContactOutsideFold);
    }
    let axis = if rail[0] != Q::zero() { 0 } else { 1 };
    let fraction = &contact[axis] / &rail[axis];
    if fraction <= Q::zero() || fraction >= Q::one() {
        return Err(FoldEditError::ContactOutsideFold);
    }
    Ok(fraction)
}

fn endpoint_derivative(controls: &[[Q; 3]], at_end: bool) -> [Q; 2] {
    let (endpoint, adjacent, endpoint_weight, adjacent_weight) = if at_end {
        (&controls[2], &controls[1], &controls[2][2], &controls[1][2])
    } else {
        (&controls[0], &controls[1], &controls[0][2], &controls[1][2])
    };
    let scale = Q::from_integer(2.into()) * adjacent_weight / endpoint_weight;
    std::array::from_fn(|axis| {
        if at_end {
            &scale * (&endpoint[axis] / endpoint_weight - &adjacent[axis] / adjacent_weight)
        } else {
            &scale * (&adjacent[axis] / adjacent_weight - &endpoint[axis] / endpoint_weight)
        }
    })
}

fn positive_tangent_ratio(numerator: &[Q; 2], denominator: &[Q; 2]) -> Result<Q> {
    if numerator.iter().all(|v| v.is_zero())
        || denominator.iter().all(|v| v.is_zero())
        || planar::cross2(numerator, denominator) != Q::zero()
    {
        return Err(FoldEditError::UnsupportedParent);
    }
    let axis = if denominator[0] != Q::zero() { 0 } else { 1 };
    let ratio = &numerator[axis] / &denominator[axis];
    if ratio <= Q::zero() {
        return Err(FoldEditError::UnsupportedParent);
    }
    Ok(ratio)
}

/// How the two contact knots are placed. `Default` is the historical choice:
/// for a fillet, knots derived from the one-sided derivatives of the
/// historical tails; for a chamfer, the natural partition of
/// `chamfer_partition`. `Fallback` is tried only when `Default` fails:
/// for a fillet, knots at the contact fractions of the outer rails with
/// middle tail controls that keep the homogeneous derivative continuous
/// (keeps the inner contact points near the crease on unbalanced folds); for
/// a chamfer, the simplest rationals inside the same inequality constraints
/// (avoids knot denominators that overflow the stored controls).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Knots {
    Default,
    Fallback,
}

/// Homogeneous middle control of a straight quadratic tail whose global
/// homogeneous derivative at the contact equals that of the adjacent half
/// arc. `difference` is the arc's first homogeneous control difference at the
/// contact (`a1 - a0`, or `b2 - b1` on the right); the tail spans a global
/// parameter length `tail_length`, the half arc `arc_length`. The point stays
/// on the rail line because the arc is tangent to it; `tail_monotone` checks
/// the weight and the order on the rail.
fn matched_middle(
    contact: &[Q; 3],
    difference: &[Q; 3],
    tail_length: &Q,
    arc_length: &Q,
    toward_tail: bool,
) -> [Q; 3] {
    let ratio = tail_length / arc_length;
    std::array::from_fn(|a| {
        if toward_tail {
            &contact[a] - &ratio * &difference[a]
        } else {
            &contact[a] + &ratio * &difference[a]
        }
    })
}

fn fillet_contact_knots(
    left_tail: &[[Q; 3]],
    right_tail: &[[Q; 3]],
    left_arc: &[[Q; 3]],
    right_arc: &[[Q; 3]],
) -> Result<[Ratio; 2]> {
    let left_ratio = positive_tangent_ratio(
        &endpoint_derivative(left_tail, true),
        &endpoint_derivative(left_arc, false),
    )?;
    let right_ratio = positive_tangent_ratio(
        &endpoint_derivative(right_tail, false),
        &endpoint_derivative(right_arc, true),
    )?;
    let left_knot = &left_ratio / (&left_ratio + Q::one());
    let right_knot = Q::one() + Q::one() / (&right_ratio + Q::one());
    Ok([parameter_ratio(left_knot)?, parameter_ratio(right_knot)?])
}

/// Keep the inner contacts on the material side of the chamfer chord. The
/// knots are constrained only by inequalities; with `simplest`, the split and
/// the total width are replaced by the simplest rationals of closed
/// subintervals strictly inside those constraints.
fn chamfer_partition(
    source: &SourceFold,
    contacts: &[[Q; 2]; 2],
    simplest: bool,
) -> Result<([Ratio; 2], Q)> {
    let inner = source.inner.each_ref().map(|p| source.project(p));
    let [a, b] = contacts;
    let mut widths = [
        contact_fraction(source, 0, a)?,
        contact_fraction(source, 2, b)?,
    ];
    let side = |p: &[Q; 2]| planar::orient(b, a, p);
    let at_crease = side(&inner[1]);
    if at_crease <= Q::zero() {
        return Err(FoldEditError::TreatmentTouchesUnchangedBoundary);
    }
    for (width, endpoint) in widths.iter_mut().zip([&inner[0], &inner[2]]) {
        let end = side(endpoint);
        if end <= Q::zero() {
            let limit = &at_crease / (&at_crease - end);
            if *width >= limit {
                *width = limit / Q::from_integer(2.into());
            }
        }
    }
    // Both inner rails must see the join on their positive side.
    let mut lo = Q::zero();
    let mut hi = Q::one();
    for pair in inner.windows(2) {
        let x = planar::orient(&pair[0], &pair[1], a);
        let y = planar::orient(&pair[0], &pair[1], b);
        if x <= Q::zero() && y <= Q::zero() {
            return Err(FoldEditError::TreatmentTouchesUnchangedBoundary);
        }
        if x <= Q::zero() {
            lo = lo.max(&x / (&x - &y));
        }
        if y <= Q::zero() {
            hi = hi.min(&x / (&x - &y));
        }
    }
    if lo >= hi {
        return Err(FoldEditError::TreatmentTouchesUnchangedBoundary);
    }
    let natural = &widths[0] / (&widths[0] + &widths[1]);
    let two = Q::from_integer(2.into());
    let mut join = if natural > lo && natural < hi {
        natural
    } else {
        (&lo + &hi) / &two
    };
    if simplest {
        // A closed subinterval strictly inside (lo, hi), around the join.
        let below = &join - (&join - &lo) / &two;
        let above = &join + (&hi - &join) / &two;
        join = crate::exact::simplest_rational_between(&below, &above)
            .ok_or(FoldEditError::TreatmentTouchesUnchangedBoundary)?;
    }
    let other = Q::one() - &join;
    let mut total = (&widths[0] / &join).min(&widths[1] / &other);
    if simplest {
        // Any smaller positive total keeps both widths inside their limits.
        let eighths = Q::new(7.into(), 8.into());
        total = crate::exact::simplest_rational_between(&(&total * eighths), &total)
            .ok_or(FoldEditError::ContactOutsideFold)?;
    }
    Ok((
        [
            parameter_ratio(Q::one() - &total * &join)?,
            parameter_ratio(Q::one() + total * other)?,
        ],
        join,
    ))
}

fn boundary(
    source: &SourceFold,
    operation: EdgeOperation,
    knots: Knots,
) -> Result<BoundaryProfile> {
    let metric = metric_profile(source, operation)?;
    let gauge = Q::from_integer(metric.controls[0][2].into());
    let controls: Vec<_> = metric
        .controls
        .iter()
        .map(|h| h.map(|v| Q::from_integer(v.into()) / &gauge))
        .collect();
    let arc = bezier::elevate(&controls, 2).map_err(|_| FoldEditError::UnsupportedParent)?;
    let contacts2 = [projected(&arc[0]), projected(&arc[2])];
    geometry::contact_clearance(source, &contacts2)?;
    let endpoint = |i| {
        let p = source.project(&source.outer[i]);
        [p[0].clone(), p[1].clone(), Q::one()]
    };
    let (left, right) = if metric.kind == ProfileKind::FilletConic {
        let half = Q::new(1.into(), 2.into());
        let lmid = std::array::from_fn(|a| &arc[0][a] - &half * (&arc[1][a] - &arc[0][a]));
        let rmid = std::array::from_fn(|a| &arc[2][a] + &half * (&arc[2][a] - &arc[1][a]));
        (
            vec![endpoint(0), lmid, arc[0].clone()],
            vec![arc[2].clone(), rmid, endpoint(2)],
        )
    } else {
        (
            bezier::elevate(&[endpoint(0), arc[0].clone()], 2).unwrap(),
            bezier::elevate(&[arc[2].clone(), endpoint(2)], 2).unwrap(),
        )
    };
    if !tail_monotone(&left) || !tail_monotone(&right) {
        return Err(FoldEditError::TailNotMonotone);
    }
    let (mut left, mut right) = (left, right);
    let (a, b, contact_knots) = if metric.kind == ProfileKind::FilletConic {
        let (a, b) = bezier::split(&arc, &Q::new(1.into(), 2.into()));
        let knots = match knots {
            Knots::Default => fillet_contact_knots(&left, &right, &a, &b)?,
            Knots::Fallback => {
                let one = Q::one();
                let left_knot = &one - contact_fraction(source, 0, &contacts2[0])?;
                let right_knot = &one + contact_fraction(source, 2, &contacts2[1])?;
                let difference =
                    |p: &[Q; 3], q: &[Q; 3]| -> [Q; 3] { std::array::from_fn(|k| &p[k] - &q[k]) };
                left[1] = matched_middle(
                    &arc[0],
                    &difference(&a[1], &a[0]),
                    &left_knot,
                    &(&one - &left_knot),
                    true,
                );
                right[1] = matched_middle(
                    &arc[2],
                    &difference(&b[2], &b[1]),
                    &(Q::from_integer(2.into()) - &right_knot),
                    &(&right_knot - &one),
                    false,
                );
                if !tail_monotone(&left) || !tail_monotone(&right) {
                    return Err(FoldEditError::TailNotMonotone);
                }
                [parameter_ratio(left_knot)?, parameter_ratio(right_knot)?]
            }
        };
        (a, b, knots)
    } else {
        let (knots, join) = chamfer_partition(source, &contacts2, knots == Knots::Fallback)?;
        let (a, b) = bezier::split(&arc, &join);
        (a, b, knots)
    };
    let composite = left
        .iter()
        .chain(&a[1..])
        .chain(&b[1..])
        .chain(&right[1..])
        .map(|h| source.lift(h))
        .collect();
    let contacts = contacts2.clone().map(|p| {
        let h = source.lift(&[p[0].clone(), p[1].clone(), Q::one()]);
        [h[0].clone(), h[1].clone(), h[2].clone()]
    });
    let (center, radius) = if let EdgeOperation::Fillet { radius_mm } = operation {
        let radius = Q::new(radius_mm.numerator.into(), radius_mm.denominator.into());
        let sign = source.project(&source.outer[2])[1].signum();
        let h = source.lift(&[contacts2[0][0].clone(), &sign * &radius, Q::one()]);
        (
            Some([h[0].clone(), h[1].clone(), h[2].clone()]),
            Some(radius),
        )
    } else {
        (None, None)
    };
    Ok(BoundaryProfile {
        composite,
        contacts,
        contact_knots,
        center,
        radius,
        metric,
    })
}

fn replace_outer(
    source: &NurbsVolume,
    frame: &SourceFold,
    profile: &BoundaryProfile,
) -> Result<NurbsVolume> {
    let mut parent = source.elevate_degree(0, 2)?;
    for knot in profile.contact_knots {
        parent = parent.insert_knot(0, knot, 2)?;
    }
    if parent.shape[0] != profile.composite.len() {
        return Err(FoldEditError::UnsupportedParent);
    }
    let gauge = Q::from_integer(parent.controls[0][3].into());
    let mut controls: Vec<_> = parent
        .controls
        .iter()
        .map(|h| h.map(|v| Q::from_integer(v.into()) / &gauge))
        .collect();
    for (u, h) in profile.composite.iter().enumerate() {
        for (w, translation) in frame.axial_translations.iter().enumerate() {
            controls[index(parent.shape, [u, 1, w])] = std::array::from_fn(|a| {
                if a == 3 {
                    h[3].clone()
                } else {
                    &h[a] + &translation[a] * &h[3]
                }
            });
        }
    }
    parent = parent.replace_controls_exact(&controls)?;
    // Both operations use degree two and multiplicity two at their contact
    // knots. Fillet joins are C1 by construction; chamfers retain C0 joins.
    Ok(parent)
}

/// Edit a canonical constant-weight folded prism: `u=[0,2]`, crease `u=1`,
/// inner v=0, outer v=1. Each axial span is a positive translation of the
/// same section. The parent ID and all three unaffected interface maps stay
/// fixed. Geometry-derived contact knots reparameterize only the two outer
/// tails while keeping the requested profile on the physical boundary.
pub fn edit_canonical_fold(parent: &NurbsVolume, operation: EdgeOperation) -> Result<EditedFold> {
    let fillet = matches!(operation, EdgeOperation::Fillet { .. });
    match edit_with(parent, operation, Knots::Default) {
        // A fillet whose derivative-placed knots give an unproved span is
        // rebuilt with contact-fraction knots; a chamfer whose natural knots
        // overflow the stored controls is rebuilt with the simplest knots in
        // the same constraints. The certificate decides again.
        Err(FoldEditError::UnprovedSpan { .. }) if fillet => {
            edit_with(parent, operation, Knots::Fallback)
        }
        Err(FoldEditError::Parent(NurbsVolumeError::CoefficientOverflow)) if !fillet => {
            edit_with(parent, operation, Knots::Fallback)
        }
        result => result,
    }
}

fn edit_with(parent: &NurbsVolume, operation: EdgeOperation, knots: Knots) -> Result<EditedFold> {
    let source = geometry::source(parent)?;
    let profile = boundary(&source, operation, knots)?;
    let candidate = replace_outer(parent, &source, &profile)?;
    let (candidate, removal) = match candidate.remove_knot(0, Ratio::one(), 0) {
        Ok(reduced) => (reduced, None),
        Err(reason @ NurbsVolumeError::KnotRemovalFailed) => (candidate, Some(reason)),
        Err(reason) => return Err(reason.into()),
    };
    let mut spans = Vec::new();
    for cell in candidate.extract_bezier()? {
        let certificate = certify_spatial(
            cell.block.degrees,
            &cell.block.controls,
            CertificateBudget::default(),
        );
        if certificate.status != CertificateStatus::Valid {
            return Err(FoldEditError::UnprovedSpan {
                domain: cell.domain,
                certificate,
            });
        }
        spans.push((cell.domain, certificate));
    }
    Ok(EditedFold {
        parent:candidate, operation, corner:source.corner.clone(), contacts:profile.contacts.clone(),
        sweep:source.axial_translations.last().unwrap().clone(), edge_height:source.height,
        contact_triangle:[profile.contacts[0].clone(),source.corner,profile.contacts[1].clone()],
        material_added:source.material_added, right_angle:source.right_angle,
        contact_knots:profile.contact_knots,
        variant_a:removal.is_none(), crease_removal_refusal:removal,
        metric_basis:source.basis, metric_profile:profile.metric,
        circle_center:profile.center, circle_radius:profile.radius,
        certificate:FoldCertificate {
            spans, method:"strict closed-span Jacobians, simple separated contact triangle, degree-one section and positive translation",
        },
    })
}
