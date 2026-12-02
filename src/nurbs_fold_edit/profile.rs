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
    center: Option<Point3>,
    radius: Option<Q>,
    metric: LocalEdgeProfile,
}

fn boundary(source: &SourceFold, operation: EdgeOperation) -> Result<BoundaryProfile> {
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
    let (a, b) = bezier::split(&arc, &Q::new(1.into(), 2.into()));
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
    let contacts = [Ratio::new(1, 2).unwrap(), Ratio::new(3, 2).unwrap()];
    let mut parent = source.elevate_degree(0, 2)?;
    for knot in contacts {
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
    // Keep the same degree-two contact basis for chamfer/fillet replacement.
    // Fillet joins are exactly C1 by their homogeneous coefficients, although
    // the retained multiplicity also admits the C0 joins of a chamfer.
    Ok(parent)
}

/// Edit a canonical constant-weight folded prism: `u=[0,2]`, crease `u=1`,
/// inner v=0, outer v=1. Each axial span is a positive translation of the
/// same section. The parent ID and all three unaffected interface maps stay
/// fixed. Contact parameters 1/2 and 3/2 reparameterize only the outer rails.
pub fn edit_canonical_fold(parent: &NurbsVolume, operation: EdgeOperation) -> Result<EditedFold> {
    let source = geometry::source(parent)?;
    let profile = boundary(&source, operation)?;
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
        contact_knots:[Ratio::new(1,2).unwrap(),Ratio::new(3,2).unwrap()],
        variant_a:removal.is_none(), crease_removal_refusal:removal,
        metric_basis:source.basis, metric_profile:profile.metric,
        circle_center:profile.center, circle_radius:profile.radius,
        certificate:FoldCertificate {
            spans, method:"strict closed-span Jacobians, simple separated contact triangle, degree-one section and positive translation",
        },
    })
}
