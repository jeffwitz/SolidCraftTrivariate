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

/// Put the middle chamfer split on the parameter line from the inner fold row
/// to the original crease. Splitting the physical chord there keeps the u=1
/// cross-section on the original fold line even when the setbacks differ.
fn chamfer_join(source: &SourceFold, first: &[Q; 2], second: &[Q; 2]) -> Result<[Q; 2]> {
    let inner = source.project(&source.inner[1]);
    let toward_crease = [-inner[0].clone(), -inner[1].clone()];
    let chord = [&second[0] - &first[0], &second[1] - &first[1]];
    let denominator = planar::cross2(&chord, &toward_crease);
    if denominator.is_zero() {
        return Err(FoldEditError::ContactOutsideFold);
    }
    let from_first = [&inner[0] - &first[0], &inner[1] - &first[1]];
    let parameter = planar::cross2(&from_first, &toward_crease) / denominator;
    if parameter <= Q::zero() || parameter >= Q::one() {
        return Err(FoldEditError::ContactOutsideFold);
    }
    Ok(std::array::from_fn(|axis| {
        &first[axis] + &parameter * &chord[axis]
    }))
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
    let (first_middle, second_middle) = if metric.kind == ProfileKind::FilletConic {
        bezier::split(&arc, &Q::new(1.into(), 2.into()))
    } else {
        let join = match operation {
            EdgeOperation::Chamfer {
                setback_first_mm,
                setback_second_mm,
            } if setback_first_mm == setback_second_mm => std::array::from_fn(|axis| {
                (&contacts2[0][axis] + &contacts2[1][axis]) / Q::from_integer(2.into())
            }),
            EdgeOperation::Chamfer { .. } => chamfer_join(source, &contacts2[0], &contacts2[1])?,
            EdgeOperation::Fillet { .. } => unreachable!(),
        };
        (
            bezier::elevate(
                &[arc[0].clone(), [join[0].clone(), join[1].clone(), Q::one()]],
                2,
            )
            .map_err(|_| FoldEditError::UnsupportedParent)?,
            bezier::elevate(
                &[[join[0].clone(), join[1].clone(), Q::one()], arc[2].clone()],
                2,
            )
            .map_err(|_| FoldEditError::UnsupportedParent)?,
        )
    };
    let composite = left
        .iter()
        .chain(&first_middle[1..])
        .chain(&second_middle[1..])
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
    let mut parent = source.elevate_degree(0, 2)?;
    for knot in [Ratio::new(1, 2).unwrap(), Ratio::new(3, 2).unwrap()] {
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

/// Edit a canonical constant-weight folded prism: u=[0,2], crease u=1,
/// inner v=0, outer v=1. Each axial span is a positive translation of the
/// same section. The parent ID and all three unaffected interface maps stay
/// fixed. Contact knots stay fixed so a chamfer/fillet replacement changes
/// only controls and weights on the persistent parent.
pub fn edit_canonical_fold(parent: &NurbsVolume, operation: EdgeOperation) -> Result<EditedFold> {
    let source = geometry::source(parent)?;
    let profile = boundary(&source, operation)?;
    // Keep the prepared crease knot in every result. An asymmetric chamfer
    // needs a C0 join here, while fillets and symmetric chamfers may be C1;
    // retaining one basis makes replacement independent of that continuity.
    let candidate = replace_outer(parent, &source, &profile)?;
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
        variant_a:false, crease_removal_refusal:None,
        metric_basis:source.basis, metric_profile:profile.metric,
        circle_center:profile.center, circle_radius:profile.radius,
        certificate:FoldCertificate {
            spans, method:"strict closed-span Jacobians, simple separated contact triangle, degree-one section and positive translation",
        },
    })
}
