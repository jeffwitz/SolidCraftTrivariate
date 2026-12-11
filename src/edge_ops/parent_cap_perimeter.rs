//! A rectangular cap and all four mitres in one persistent tensor volume.
//! At each axial parameter the two transverse parameters cover one rectangle
//! affinely and bijectively. Its four sides move inwards by the same inset.
//! Heights are strictly ordered until the terminal contact, so the resulting
//! sections cover the target once. The limit on the inset keeps both widths
//! strictly positive. Each adjacent pair of sides meets on the same tensor
//! edge in the physical angle-bisector plane.
use super::{
    curved_band::unit_direction, curved_parent_edit::assign_wall_lineage_at,
    local_edge_span::apply::refusal, request::RequestFailure, RefusalCode,
};
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, spline_tensor, vector::dot3_q},
    geometric_orientation_certificate::{
        certify_geometric_orientation, BoundarySide, InteriorOrientation,
    },
    incidence::BlockSide,
    nurbs_body::NurbsBody,
    nurbs_interface::BoundaryRegion,
    nurbs_volume::{NurbsVolume, NurbsVolumeError},
};
use num_traits::{One, ToPrimitive, Zero};
use std::collections::BTreeMap;

type R<T> = Result<T, RequestFailure>;
type Point = [Q; 3];
fn unsupported(reason: &'static str) -> RequestFailure {
    refusal(RefusalCode::UnsupportedEdgeClass, reason)
}
fn arithmetic() -> RequestFailure {
    refusal(
        RefusalCode::ArithmeticOverflow,
        "perimeter controls or contact knot exceed native storage",
    )
}
fn spline_error(e: NurbsVolumeError) -> RequestFailure {
    match e {
        NurbsVolumeError::CoefficientOverflow => arithmetic(),
        _ => refusal(
            RefusalCode::CertificateIndeterminate,
            format!("invalid native perimeter refinement: {e:?}"),
        ),
    }
}
fn point(h: [i64; 4]) -> Point {
    std::array::from_fn(|c| Q::new(h[c].into(), h[3].into()))
}
struct BoxFrame {
    origin: Point,
    unit: [Point; 3],
    widths: [Q; 3],
}
impl BoxFrame {
    fn from_parent(p: &NurbsVolume) -> R<Self> {
        if p.shape != [2; 3]
            || p.degrees != [1; 3]
            || p.domain().map_err(spline_error)? != [[Ratio::zero(), Ratio::one()]; 3]
            || p.controls.iter().any(|h| h[3] != p.controls[0][3])
        {
            return Err(unsupported(
                "complete perimeter requires an affine untrimmed cap support",
            ));
        }
        let origin = point(p.controls[0]);
        let direction: [Point; 3] = std::array::from_fn(|a| {
            let at = std::array::from_fn(|i| usize::from(a == i));
            let end = point(p.controls[spline_tensor::index(p.shape, at)]);
            std::array::from_fn(|c| &end[c] - &origin[c])
        });
        let mut unit: [Point; 3] = Default::default();
        let mut widths: [Q; 3] = Default::default();
        for a in 0..3 {
            if (0..a).any(|b| !dot3_q(&direction[a], &direction[b]).is_zero()) {
                return Err(unsupported("perimeter support axes must be orthogonal"));
            }
            (unit[a], widths[a]) = unit_direction(&direction[a])
                .map_err(|_| unsupported("perimeter support needs rational unit directions"))?;
        }
        // Confirm the entire tensor map, including the opposite corners.
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let at = [i, j, k];
                    let expected: Point = std::array::from_fn(|c| {
                        (0..3)
                            .filter(|a| at[*a] == 1)
                            .fold(origin[c].clone(), |v, a| v + &direction[a][c])
                    });
                    if expected != point(p.controls[spline_tensor::index(p.shape, at)]) {
                        return Err(unsupported(
                            "perimeter support must be an affine rectangular prism",
                        ));
                    }
                }
            }
        }
        Ok(Self {
            origin,
            unit,
            widths,
        })
    }

    fn check_clearance(&self, body: &NurbsBody, cap: &BlockSide) -> R<()> {
        // Unchanged volumes have positive weights. Separating their complete
        // control hulls at the protected back plane excludes any overlap.
        for p in body.parents.iter().filter(|p| p.id != cap.block) {
            for h in &p.controls {
                let v = point(*h);
                let coord = dot3_q(
                    &std::array::from_fn(|c| &v[c] - &self.origin[c]),
                    &self.unit[cap.axis],
                );
                if (cap.upper && coord > Q::zero()) || (!cap.upper && coord < self.widths[cap.axis])
                {
                    return Err(refusal(
                        RefusalCode::InteractionWithFeature,
                        "another volume enters the cap support",
                    ));
                }
            }
        }
        Ok(())
    }
}

fn edit_net(
    source: &NurbsVolume,
    frame: &BoxFrame,
    cap: &BlockSide,
    r: &Q,
    round: bool,
) -> R<(NurbsVolume, Ratio)> {
    let a = cap.axis;
    if r <= &Q::zero()
        || &frame.widths[a] <= r
        || (0..3).any(|b| b != a && frame.widths[b] <= r + r)
    {
        return Err(refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "cap treatment exhausts the support depth or inset widths",
        ));
    }
    let fraction = r / &frame.widths[a];
    let u = if cap.upper {
        Q::one() - fraction
    } else {
        fraction
    };
    let knot = Ratio::new(
        u.numer().to_i128().ok_or_else(arithmetic)?,
        u.denom().to_i128().ok_or_else(arithmetic)?,
    )
    .map_err(|_| arithmetic())?;
    let degree = if round { 2 } else { 1 };
    let refined = source
        .elevate_degree(a, degree)
        .and_then(|p| p.insert_knot(a, knot, degree))
        .map_err(spline_error)?;
    let mut lattice: Vec<_> = refined
        .controls
        .iter()
        .map(|h| h.map(|x| Q::from_integer(x.into())))
        .collect();
    for i in 0..refined.shape[0] {
        for j in 0..refined.shape[1] {
            for k in 0..refined.shape[2] {
                let at = [i, j, k];
                let idx = spline_tensor::index(refined.shape, at);
                let depth = if cap.upper {
                    refined.shape[a] - 1 - at[a]
                } else {
                    at[a]
                };
                let h = &mut lattice[idx];
                if depth == 0 {
                    for c in 0..3 {
                        let shift = (0..3)
                            .filter(|b| *b != a)
                            .map(|b| {
                                if at[b] == 0 {
                                    &frame.unit[b][c] * r
                                } else {
                                    -&frame.unit[b][c] * r
                                }
                            })
                            .sum::<Q>();
                        let w = h[3].clone();
                        h[c] += shift * w;
                    }
                    // (1,1,2) from the wall to the cap is the rational
                    // quarter-circle parameterization in each normal plane.
                    if round {
                        for v in h {
                            *v *= Q::from_integer(2.into());
                        }
                    }
                } else if depth == 1 && round {
                    // The middle control is the original sharp corner.
                    let sign = if cap.upper { 1 } else { -1 };
                    for c in 0..3 {
                        let delta = &frame.unit[a][c] * r * Q::new(sign.into(), 2.into()) * &h[3];
                        h[c] += delta;
                    }
                }
            }
        }
    }
    Ok((
        refined
            .replace_controls_exact(&lattice)
            .map_err(spline_error)?,
        knot,
    ))
}

fn certify(parent: &NurbsVolume, cap: &BlockSide, round: bool) -> R<()> {
    for cell in parent.extract_bezier().map_err(spline_error)? {
        let cert = certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
        if cert.orientation != InteriorOrientation::Positive {
            let code = if cert.orientation == InteriorOrientation::Negative {
                RefusalCode::CertificateNegative
            } else {
                RefusalCode::CertificateIndeterminate
            };
            return Err(refusal(
                code,
                format!(
                    "perimeter orientation on {:?}: {:?}",
                    cell.domain, cert.reason
                ),
            ));
        }
        let end = if cap.upper {
            Ratio::one()
        } else {
            Ratio::zero()
        };
        let on_cap = round && cell.domain[cap.axis][usize::from(cap.upper)] == end;
        let side = BoundarySide {
            axis: cap.axis,
            upper: cap.upper,
        };
        let expected = if on_cap {
            matches!(cert.singular_boundary.as_slice(), [zero] if zero.order == 1 && zero.sides == [side])
        } else {
            cert.singular_boundary.is_empty()
        };
        if !expected {
            return Err(refusal(
                RefusalCode::CertificateIndeterminate,
                "unexpected perimeter boundary singularity",
            ));
        }
    }
    Ok(())
}

pub(crate) fn construct(
    body: &NurbsBody,
    cap: &BlockSide,
    r: &Q,
    round: bool,
    op_id: &str,
    wall_chains: &BTreeMap<(usize, bool), String>,
) -> R<(NurbsBody, [Q; 3])> {
    let source = body.parent(&cap.block).map_err(unsupported)?;
    let frame = BoxFrame::from_parent(source)?;
    if cap.axis >= 3 {
        return Err(unsupported("invalid cap axis"));
    }
    for a in 0..3 {
        for upper in [false, true] {
            if a == cap.axis && upper != cap.upper {
                continue;
            }
            let whole = BoundaryRegion::whole(source, a, upper)
                .map_err(|_| unsupported("invalid parent side"))?;
            if !body.boundary_regions.iter().any(|row| row.region == whole) {
                return Err(unsupported(
                    "perimeter requires a whole exterior cap and all four exterior wall faces",
                ));
            }
            if a != cap.axis && !wall_chains.contains_key(&(a, upper)) {
                return Err(refusal(
                    RefusalCode::LineageUnavailable,
                    "missing wall in the selected perimeter",
                ));
            }
        }
    }
    frame.check_clearance(body, cap)?;
    let (parent, split) = edit_net(source, &frame, cap, r, round)?;
    certify(&parent, cap, round)?;
    let mut next = body.clone();
    let edited = next
        .parents
        .iter_mut()
        .find(|p| p.id == parent.id)
        .ok_or_else(|| unsupported("missing cap parent"))?;
    *edited = parent;
    for (&(axis, upper), id) in wall_chains {
        if axis >= 3 || axis == cap.axis {
            return Err(unsupported("non-wall member in cap selection"));
        }
        let wall = BlockSide {
            block: cap.block.clone(),
            axis,
            upper,
        };
        assign_wall_lineage_at(&mut next, &wall, cap, Some(split), op_id, id)?;
    }
    next.validate_structure()
        .and_then(|_| next.validate_interface_orientation())
        .map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    Ok((next, frame.widths))
}
