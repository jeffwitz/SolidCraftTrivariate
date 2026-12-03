//! Shared orientation and singular-set checks for edited aperture and perimeter parents.
//! Coverage and protection of the unedited boundary are established by each construction.
use super::{
    local_edge_span::apply::refusal, request::RequestFailure, RefusalCode, SingularSetRecord,
};
use crate::{
    geometric_orientation_certificate::{certify_geometric_orientation, InteriorOrientation},
    incidence::{BlockSide, Orientation},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

pub(super) fn certify(
    parent: &NurbsVolume,
    perimeter: Option<(
        &NurbsVolume,
        &BlockSide,
        &BlockSide,
        &[crate::exact::bezier::Q; 3],
    )>,
    singular: &mut Vec<SingularSetRecord>,
) -> Result<(), RequestFailure> {
    let cells = parent.extract_bezier().map_err(|reason| {
        refusal(
            RefusalCode::CertificateIndeterminate,
            format!("cannot extract parent {}: {reason:?}", parent.id),
        )
    })?;
    let domain = parent.domain().map_err(|_| {
        refusal(
            RefusalCode::CertificateIndeterminate,
            "invalid edited parent domain",
        )
    })?;
    let mut verified_opposite = false;
    for cell in cells {
        let cert = certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
        let code = match cert.orientation {
            InteriorOrientation::Negative => Some(RefusalCode::CertificateNegative),
            InteriorOrientation::Indeterminate => Some(RefusalCode::CertificateIndeterminate),
            InteriorOrientation::Positive => None,
        };
        if let Some(code) = code {
            return Err(refusal(
                code,
                format!(
                    "parent {}, span {:?}: {:?} ({:?})",
                    parent.id, cell.domain, cert.orientation, cert.reason
                ),
            ));
        }
        for zero in cert.singular_boundary {
            if let Some((source, wall, cap, normal)) = perimeter {
                let touches = |axis: usize, upper: bool| {
                    cell.domain[axis][usize::from(upper)] == domain[axis][usize::from(upper)]
                };
                let on_wall = zero.sides.iter().any(|side| {
                    side.axis == wall.axis
                        && side.upper == wall.upper
                        && touches(side.axis, side.upper)
                });
                // Fillets on *both* radial ends can have horizontal axial
                // tangents on the entire cap. Prove that the stored cap is a
                // regular planar chart and keep the exact order of the zero.
                let on_regular_cap = zero.sides.iter().any(|side| {
                    side.axis == cap.axis
                        && side.upper == cap.upper
                        && touches(side.axis, side.upper)
                }) && regular_ruled_cap(&cell.block, cap, wall, normal);
                if !on_wall && !on_regular_cap {
                    // An earlier opening fillet may already have a singular
                    // contact on the inner radial face. Admit it only when the
                    // edit preserves that entire face map and the previous
                    // map was singular on the same parameter stratum.
                    let opposite = zero.sides.iter().any(|s| {
                        s.axis == wall.axis && s.upper != wall.upper && touches(s.axis, s.upper)
                    });
                    if !opposite || !inherited_zero(source, &cell, &zero)? {
                        return Err(refusal(RefusalCode::CertificateIndeterminate,
                            format!("perimeter parent {} has a new singularity {:?} away from the edited wall on {:?}", parent.id, zero.sides, cell.domain)));
                    }
                    if !verified_opposite {
                        let same =
                            |p: &NurbsVolume| BoundaryRegion::whole(p, wall.axis, !wall.upper);
                        let mismatch = |_| {
                            refusal(
                                RefusalCode::CertificateIndeterminate,
                                "perimeter edit changes the protected contact face",
                            )
                        };
                        VolumeInterface {
                            first: same(source).map_err(mismatch)?,
                            second: same(parent).map_err(mismatch)?,
                            orientation: Orientation {
                                swap: false,
                                flip_first: false,
                                flip_second: false,
                            },
                        }
                        .compare(source, parent)
                        .map_err(mismatch)?;
                        verified_opposite = true;
                    }
                }
            }
            singular.push(SingularSetRecord {
                block_id: cell.block.id.clone(),
                parameter_equation: format!("span boundary {:?}, order {}", zero.sides, zero.order),
            });
        }
    }
    Ok(())
}

fn regular_ruled_cap(
    block: &crate::bracket::BracketBlock,
    cap: &BlockSide,
    wall: &BlockSide,
    normal: &[crate::exact::bezier::Q; 3],
) -> bool {
    use crate::exact::{bezier::Q, spline_tensor::index};
    if block.degrees[wall.axis] != 1 {
        return false;
    }
    let run = 3 - cap.axis - wall.axis;
    let shape = block.degrees.map(|d| d + 1);
    let curve = |row| {
        (0..shape[run])
            .map(|s| {
                let mut at = [0; 3];
                at[run] = s;
                at[wall.axis] = row;
                at[cap.axis] = if cap.upper {
                    block.degrees[cap.axis]
                } else {
                    0
                };
                block.controls[index(shape, at)].map(|n| Q::from_integer(n.into()))
            })
            .collect()
    };
    let (a, b) = (curve(0), curve(1));
    // Positive weights make the stored radial parameter strictly increasing
    // in the Euclidean ruling fraction even when the two weights differ.
    [normal, &normal.clone().map(|q| -q)]
        .into_iter()
        .any(|n| super::curved_band::chart_orientation(&a, &b, n) == Some(false))
}

fn inherited_zero(
    source: &NurbsVolume,
    cell: &crate::nurbs_volume::BezierCellView,
    zero: &crate::geometric_orientation_certificate::SingularBoundaryStratum,
) -> Result<bool, RequestFailure> {
    use std::cmp::Ordering::*;
    let spans = source.extract_bezier().map_err(|_| {
        refusal(
            RefusalCode::CertificateIndeterminate,
            "cannot extract preceding perimeter parent",
        )
    })?;
    let Some(old) = spans.iter().find(|old| {
        (0..3).all(|a| {
            old.domain[a][0].cmp_value(&cell.domain[a][0]) != Greater
                && old.domain[a][1].cmp_value(&cell.domain[a][1]) != Less
        })
    }) else {
        return Ok(false);
    };
    let previous = certify_geometric_orientation(old.block.degrees, &old.block.controls);
    Ok(previous.orientation == InteriorOrientation::Positive
        && previous.singular_boundary.iter().any(|prior| {
            prior.order == zero.order
                && prior.sides.iter().all(|side| {
                    let at = usize::from(side.upper);
                    zero.sides.iter().any(|current| {
                        current.axis == side.axis
                            && cell.domain[current.axis][usize::from(current.upper)]
                                == old.domain[side.axis][at]
                    })
                })
        }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bracket::BracketBlock, exact::bezier::Q};

    #[test]
    fn a_planar_cap_with_crossing_radial_rulings_is_refused() {
        let side = |axis| BlockSide {
            block: "sector".into(),
            axis,
            upper: false,
        };
        let normal = [0, 0, 1].map(|n| Q::from_integer(n.into()));
        let mut block = BracketBlock {
            id: "sector".into(),
            degrees: [1, 1, 1],
            controls: (0..2)
                .flat_map(|x| (0..2).flat_map(move |y| (0..2).map(move |z| [x, y, z, 1])))
                .collect(),
        };
        assert!(regular_ruled_cap(&block, &side(2), &side(1), &normal));
        block.controls.swap(2, 6);
        assert!(!regular_ruled_cap(&block, &side(2), &side(1), &normal));
    }
}
