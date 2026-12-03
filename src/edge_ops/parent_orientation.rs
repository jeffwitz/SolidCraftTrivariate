//! Shared orientation and singular-set checks for edited aperture and perimeter parents.
//! Coverage and protection of the unedited boundary are established by each construction.
use super::{
    local_edge_span::apply::refusal, request::RequestFailure, RefusalCode, SingularSetRecord,
};
use crate::{
    geometric_orientation_certificate::{certify_geometric_orientation, InteriorOrientation},
    incidence::BlockSide,
    nurbs_volume::NurbsVolume,
};

pub(super) fn certify(
    parent: &NurbsVolume,
    required_wall: Option<&BlockSide>,
    singular: &mut Vec<SingularSetRecord>,
) -> Result<(), RequestFailure> {
    let cells = parent.extract_bezier().map_err(|reason| {
        refusal(
            RefusalCode::CertificateIndeterminate,
            format!("cannot extract parent {}: {reason:?}", parent.id),
        )
    })?;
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
            if let Some(wall) = required_wall {
                let on_wall = zero
                    .sides
                    .iter()
                    .any(|side| side.axis == wall.axis && side.upper == wall.upper);
                if !on_wall {
                    return Err(refusal(
                        RefusalCode::CertificateIndeterminate,
                        "perimeter edit has a singularity away from its exterior wall",
                    ));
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
