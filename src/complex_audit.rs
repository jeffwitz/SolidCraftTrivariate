//! Family-independent structural audit for native trivariate block complexes.
//!
//! This audit proves exact face incidence and closed boundary sewing. It also
//! records (but does not promote) per-block Jacobian certificates. It
//! intentionally does not claim global injectivity or material coverage.

mod rectangular_band;

use crate::{
    bracket::BracketBlock,
    incidence::{enumerate_faces, BlockSide, CollapsedFaceImage, Incidence},
    json::{object, Json},
    spatial_certificate::{
        certify_spatial, certify_with_collapsed_face, certify_with_point_collapsed_face,
        CertificateBudget, CertificateStatus, CollapsedFaceDeclaration,
        CollapsedSpatialCertificate,
    },
};
use std::collections::BTreeSet;

pub use crate::edge_ops::curved_band::{CurvedPieceCertificate, CurvedPieceKind};
pub use crate::edge_ops::local_edge_span::terminal_tile::TerminalTileCertificate;

#[derive(Debug, Clone, PartialEq)]
pub struct BlockRegularity {
    pub block_id: String,
    /// Strict certificate on the full closed parameter cube. Kept as a
    /// diagnostic and used for analysis admission; a boundary-singular map
    /// can be geometrically acceptable even when this is not `Valid`.
    pub status: CertificateStatus,
    pub determinant_lower_bound_mm3: Option<f64>,
    pub leaves_used: usize,
    pub max_depth_reached: u8,
    pub reason: Option<&'static str>,
    pub collapsed_face_count: usize,
    /// Construction-specific proof for one declared boundary-collapsed face.
    /// It certifies local orientation off that face, not global injectivity or
    /// material coverage.
    pub collapsed_certificate: Option<CollapsedSpatialCertificate>,
    /// Exact construction-specific proof for a polar terminal wedge with an
    /// optional collapsed face and a contact edge. Recomputed from controls;
    /// it does not change the strict certificate or analysis admission.
    pub terminal_wedge_certificate: Option<TerminalTileCertificate>,
    /// Recomputed ruled/normal-chart identity and orientation proof. Global
    /// collar coverage remains the operation's responsibility.
    pub curved_band_certificate: Option<CurvedPieceCertificate>,
    /// Injective rectangular sweep with an exact first-order Jacobian zero on this face.
    pub rectangular_band_singularity: Option<BlockSide>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ComplexAudit {
    pub incidence: Incidence,
    pub blocks: Vec<BlockRegularity>,
    pub boundary_components: usize,
}

/// Strict analysis admission is separate from the geometric audit and remains
/// unavailable for singular maps until their field spaces and integrals are
/// qualified. CAD constructors must use their own geometric validity proof;
/// this generic structural audit deliberately does not impose a universal
/// Jacobian gate.
pub fn require_analysis_regularity(audit: &ComplexAudit) -> Result<(), &'static str> {
    if audit.blocks.is_empty() {
        return Err("analysis admission requires at least one block");
    }
    if audit
        .blocks
        .iter()
        .any(|block| block.collapsed_face_count != 0 || block.status != CertificateStatus::Valid)
    {
        return Err("analysis regularity is not qualified on every closed span");
    }
    Ok(())
}

/// Validate a complete native complex without consulting its recipe family.
/// `design_faces` must contain exactly one nonempty provenance label for each
/// exterior block side, and no labels for shared interfaces.
pub fn audit_complex(
    blocks: &[BracketBlock],
    design_faces: &[(BlockSide, String)],
) -> Result<ComplexAudit, &'static str> {
    if blocks.is_empty() {
        return Err("empty native block complex");
    }
    let incidence = enumerate_faces(blocks)?;
    validate_design_faces(&incidence, design_faces)?;
    let regularity = blocks
        .iter()
        .map(|block| {
            let curved_band_certificate = crate::edge_ops::curved_band::certify_curved_piece(block);
            let rectangular_band_singularity = rectangular_band::singular_side(block);
            let proved_singular = rectangular_band_singularity.is_some()
                || curved_band_certificate
                    .as_ref()
                    .is_some_and(|proof| proof.collapsed_face.is_some());
            // A recomputed structured proof has already excluded every
            // interior fold and identified an exact boundary zero. Generic
            // closed-domain subdivision cannot establish strict positivity
            // there. Keep that diagnostic unresolved without repeating a
            // futile search; analysis admission remains unchanged.
            let certificate = if proved_singular {
                crate::spatial_certificate::SpatialCertificate {
                    status: CertificateStatus::Indeterminate,
                    determinant_lower_bound_mm3: None,
                    witness: None,
                    leaves_used: 0,
                    max_depth_reached: 0,
                    reason: Some("proved geometric chart has an exact boundary singularity"),
                }
            } else {
                certify_spatial(block.degrees, &block.controls, CertificateBudget::default())
            };
            let collapsed_faces = incidence
                .collapsed
                .iter()
                .filter(|face| face.side.block == block.id)
                .collect::<Vec<_>>();
            // A known boundary zero only precludes a strict closed-cube
            // certificate. Keep the independent quotient proof whenever
            // incidence declares a collapse, even for a recognized strip.
            let collapsed_certificate = match collapsed_faces.as_slice() {
                [face] => Some(match &face.image {
                    CollapsedFaceImage::Curve { direction, .. } => certify_with_collapsed_face(
                        block.degrees,
                        &block.controls,
                        CollapsedFaceDeclaration {
                            face_axis: face.side.axis,
                            upper: face.side.upper,
                            collapse_axis: *direction,
                        },
                        CertificateBudget::default(),
                    ),
                    CollapsedFaceImage::Point { .. } => certify_with_point_collapsed_face(
                        block.degrees,
                        &block.controls,
                        face.side.axis,
                        face.side.upper,
                        CertificateBudget::default(),
                    ),
                }),
                _ => None,
            };
            Ok(BlockRegularity {
                block_id: block.id.clone(),
                status: certificate.status,
                determinant_lower_bound_mm3: certificate.determinant_lower_bound_mm3,
                leaves_used: certificate.leaves_used,
                max_depth_reached: certificate.max_depth_reached,
                reason: certificate.reason,
                collapsed_face_count: collapsed_faces.len(),
                collapsed_certificate,
                terminal_wedge_certificate: if collapsed_faces.len() <= 1
                    && certificate.status != CertificateStatus::Valid
                {
                    crate::edge_ops::local_edge_span::terminal_tile::qualify_terminal_tile(block)
                        .ok()
                } else {
                    None
                },
                rectangular_band_singularity,
                curved_band_certificate,
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let model = complex_model(blocks, &incidence, design_faces);
    let report = object([
        ("status", Json::String("valid".into())),
        (
            "method",
            Json::String("family_independent_complex_audit".into()),
        ),
        ("cavities", Json::Number("0".into())),
    ]);
    let shell = crate::boundary_shell::shell_from_faces_unclassified(
        &model,
        &report,
        "family_independent_complex_audit",
    )?;
    Ok(ComplexAudit {
        incidence,
        blocks: regularity,
        boundary_components: shell.components.len(),
    })
}

/// Decode and validate the existing native model representation without
/// dispatching through a recipe-family audit.
pub fn audit_native_model(model: &Json) -> Result<ComplexAudit, &'static str> {
    let blocks = crate::bracket_json::decode_blocks(model)?;
    let design_faces = crate::bracket_json::decode_design_faces(model)?;
    let audit = audit_complex(&blocks, &design_faces)?;
    let stored_topology = model.field("topology")?;
    if stored_topology != &crate::bracket_json::topology(&audit.incidence) {
        return Err("stored native topology disagrees with audited geometry");
    }
    Ok(audit)
}

fn validate_design_faces(
    incidence: &Incidence,
    design_faces: &[(BlockSide, String)],
) -> Result<(), &'static str> {
    let mut actual = BTreeSet::new();
    for (side, feature) in design_faces {
        if side.axis > 2 || feature.is_empty() || !actual.insert(side.clone()) {
            return Err("invalid design-face provenance");
        }
    }
    let expected: BTreeSet<_> = incidence.exterior.iter().cloned().collect();
    if actual != expected {
        return Err("design-face inventory does not match the complex boundary");
    }
    Ok(())
}

fn complex_model(
    blocks: &[BracketBlock],
    incidence: &Incidence,
    design_faces: &[(BlockSide, String)],
) -> Json {
    let faces = design_faces
        .iter()
        .map(|(side, feature)| {
            object([
                ("block", Json::String(side.block.clone())),
                (
                    "side",
                    Json::String(format!(
                        "{}{}",
                        ["u", "v", "w"][side.axis],
                        u8::from(side.upper)
                    )),
                ),
                ("feature", Json::String(feature.clone())),
            ])
        })
        .collect();
    object([
        (
            "blocks",
            crate::bracket_json::encode_blocks(blocks.to_vec()),
        ),
        ("topology", crate::bracket_json::topology(incidence)),
        ("design_faces", Json::Array(faces)),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bracket::bracket_blocks;
    use crate::spatial_certificate::{AnalysisAdmissibility, CollapsedGeometryStatus};

    fn source_faces(blocks: &[BracketBlock]) -> Vec<(BlockSide, String)> {
        enumerate_faces(blocks)
            .unwrap()
            .exterior
            .into_iter()
            .enumerate()
            .map(|(i, side)| (side, format!("source-face-{i}")))
            .collect()
    }

    fn transformed(
        source: &[BracketBlock],
        permutation: [usize; 3],
        scale_twice: bool,
        translation: [i64; 3],
    ) -> Vec<BracketBlock> {
        source
            .iter()
            .map(|block| {
                let degrees = permutation.map(|axis| block.degrees[axis]);
                let mut controls = Vec::with_capacity(block.controls.len());
                for i in 0..=degrees[0] {
                    for j in 0..=degrees[1] {
                        for k in 0..=degrees[2] {
                            let new_index = [i, j, k];
                            let mut old_index = [0; 3];
                            for new_axis in 0..3 {
                                old_index[permutation[new_axis]] = new_index[new_axis];
                            }
                            let old = block.controls[(old_index[0] * (block.degrees[1] + 1)
                                + old_index[1])
                                * (block.degrees[2] + 1)
                                + old_index[2]];
                            let mut point = [0; 4];
                            for axis in 0..3 {
                                point[axis] = old[permutation[axis]]
                                    .checked_mul(if scale_twice { 1 } else { 2 })
                                    .and_then(|x| {
                                        x.checked_add(translation[axis].checked_mul(old[3])?)
                                    })
                                    .unwrap();
                            }
                            point[3] = old[3].checked_mul(if scale_twice { 2 } else { 1 }).unwrap();
                            controls.push(point);
                        }
                    }
                }
                BracketBlock {
                    id: block.id.clone(),
                    degrees,
                    controls,
                }
            })
            .collect()
    }

    #[test]
    fn bracket_complex_is_invariant_under_translation_axis_permutation_and_scale() {
        let base = bracket_blocks().unwrap();
        let faces = source_faces(&base);
        let base_audit = audit_complex(&base, &faces).unwrap();
        let native = complex_model(&base, &base_audit.incidence, &faces);
        assert!(native.field("schema").is_err());
        let native_audit = audit_native_model(&native).unwrap();
        assert_eq!(native_audit.incidence, base_audit.incidence);
        require_analysis_regularity(&base_audit).unwrap();
        assert!(base_audit
            .blocks
            .iter()
            .all(|block| block.status == CertificateStatus::Valid));
        assert_eq!(base_audit.incidence.interfaces.len(), 55);
        assert_eq!(base_audit.incidence.exterior.len(), 106);
        assert_eq!(base_audit.boundary_components, 1);

        for (permutation, half_scale) in [([0, 1, 2], false), ([1, 0, 2], false), ([2, 0, 1], true)]
        {
            let copy = transformed(&base, permutation, half_scale, [17, -23, 31]);
            let copy_faces = source_faces(&copy);
            let result = audit_complex(&copy, &copy_faces).unwrap();
            assert_eq!(
                result.incidence.interfaces.len(),
                base_audit.incidence.interfaces.len()
            );
            assert_eq!(
                result.incidence.exterior.len(),
                base_audit.incidence.exterior.len()
            );
            assert_eq!(result.boundary_components, base_audit.boundary_components);
            assert_eq!(
                result.blocks.iter().map(|b| b.status).collect::<Vec<_>>(),
                base_audit
                    .blocks
                    .iter()
                    .map(|b| b.status)
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn missing_or_duplicate_design_face_is_refused() {
        let blocks = bracket_blocks().unwrap();
        let mut faces = source_faces(&blocks);
        faces.pop();
        assert!(audit_complex(&blocks, &faces).is_err());
        let mut faces = source_faces(&blocks);
        faces.push(faces[0].clone());
        assert!(audit_complex(&blocks, &faces).is_err());
    }

    #[test]
    fn indeterminate_map_does_not_pass_analysis_admission() {
        let audit = ComplexAudit {
            incidence: Incidence {
                interfaces: vec![],
                exterior: vec![],
                collapsed: vec![],
            },
            blocks: vec![BlockRegularity {
                block_id: "test-block".into(),
                status: CertificateStatus::Indeterminate,
                determinant_lower_bound_mm3: None,
                leaves_used: 0,
                max_depth_reached: 0,
                reason: Some("budget"),
                collapsed_face_count: 0,
                collapsed_certificate: None,
                terminal_wedge_certificate: None,
                curved_band_certificate: None,
                rectangular_band_singularity: None,
            }],
            boundary_components: 0,
        };
        assert!(require_analysis_regularity(&audit).is_err());
    }

    fn triangular_prism_with_collapsed_u0() -> BracketBlock {
        let mut controls = Vec::new();
        for i in 0..=1 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push([i * 1, i * j, k * 1, 1]);
                }
            }
        }
        BracketBlock {
            id: "collapsed-prism".into(),
            degrees: [1, 1, 1],
            controls,
        }
    }

    #[test]
    fn boundary_collapsed_prism_passes_geometric_but_not_analysis_admission() {
        let blocks = vec![triangular_prism_with_collapsed_u0()];
        let faces = source_faces(&blocks);
        let audit = audit_complex(&blocks, &faces).unwrap();

        assert_eq!(audit.incidence.collapsed.len(), 1);
        assert_eq!(audit.incidence.exterior.len(), 5);
        assert_eq!(audit.boundary_components, 1);
        let block = &audit.blocks[0];
        assert_eq!(block.collapsed_face_count, 1);
        assert!(block.collapsed_certificate.is_some());
        assert_eq!(
            block
                .collapsed_certificate
                .as_ref()
                .unwrap()
                .geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid
        );
        assert_eq!(
            block
                .collapsed_certificate
                .as_ref()
                .unwrap()
                .analysis_admissibility,
            AnalysisAdmissibility::Unresolved {
                reason: "the singular field-space coefficients and integrals are not qualified"
            }
        );
        assert!(require_analysis_regularity(&audit).is_err());

        let native = complex_model(&blocks, &audit.incidence, &faces);
        assert!(audit_native_model(&native).is_ok());
    }

    #[test]
    fn ruled_strips_keep_their_incidence_quotient_without_analysis_admission() {
        use crate::spatial_certificate::CollapsedMapRegularity;

        // The determinant is s^3 * a * b * h * (1-v), regardless of
        // the position of the apex or the cyclic world-axis permutation.
        for n in 1_i64..=50 {
            let (a, b, h) = (n + 1, n % 7 + 1, n % 11 + 1);
            for s in [1, 2 + n % 3] {
                let mut controls = Vec::new();
                for u in 0..=1 {
                    for v in 0..=1 {
                        for w in 0..=1 {
                            let x = a * u * (1 - v) + (n - 25) * v;
                            let (y, z) = (b * v, h * w);
                            controls.push(if s == 1 {
                                [x, y, z, 1]
                            } else {
                                [s * y - 7, s * z + 3, s * x + n, 1]
                            });
                        }
                    }
                }
                let blocks = [BracketBlock {
                    id: "strip".into(),
                    degrees: [1, 1, 1],
                    controls,
                }];
                let audit = audit_complex(&blocks, &source_faces(&blocks)).unwrap();
                let block = &audit.blocks[0];
                let strip = block.curved_band_certificate.as_ref().unwrap();
                assert_eq!(strip.kind, CurvedPieceKind::RuledStrip);
                assert!(strip.collapsed_face.is_some());
                assert_eq!(block.collapsed_face_count, 1);
                let proof = block.collapsed_certificate.as_ref().unwrap();
                assert_eq!(
                    proof.geometric_validity,
                    CollapsedGeometryStatus::LocalOrientationValid
                );
                assert_eq!(
                    proof.map_regularity,
                    CollapsedMapRegularity::StrictAwayFromFace {
                        face_axis: 1,
                        upper: true,
                        collapse_axis: 0,
                        vanishing_order: 1,
                    }
                );
                let lower = proof.quotient_jacobian_lower_bound.unwrap();
                assert!(lower > 0.0 && lower <= (s.pow(3) * a * b * h) as f64);
                assert_eq!(block.status, CertificateStatus::Indeterminate);
                assert!(require_analysis_regularity(&audit).is_err());
            }
        }
    }

    #[test]
    fn prepared_corner_certifies_both_collapsed_sector_maps_locally() {
        let blocks = crate::edge_ops::local_edge_span::corner::prepare_convex_corner(
            [[0, 0], [1, 0], [1, 1], [0, 1]],
            0,
            2,
            ["sector-1".into(), "sector-2".into()],
        )
        .unwrap();
        let incidence = enumerate_faces(&blocks).unwrap();
        assert_eq!(incidence.collapsed.len(), 2);

        for collapsed in &incidence.collapsed {
            let block = blocks
                .iter()
                .find(|block| block.id == collapsed.side.block)
                .unwrap();
            let result = match &collapsed.image {
                CollapsedFaceImage::Curve { direction, .. } => certify_with_collapsed_face(
                    block.degrees,
                    &block.controls,
                    CollapsedFaceDeclaration {
                        face_axis: collapsed.side.axis,
                        upper: collapsed.side.upper,
                        collapse_axis: *direction,
                    },
                    CertificateBudget::default(),
                ),
                CollapsedFaceImage::Point { .. } => certify_with_point_collapsed_face(
                    block.degrees,
                    &block.controls,
                    collapsed.side.axis,
                    collapsed.side.upper,
                    CertificateBudget::default(),
                ),
            };
            assert_eq!(
                result.geometric_validity,
                CollapsedGeometryStatus::LocalOrientationValid,
                "{:?}",
                result.reason
            );
            assert!(matches!(
                result.map_regularity,
                crate::spatial_certificate::CollapsedMapRegularity::StrictAwayFromFace {
                    vanishing_order: 1,
                    ..
                }
            ));
            assert!(matches!(
                result.analysis_admissibility,
                AnalysisAdmissibility::Unresolved { .. }
            ));
        }
    }
}
