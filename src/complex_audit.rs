//! Family-independent structural audit for native trivariate block complexes.
//!
//! This audit proves exact face incidence and closed boundary sewing. It also
//! records (but does not promote) per-block Jacobian certificates. It
//! intentionally does not claim global injectivity or material coverage.

use crate::{
    bracket::BracketBlock,
    edge_ops::RegularityMode,
    incidence::{enumerate_faces, BlockSide, Incidence},
    json::{object, Json},
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
};
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq)]
pub struct BlockRegularity {
    pub block_id: String,
    pub status: CertificateStatus,
    pub determinant_lower_bound_mm3: Option<f64>,
    pub leaves_used: usize,
    pub max_depth_reached: u8,
    pub reason: Option<&'static str>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ComplexAudit {
    pub incidence: Incidence,
    pub blocks: Vec<BlockRegularity>,
    pub boundary_components: usize,
}

/// Require the strict closed-span condition used by analysis mode.
pub fn require_regularity(audit: &ComplexAudit, mode: RegularityMode) -> Result<(), &'static str> {
    if audit.blocks.is_empty() {
        return Err("regularity admission requires at least one block");
    }
    match audit
        .blocks
        .iter()
        .find(|block| block.status != CertificateStatus::Valid)
    {
        Some(block) if block.status == CertificateStatus::Invalid => Err(match mode {
            RegularityMode::Geometric => {
                "geometric mode requires a positive Jacobian certificate off contact rails"
            }
            RegularityMode::Analysis => {
                "analysis mode requires a positive Jacobian certificate on every span"
            }
        }),
        Some(_) => Err(match mode {
            RegularityMode::Geometric => {
                "geometric mode regularity off contact rails is indeterminate"
            }
            RegularityMode::Analysis => {
                "analysis mode regularity on a closed span is indeterminate"
            }
        }),
        None => Ok(()),
    }
}

/// A whole-block certificate cannot prove a contact-rail exception. Until a
/// constructor supplies off-rail subdomain certificates, geometric admission
/// is intentionally conservative and requires the complete block certificate.
pub fn require_geometric_regularity(audit: &ComplexAudit) -> Result<(), &'static str> {
    require_regularity(audit, RegularityMode::Geometric)
}

pub fn require_analysis_regularity(audit: &ComplexAudit) -> Result<(), &'static str> {
    require_regularity(audit, RegularityMode::Analysis)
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
            let certificate =
                certify_spatial(block.degrees, &block.controls, CertificateBudget::default());
            Ok(BlockRegularity {
                block_id: block.id.clone(),
                status: certificate.status,
                determinant_lower_bound_mm3: certificate.determinant_lower_bound_mm3,
                leaves_used: certificate.leaves_used,
                max_depth_reached: certificate.max_depth_reached,
                reason: certificate.reason,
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
        require_geometric_regularity(&base_audit).unwrap();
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
    fn indeterminate_map_never_passes_either_regularity_mode() {
        let audit = ComplexAudit {
            incidence: Incidence {
                interfaces: vec![],
                exterior: vec![],
            },
            blocks: vec![BlockRegularity {
                block_id: "test-block".into(),
                status: CertificateStatus::Indeterminate,
                determinant_lower_bound_mm3: None,
                leaves_used: 0,
                max_depth_reached: 0,
                reason: Some("budget"),
            }],
            boundary_components: 0,
        };
        assert!(require_geometric_regularity(&audit).is_err());
        assert!(require_analysis_regularity(&audit).is_err());
    }
}
