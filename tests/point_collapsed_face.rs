use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::{audit_complex, require_analysis_regularity},
    incidence::{enumerate_faces, CollapsedFaceImage},
    spatial_certificate::{CertificateStatus, CollapsedGeometryStatus, CollapsedMapRegularity},
};

fn square_cone() -> BracketBlock {
    let mut controls = Vec::new();
    for u in 0..=1_i64 {
        for v in 0..=1_i64 {
            for w in 0..=1_i64 {
                controls.push([u, u * v, u * w, 1]);
            }
        }
    }
    BracketBlock {
        id: "square-cone".into(),
        degrees: [1, 1, 1],
        controls,
    }
}

#[test]
fn point_collapsed_boundary_face_is_omitted_from_shell_and_certified_geometrically() {
    let blocks = vec![square_cone()];
    let incidence = enumerate_faces(&blocks).unwrap();
    assert_eq!(incidence.interfaces.len(), 0);
    assert_eq!(incidence.exterior.len(), 5);
    assert_eq!(incidence.collapsed.len(), 1);
    assert_eq!(incidence.collapsed[0].side.axis, 0);
    assert!(!incidence.collapsed[0].side.upper);
    assert!(matches!(
        &incidence.collapsed[0].image,
        CollapsedFaceImage::Point { control } if *control == [0, 0, 0, 1]
    ));

    let design_faces = incidence
        .exterior
        .iter()
        .map(|side| (side.clone(), format!("face:{}:{}", side.block, side.axis)))
        .collect::<Vec<_>>();
    let audit = audit_complex(&blocks, &design_faces).unwrap();
    assert_eq!(audit.boundary_components, 1);
    assert_eq!(audit.blocks[0].collapsed_face_count, 1);
    assert_ne!(
        audit.blocks[0].status,
        CertificateStatus::Valid,
        "the strict closed-domain Jacobian result is diagnostic, not a CAD gate"
    );
    let certificate = audit.blocks[0].collapsed_certificate.as_ref().unwrap();
    assert_eq!(
        certificate.geometric_validity,
        CollapsedGeometryStatus::LocalOrientationValid
    );
    assert!(matches!(
        certificate.map_regularity,
        CollapsedMapRegularity::StrictAwayFromPointFace {
            face_axis: 0,
            upper: false,
            vanishing_order: 2
        }
    ));
    assert!(require_analysis_regularity(&audit).is_err());

    // Its image is exactly 0<=x<=1, 0<=y<=x, 0<=z<=x. On x>0, the exact
    // inverse is u=x, v=y/x, w=z/x; x=0 maps to the unique apex. The Jacobian
    // is u^2, so its exact volume is integral_0^1 u^2 du = 1/3. This proves
    // injectivity and material coverage for this witness.
}
