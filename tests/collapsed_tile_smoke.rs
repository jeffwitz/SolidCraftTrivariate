use solidcraft_trivariate::{
    edge_ops::local_edge_span::tile::build_translation_tile,
    incidence::enumerate_faces,
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, RationalLength, TangentSegment, Vector2,
    },
    spatial_certificate::{
        certify_with_collapsed_face, AnalysisAdmissibility, CertificateBudget,
        CollapsedFaceDeclaration, CollapsedGeometryStatus,
    },
};

fn rail(name: &str, direction: Vector2) -> TangentSegment {
    TangentSegment {
        name: name.into(),
        corner: Point2 { x: 0, y: 0 },
        direction,
        extent: None,
    }
}

#[test]
fn exact_quarter_fillet_tile_has_a_positive_quotient_off_its_axis() {
    let request = LocalEdgeProfileRequest {
        first: rail("first", Vector2 { x: 1, y: 0 }),
        second: rail("second", Vector2 { x: 0, y: 1 }),
        operation: ProfileOperation::Fillet {
            radius: RationalLength::new(2, 1),
        },
        material: MaterialOrientation::LeftOfFirstRail,
    };
    let mut profile = construct_local_edge_profile(&request).unwrap();
    // The polar parameter is ordered so the exact sector map has positive
    // orientation away from the collapsed axis.
    profile.controls.reverse();
    profile.contact_rails.reverse();

    let tile =
        build_translation_tile("quarter-fillet".into(), &profile, [2, 2, 1], [0, 5]).unwrap();
    let incidence = enumerate_faces(&[tile.clone()]).unwrap();
    assert_eq!(incidence.collapsed.len(), 1);
    assert_eq!(incidence.exterior.len(), 5);

    let certificate = certify_with_collapsed_face(
        tile.degrees,
        &tile.controls,
        CollapsedFaceDeclaration {
            face_axis: 0,
            upper: false,
            collapse_axis: 1,
        },
        CertificateBudget::default(),
    );
    assert_eq!(
        certificate.geometric_validity,
        CollapsedGeometryStatus::LocalOrientationValid
    );
    assert_eq!(
        certificate.analysis_admissibility,
        AnalysisAdmissibility::Unresolved {
            reason: "the singular field-space coefficients and integrals are not qualified"
        }
    );
}
