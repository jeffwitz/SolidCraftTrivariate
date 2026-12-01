//! Repeated physical normal-band edits through the public native API.

use solidcraft_trivariate::{
    complex_audit::audit_native_model,
    edge_ops::{
        treat_edges, EdgeTreatmentOutcome, EdgeTreatmentRequest, RationalMeasure, RefusalCode,
    },
    edge_treatment_complex::{audited_operand_geometry, export_audited_operand_step},
    interchange,
    json::Json,
};

#[path = "references/curved_rim_cases.rs"]
mod cases;
#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

fn accepted(request: EdgeTreatmentRequest) -> Json {
    match treat_edges(request) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("{code:?}: {}", details.explanation)
        }
    }
}

#[test]
fn opposite_nurbs_rims_preserve_the_first_treatment_through_exact_normal_cuts() {
    for (first_fillet, second_fillet) in [(true, true), (true, false), (false, true)] {
        let case = cases::CircleCase {
            width: 40,
            depth: 40,
            height: 12,
            radius: 5,
            center: [20, 20],
            rotation: 0,
            translation: [0; 3],
            scale_numerator: 1,
            scale_denominator: 1,
            upper: true,
            fillet: first_fillet,
        };
        let source = interchange::build(&case.recipe("repeated-rims")).unwrap();
        let first = RationalMeasure {
            numerator: 1,
            denominator: 4,
        };
        let second = RationalMeasure {
            numerator: 1,
            denominator: 8,
        };
        eprintln!("repeat curved rims: first fillet={first_fillet}, second fillet={second_fillet}");
        let once = accepted(case.request(source, "repeated-rims", first));
        let before = once.to_string();
        let opposite = cases::CircleCase {
            upper: false,
            fillet: second_fillet,
            ..case
        };
        let twice = accepted(opposite.request(once.clone(), "repeated-rims", second));
        assert_eq!(once.to_string(), before);
        assert_eq!(audit_native_model(&twice).unwrap().boundary_components, 1);
        audited_operand_geometry(&twice).expect("both operations replay exactly");
        let expected = case.source_volume()
            - cases::removed_circle_volume(first_fillet, 5.0, 0.25, true)
            - cases::removed_circle_volume(second_fillet, 5.0, 0.125, true);
        let (actual, minimum) = volume_oracle::integrate(&twice, 24);
        assert!(minimum > 0.0);
        assert!((actual - expected).abs() < 2e-8, "{actual} vs {expected}");
        let step = export_audited_operand_step(&twice).unwrap();
        assert!(step.contains("CLOSED_SHELL"));
        // The aligned normal-band path is local: a larger second radius must
        // not reverse the available radial interval or mutate the accepted body.
        let oversized = RationalMeasure {
            numerator: 1,
            denominator: 2,
        };
        match treat_edges(opposite.request(once.clone(), "repeated-rims", oversized)) {
            EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } => {
                assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
                assert_eq!(previous_model.to_string(), before);
            }
            EdgeTreatmentOutcome::Accepted { .. } => {
                panic!("oversized repeated normal cut accepted")
            }
        }
    }
}

#[test]
fn seeded_repeated_normal_cuts_preserve_volume_and_orientation() {
    let generated = cases::seeded_cases();
    assert_eq!(generated.len(), 50);
    let first = RationalMeasure {
        numerator: 1,
        denominator: 8,
    };
    let second = RationalMeasure {
        numerator: 1,
        denominator: 16,
    };
    for (index, case) in generated.into_iter().enumerate() {
        let id = format!("normal-repeat-{index}");
        let source = interchange::build(&case.recipe(&id)).unwrap();
        let once = accepted(case.request(source, &id, first));
        let opposite = cases::CircleCase {
            upper: !case.upper,
            fillet: !case.fillet,
            ..case
        };
        eprintln!("repeated normal cut {index}: {case:?}");
        let twice = accepted(opposite.request(once, &id, second));
        let expected = case.source_volume()
            - cases::removed_circle_volume(
                case.fillet,
                case.radius as f64 * case.scale(),
                case.scale() / 8.0,
                true,
            )
            - cases::removed_circle_volume(
                opposite.fillet,
                case.radius as f64 * case.scale(),
                case.scale() / 16.0,
                true,
            );
        let (actual, minimum) = volume_oracle::integrate(&twice, 24);
        assert!(minimum > 0.0, "reversed interior in generated case {index}");
        assert!(
            (actual - expected).abs() < 2e-8 * case.scale().powi(3),
            "case {index}: {actual} vs {expected}"
        );
    }
}
