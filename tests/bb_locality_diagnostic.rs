//! Read-only diagnostic of the bb52166 cap construction.
//! Copy this file into tests/ before invoking cargo test --test bb_locality_diagnostic.
//! It identifies a nonempty unrelated ring but deliberately does not assert
//! that the currently known nonlocal representation change should persist.

use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    incidence::Orientation,
    nurbs_body::NurbsBody,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    section_patches::{self, CapTreatment},
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "references/edge_generality_corpus.rs"]
mod corpus;

fn incident_wall_parents(body: &NurbsBody, operation_id: &str) -> BTreeSet<String> {
    body.boundary_regions
        .iter()
        .filter(|region| {
            region
                .lineage
                .field("operation_id")
                .and_then(|v| v.text())
                .ok()
                == Some(operation_id)
                && region.lineage.field("role").and_then(|v| v.text()).ok() == Some("through_wall")
        })
        .map(|region| region.region.parent_id.clone())
        .collect()
}

fn stats(body: &NurbsBody) -> (usize, usize, usize) {
    (
        body.parents.len(),
        body.parents
            .iter()
            .map(|p| p.extract_bezier().unwrap().len())
            .sum(),
        body.parents.iter().map(|p| p.controls.len()).sum(),
    )
}

#[test]
fn two_polygonal_holes_report_changes_on_the_other_ring() {
    let recipe = corpus::recipe(&corpus::Spec {
        id: "locality-two-square-holes".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Square, corpus::Hole::Square],
        pocket: None,
    });
    let plain = section_patches::native_body(&recipe).unwrap();
    let selected = incident_wall_parents(&plain, "hole0-op");
    let other_ring = incident_wall_parents(&plain, "hole1-op");
    assert!(
        !selected.is_empty(),
        "the selected hole must own wall parents"
    );
    assert!(
        !other_ring.is_empty(),
        "the second hole must own wall parents"
    );
    assert!(
        selected.is_disjoint(&other_ring),
        "this witness needs separate ring parents"
    );
    let unrelated: BTreeSet<String> = plain
        .parents
        .iter()
        .map(|p| p.id.clone())
        .filter(|id| !selected.contains(id))
        .collect();
    assert!(
        !unrelated.is_empty(),
        "this witness must include nonincident parents"
    );

    let treated = section_patches::native_body_capped(
        &recipe,
        &[CapTreatment {
            contour: "hole0".into(),
            upper: true,
            operation: EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 1,
                    denominator: 1,
                },
            },
        }],
    )
    .unwrap();
    treated.validate_structure().unwrap();
    let original_by_id: BTreeMap<_, _> = plain.parents.iter().map(|p| (p.id.clone(), p)).collect();
    let treated_by_id: BTreeMap<_, _> = treated.parents.iter().map(|p| (p.id.clone(), p)).collect();
    assert_eq!(
        original_by_id.keys().collect::<Vec<_>>(),
        treated_by_id.keys().collect::<Vec<_>>()
    );
    let changed: BTreeSet<String> = treated
        .parents
        .iter()
        .filter(|parent| plain.parent(&parent.id).unwrap() != *parent)
        .map(|parent| parent.id.clone())
        .collect();
    let changed_nonincident: Vec<_> = changed.intersection(&unrelated).cloned().collect();
    let changed_other_ring: Vec<_> = changed.intersection(&other_ring).cloned().collect();

    println!(
        "two square holes, hole0 top fillet r=1: plain parents/spans/controls {:?}; treated {:?}",
        stats(&plain),
        stats(&treated)
    );
    println!(
        "selected_hole_wall_parents={} {:?}",
        selected.len(),
        selected
    );
    println!(
        "other_hole_wall_parents={} {:?}",
        other_ring.len(),
        other_ring
    );
    println!("all_changed_parents={} {:?}", changed.len(), changed);
    println!(
        "changed_nonincident_parents={} {:?}",
        changed_nonincident.len(),
        changed_nonincident
    );
    println!(
        "changed_other_hole_ring_parents={} {:?}",
        changed_other_ring.len(),
        changed_other_ring
    );
    for id in &changed_other_ring {
        let before = original_by_id.get(id).unwrap();
        let after = treated_by_id.get(id).unwrap();
        println!(
            "other_ring_parent={id}: degree {:?} -> {:?}; shape {:?} -> {:?}; w_knots {:?} -> {:?}",
            before.degrees,
            after.degrees,
            before.shape,
            after.shape,
            before.knots[2],
            after.knots[2]
        );
    }
    // Merely belonging to the other hole is insufficient to prove that a
    // parent is outside the actual displacement field. Compare both complete
    // horizontal boundary maps exactly, in the same parameter orientation.
    // In this P + delta*D constructor, an unchanged top map with nonzero cap
    // displacement establishes D=0; the bottom map supplies a second check.
    let mut equal_horizontal_maps = 0;
    for id in &other_ring {
        let before = original_by_id.get(id).unwrap();
        let after = treated_by_id.get(id).unwrap();
        for upper in [false, true] {
            let certificate = VolumeInterface {
                first: BoundaryRegion::whole(before, 2, upper).unwrap(),
                second: BoundaryRegion::whole(after, 2, upper).unwrap(),
                orientation: Orientation {
                    swap: false,
                    flip_first: false,
                    flip_second: false,
                },
            }
            .compare(before, after)
            .unwrap_or_else(|error| {
                panic!("other-ring parent {id}, upper={upper}: horizontal map changed: {error:?}")
            });
            equal_horizontal_maps += 1;
            println!("other_ring_parent={id}: horizontal_map upper={upper} exact_equal=true compared_cells={}",
                certificate.compared_cells);
        }
    }
    assert_eq!(equal_horizontal_maps, 2 * other_ring.len());
    println!("other_hole_exactly_unchanged_horizontal_maps={equal_horizontal_maps}");
}
