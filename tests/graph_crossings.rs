//! Geometric crossing of rational graphs. No host or field approximation.
#[path = "references/orthogonal_material.rs"]
mod lattice;
#[path = "references/graph_material.rs"]
mod material;
#[allow(dead_code)]
#[path = "references/orthogonal_crossings.rs"]
mod reference;
#[path = "references/graph_sketch.rs"]
mod sketch;

use reference::*;
use sketch::*;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::NativeFeature,
};

fn named() -> [Part; 5] {
    [combined(), staggered(), twin(), series(), split_floor()]
}

fn check(part: &Part, bends: Bends) {
    let flat = material::reference(part);
    for p in COPIES {
        let f = compile(part, p, bends).unwrap_or_else(|e| panic!("{part:?} {p:?} {bends:?}: {e}"));
        material::verify(part, bends, p, &flat, f.body());
    }
}

#[test]
fn seam_across_degree_change() {
    let part = staggered();
    let flat = material::reference(&part);
    let f = compile(&part, BASE, STRONG).unwrap();
    let degrees = material::seams(&part, &flat, f.body());
    let seam = &degrees[&(part.id("well-0-back"), part.id("slot-back"))];
    assert!(
        seam.len() > 1,
        "the second well must change the common denominator"
    );
    material::verify(&part, STRONG, BASE, &flat, f.body());
}

#[test]
fn curved_meets_curved() {
    for part in named() {
        check(&part, STRONG);
    }
}

#[test]
fn generated_curved_crossings() {
    let designs = generate();
    assert!(designs.len() >= 50);
    for (i, mut part) in designs.into_iter().enumerate() {
        if part.wells.len() == 1 {
            let x = part.wells[0][1] + 2;
            part.wells.push([x, x + 4, 2, part.depth + 3]);
            part.side[1] = x + 6;
            part.size[0] = x + 8;
        }
        let bends = Bends {
            wall: 1 + (i % 2) as i64,
            side: 1 + (i % 3) as i64,
            weight: 1 + (i % 4) as i64,
        };
        check(&part, bends);
    }
}

#[path = "references/graph_step.rs"]
mod exchange;

#[path = "counterexamples/graph_inputs.rs"]
mod invalid;

fn selection(part: &Part, f: &NativeFeature) {
    let (_, picker) = f.step_and_pick_resolver().unwrap();
    let b = f.body();
    let regions = b.split_edge_face_regions().unwrap();
    let ordinal = |tag: &str| {
        regions
            .iter()
            .position(|&i| {
                b.boundary_regions[i]
                    .lineage
                    .field("sketch_entity_id")
                    .and_then(Json::text)
                    == Ok(&part.id(tag))
            })
            .expect("missing source")
    };
    let front = ordinal("stock-front");
    let curved = ordinal("slot-back");
    let (_, req) = f.transverse_profile(&part.id("slot")).unwrap();
    assert_eq!(
        f.lateral_entry_for_host_ordinal(front).unwrap(),
        req.entry_face_identity
    );
    assert_eq!(
        picker.transverse_opening(f, [front, curved]),
        Some(req.contour.as_str())
    );
    assert_eq!(
        picker.transverse_opening(f, [ordinal("stock-back"), curved]),
        None
    );
}

#[test]
fn replay_selection_and_reversible_edits() {
    let part = combined();
    for p in COPIES {
        let f = compile(&part, p, STRONG).unwrap();
        let original = f.revision();
        let g = NativeFeature::from_json(&parse(&original.0).unwrap()).unwrap();
        assert_eq!(original, g.revision());
        selection(&part, &g);
        // Separate full homogeneous determinant check on each extracted cell.
        assert_eq!(&g.regular_analysis_parents().unwrap(), g.body());
        let rows = g.design_rows().unwrap();
        for k in 0..2 {
            let mut changed = part.clone();
            let dim = if k == 0 {
                &mut changed.size[2]
            } else {
                &mut changed.depth
            };
            let unit = rows[k].ticks[0] / i128::from(*dim);
            *dim += 1;
            let edit = g
                .with_design_lengths(k, &[unit * i128::from(*dim)])
                .unwrap();
            let saved = NativeFeature::from_json(&edit.to_json()).unwrap();
            assert_eq!(saved.body().interfaces, g.body().interfaces);
            let flat = material::reference(&changed);
            material::verify(&changed, STRONG, p, &flat, saved.body());
            selection(&changed, &saved);
            assert_eq!(
                saved
                    .with_design_lengths(k, &rows[k].ticks)
                    .unwrap()
                    .revision(),
                original
            );
        }
    }
}
