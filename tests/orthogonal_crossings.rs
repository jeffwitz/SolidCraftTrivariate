//! Integration of a complete, explicitly requested crossing, without a host.
#[path = "references/orthogonal_crossings.rs"]
mod reference;
use reference::*;
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
};

fn check_selection(part: &Part, f: &NativeFeature) {
    let (step, picker) = f.step_and_pick_resolver().unwrap();
    assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    assert_eq!(step.matches("CLOSED_SHELL(").count(), 1);
    let b = f.body();
    let regions = b.split_edge_face_regions().unwrap();
    let source = |role: &str, id: &str| {
        regions
            .iter()
            .position(|&i| {
                let face = &b.boundary_regions[i];
                face.lineage.field("role").and_then(Json::text) == Ok(role)
                    && face.lineage.field("sketch_entity_id").and_then(Json::text) == Ok(id)
            })
            .expect("owner missing from presentation")
    };
    let entry = source("lateral", &part.id("stock-front"));
    let other = source("lateral", &part.id("stock-back"));
    let slot = source("pocket_wall", &part.id("slot-left"));
    let (_, req) = f.transverse_profile(&part.id("slot")).unwrap();
    assert_eq!(
        f.lateral_entry_for_host_ordinal(entry).unwrap(),
        req.entry_face_identity
    );
    assert_eq!(
        picker.transverse_opening(f, [entry, slot]),
        Some(req.contour.as_str())
    );
    assert_eq!(picker.transverse_opening(f, [other, slot]), None);
}

#[path = "regressions/orthogonal_edit.rs"]
mod edit;

#[test]
fn replay_edit_and_exchange() {
    let part = twin();
    for p in COPIES {
        let f = part.compile(p).unwrap();
        let b = f.body();
        assert!(f.section().body().is_err());
        assert!(f.sweep_view(usize::MAX).is_none());
        assert!(b.parents.iter().any(|parent| parent.shape[2] > 2));
        let (text, digest) = f.revision();
        let g = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
        assert_eq!(g.revision(), (text, digest));
        assert_eq!(g.body(), &NurbsBody::from_json(&b.to_json()).unwrap());
        assert_eq!(&g.regular_analysis_parents().unwrap(), b);
        check_selection(&part, &g);
        let rows = g.design_rows().unwrap();
        let unit = rows[1].ticks[0] / part.depth as i128;
        for (i, new) in [(0, 13), (1, 13)] {
            let edited = g.with_design_lengths(i, &[new * unit]).unwrap();
            assert_ne!(edited.body(), b);
            assert_eq!(edited.body().interfaces, b.interfaces);
            let mut changed = part.clone();
            if i == 0 {
                changed.size[2] = new as i64;
            } else {
                changed.depth = new as i64;
            }
            oracle::verify(&changed, p, edited.body());
            check_selection(&changed, &edited);
            let saved = NativeFeature::from_json(&edited.to_json()).unwrap();
            check_selection(&changed, &saved);
            assert_eq!(
                saved
                    .with_design_lengths(i, &rows[i].ticks)
                    .unwrap()
                    .revision()
                    .1,
                g.revision().1
            );
        }
    }
}

#[test]
fn polynomial_support_reaction() {
    use solidcraft_trivariate::mechanical_job::{
        solve_certified_polynomial_native, SingularQuadrature,
    };
    let job = parse(include_str!("references/orthogonal_pressure.json")).unwrap();
    for part in [twin(), series(), split_floor()] {
        for p in COPIES {
            let feature = part.compile(p).unwrap();
            let result = solve_certified_polynomial_native(
                &feature.to_json(),
                &job,
                SingularQuadrature::Auto,
                false,
            )
            .unwrap();
            for (key, sign) in [("applied_force_n", -1.), ("reaction_force_n", 1.)] {
                let z = result.field(key).unwrap().items().unwrap()[2]
                    .number::<f64>()
                    .unwrap();
                let expected = sign * (part.area() * p.scale * p.scale) as f64;
                assert!((z - expected).abs() < 1e-7, "{key} {z} vs {expected}");
            }
        }
    }
}

#[path = "references/orthogonal_material.rs"]
mod oracle;

#[test]
fn exact_material_and_oriented_owners() {
    let part = twin();
    let f = part.compile(BASE).unwrap();
    oracle::verify(&part, BASE, f.body());
}

#[test]
fn generated_crossings() {
    let random = generate();
    assert!(random.len() >= 50);
    for part in random.into_iter().chain([twin(), series(), split_floor()]) {
        let mut signature = None;
        for p in COPIES.into_iter().chain([
            Placement {
                frame: [-1, 0, 1],
                ..BASE
            },
            Placement {
                frame: [0, -1, 1],
                ..BASE
            },
        ]) {
            let f = part
                .compile(p)
                .unwrap_or_else(|e| panic!("{part:?} {p:?}: {e}"));
            let b = f.body();
            oracle::verify(&part, p, b);
            let topology = (b.interfaces.clone(), b.boundary_regions.clone());
            assert_eq!(&topology, signature.get_or_insert_with(|| topology.clone()));
        }
    }
}

#[path = "counterexamples/orthogonal_inputs.rs"]
mod invalid;

#[test]
fn no_prefix_no_fallback_no_mutation() {
    let part = twin();
    let mut feature = part.compile(BASE).unwrap();
    let original = feature.revision();
    let rows = feature.design_rows().unwrap();
    let unit = rows[1].ticks[0] / part.depth as i128;
    for (i, n) in [
        (0, 8),
        (0, 600),
        (1, 5),
        (1, 10),
        (1, 17),
        (1, 20),
        (1, 19),
        (1, 9),
    ] {
        assert!(
            feature.with_design_lengths(i, &[n * unit]).is_err(),
            "accepted {i}:{n}"
        );
        assert_eq!(feature.revision(), original);
    }
    let (_, req) = part.inputs(BASE);
    assert!(feature.set_transverse_profile(req).is_err());
    assert_eq!(feature.revision(), original);
    for k in ["context", "body_digest", "body", "section", "edits"] {
        let mut invalid = feature.to_json();
        let v = fields(&mut invalid).get_mut(k).unwrap();
        match k {
            "edits" => {
                let Json::Array(edits) = v else {
                    unreachable!()
                };
                fields(&mut edits[0]).insert("changed".into(), Json::Array(vec![]));
            }
            "body" => {
                let Json::Array(regions) = fields(v).get_mut("boundary_regions").unwrap() else {
                    unreachable!()
                };
                fields(&mut regions[0]).insert("feature".into(), Json::String("wrong".into()));
            }
            "section" => {
                fields(v).insert("replay".into(), Json::Bool(false));
            }
            _ => *v = Json::String("other".into()),
        }
        assert!(NativeFeature::from_json(&invalid).is_err(), "accepted {k}");
    }
    let replacement = feature
        .with_design_lengths(1, &[13 * unit])
        .unwrap()
        .to_json();
    let mut stale = feature.to_json();
    for key in ["body", "body_digest"] {
        fields(&mut stale).insert(key.into(), replacement.field(key).unwrap().clone());
    }
    assert!(NativeFeature::from_json(&stale).is_err());
    assert_eq!(feature.revision(), original);
}

#[test]
fn closed_quality_limit_and_distinct_connectivity_refusal() {
    // One unit separates the slot from the first well in X. At a top
    // clearance of 50 units the longest/shortest ratio is exactly 50.
    let part = twin();
    for p in COPIES {
        let feature = part.compile(p).unwrap();
        let tick_unit = feature.design_rows().unwrap()[0].ticks[0] / part.size[2] as i128;
        let limit = (part.side[3] + 50) as i128 * tick_unit;
        let accepted = feature.with_design_lengths(0, &[limit]).unwrap();
        let saved = accepted.revision();
        assert_eq!(
            accepted.with_design_lengths(0, &[limit + 1]).unwrap_err(),
            "orthogonal span fails closed shape bound"
        );
        assert_eq!(saved, accepted.revision());

        // The floor passes through the back of a well. Both solids are
        // admissible independently but the edit cannot preserve incidence.
        let mut other = part.clone();
        other.depth = part.wells[0][3] - 1;
        let fresh = other.compile(p).unwrap();
        oracle::verify(&other, p, fresh.body());
        let original = feature.revision();
        assert_eq!(
            feature
                .with_design_lengths(1, &[other.depth as i128 * tick_unit])
                .unwrap_err(),
            "orthogonal edit changes connectivity or ownership"
        );
        assert_eq!(original, feature.revision());
    }
}
