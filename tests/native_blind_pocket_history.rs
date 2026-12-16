use num_rational::BigRational;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::section_patches::CircularBlindPocket;
use solidcraft_trivariate::section_patches::{
    reference_from_json, reference_json, verified_revision, BlindPocketRequest, CapPick,
    NativeFeature, PocketConstruction, PocketEntry, PocketFrame,
};
use std::fs;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

type Q = BigRational;
static NEXT_AUDIT_DIR: AtomicUsize = AtomicUsize::new(0);

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn measure(n: i128, d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: d,
    }
}

fn recipe() -> Json {
    let points = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let spans = (0..4)
        .map(|i| {
            let a = points[i];
            let b = points[(i + 1) % points.len()];
            vec![[a[0], a[1], 1.0], [b[0], b[1], 1.0]]
        })
        .collect::<Vec<_>>();
    solidcraft_trivariate::section_patches::section_recipe_from_spans(
        &spans,
        &["e0", "e1", "e2", "e3"].map(str::to_owned),
        8.0,
        "stock",
    )
    .unwrap()
}

fn frame() -> PocketFrame {
    PocketFrame {
        origin: [q(0, 1), q(0, 1), q(0, 1)],
        x_axis: [q(1, 1), q(0, 1), q(0, 1)],
        y_axis: [q(0, 1), q(1, 1), q(0, 1)],
        normal: [q(0, 1), q(0, 1), q(1, 1)],
    }
}

fn request(feature: &NativeFeature, depth: Q) -> BlindPocketRequest {
    let body = feature.body();
    let face_regions = body.split_edge_face_regions().unwrap();
    let entry_ordinal = face_regions
        .iter()
        .position(|index| {
            body.boundary_regions[*index]
                .lineage
                .field("role")
                .and_then(Json::text)
                == Ok("cap_end")
        })
        .unwrap();
    let entry_face_identity = feature
        .entry_face_identity_for_host_ordinal(entry_ordinal)
        .unwrap();
    BlindPocketRequest {
        pocket: CircularBlindPocket {
            contour: "pocket-a".into(),
            operation_id: "pocket-a-op".into(),
            entity: "circle-a".into(),
            centre: [q(5, 1), q(5, 1)],
            radius: q(2, 1),
            depth,
            entry: PocketEntry::Upper,
        },
        frame: frame(),
        sketch_feature: "sketch-a".into(),
        entities: vec!["circle-a".into()],
        host_entry_face: format!("{{\"name\":\"F3:face:{entry_ordinal}\",\"anchor\":\"stable\"}}"),
        entry_face_identity,
        entry_region: None,
        target_parent_hint: None,
    }
}

#[test]
fn pocket_definition_persists_and_rim_replays_after_depth_replacement() {
    let mut feature = NativeFeature::new("native-pocket-history-a".into(), recipe()).unwrap();
    let mut first_request = request(&feature, q(2, 1));
    first_request.entry_region = Some("stale-entry-region".into());
    first_request.target_parent_hint = Some("stale-parent-identity".into());
    let first = feature.blind_pocket(first_request).unwrap();
    assert_eq!(first.construction, PocketConstruction::CompactCoons);
    assert_eq!(feature.body().parents.len(), 5);
    assert_ne!(first.target_parent, "stale-parent-identity");
    let saved_request = feature.edits()[first.index]
        .operation
        .blind_pocket()
        .unwrap()
        .clone();
    assert!(saved_request.entry_region.is_some());
    assert_ne!(
        saved_request.entry_region.as_deref(),
        Some("stale-entry-region")
    );
    assert!(saved_request.target_parent_hint.is_some());
    assert_eq!(
        feature
            .body()
            .boundary_regions
            .iter()
            .filter(|region| region.feature == "feature/pocket-a/floor"
                && region.lineage.field("role").and_then(Json::text) == Ok("blind_floor"))
            .count(),
        1
    );

    feature
        .cap_edit(
            "pocket-a",
            true,
            EdgeOperation::Fillet {
                radius_mm: measure(1, 8),
            },
        )
        .unwrap();
    let before_reopen = feature.body().clone();
    let (text, revision) = feature.revision();
    assert!(!text.contains("compact_coons"));
    assert!(!text.contains("regular_nine"));
    let reference = reference_from_json(&reference_json(
        "native-pocket-history-a",
        &revision,
        Some(4),
    ))
    .unwrap();
    let mut reopened = verified_revision(&text, &reference).unwrap();
    assert_eq!(reopened.body(), &before_reopen);
    assert_eq!(reopened.edits().len(), 2);
    assert_eq!(reopened.edits(), feature.edits());

    let mut changed_request = saved_request;
    let mut invalid_depth = changed_request.clone();
    invalid_depth.pocket.depth = q(8, 1);
    let before_invalid_replace = reopened.revision();
    assert_eq!(
        reopened
            .replace_blind_pocket("pocket-a", invalid_depth)
            .unwrap_err(),
        "blind_pocket_depth_outside_parent"
    );
    assert_eq!(reopened.revision(), before_invalid_replace);
    let by_tree = reopened
        .with_design_lengths(1, &[3_000_000, 2_000_000])
        .unwrap();
    changed_request.pocket.depth = q(3, 1);
    reopened
        .replace_blind_pocket("pocket-a", changed_request.clone())
        .unwrap();
    assert_eq!(reopened.edits().len(), 2);
    assert!(reopened.edits()[1].operation.cap().is_some());

    let mut direct = NativeFeature::new("native-pocket-history-b".into(), recipe()).unwrap();
    let direct_request = request(&direct, q(3, 1));
    direct.blind_pocket(direct_request).unwrap();
    direct
        .cap_edit(
            "pocket-a",
            true,
            EdgeOperation::Fillet {
                radius_mm: measure(1, 8),
            },
        )
        .unwrap();
    assert_eq!(by_tree.body(), direct.body());
    assert_eq!(reopened.body(), direct.body());
    assert_eq!(reopened.definition_body().unwrap(), *reopened.body());

    let (revised, revised_digest) = reopened.revision();
    let revised_ref = reference_from_json(&reference_json(
        "native-pocket-history-a",
        &revised_digest,
        Some(4),
    ))
    .unwrap();
    let final_read = verified_revision(&revised, &revised_ref).unwrap();
    assert_eq!(final_read.body(), reopened.body());
    assert!(final_read.body().boundary_regions.iter().any(|region| {
        region.feature == "feature/pocket-a/floor"
            && region.lineage.field("role").and_then(Json::text) == Ok("blind_floor")
    }));
}

#[test]
fn invalid_entry_face_refuses_without_changing_the_feature() {
    let mut feature = NativeFeature::new("native-pocket-history-c".into(), recipe()).unwrap();
    let before = feature.revision();
    let mut bad = request(&feature, q(2, 1));
    bad.entry_face_identity = "not-a-design-face".into();
    assert_eq!(
        feature.blind_pocket(bad).unwrap_err(),
        "blind_pocket_entry_region_not_found"
    );
    assert_eq!(feature.revision(), before);
}

#[test]
fn blind_pocket_cap_wall_edge_resolves_to_its_native_contour() {
    let mut feature = NativeFeature::new("native-pocket-cap-pick".into(), recipe()).unwrap();
    let pocket_request = request(&feature, q(2, 1));
    feature.blind_pocket(pocket_request).unwrap();
    let body = feature.body();
    let faces = body.split_edge_face_regions().unwrap();
    let role = |index: usize| {
        body.boundary_regions[faces[index]]
            .lineage
            .field("role")
            .and_then(Json::text)
    };
    let cap_end = (0..faces.len())
        .find(|&index| role(index) == Ok("cap_end"))
        .unwrap();
    let blind_wall = (0..faces.len())
        .find(|&index| role(index) == Ok("blind_wall"))
        .unwrap();

    assert_eq!(
        feature
            .pick_resolver()
            .unwrap()
            .resolve_cap([cap_end, blind_wall])
            .unwrap(),
        CapPick {
            contour: "pocket-a".into(),
            upper: true,
            entity: "circle-a".into(),
        }
    );
}

#[test]
fn floor_arc_picks_keep_their_own_pocket_and_cap_polarity() {
    for entry in [PocketEntry::Upper, PocketEntry::Lower] {
        let mut feature = NativeFeature::new("pick-floor".into(), recipe()).unwrap();
        let mut req = request(&feature, q(3, 1));
        if entry == PocketEntry::Lower {
            let body = feature.body();
            let lower = body
                .split_edge_face_regions()
                .unwrap()
                .iter()
                .position(|&i| {
                    body.boundary_regions[i]
                        .lineage
                        .field("role")
                        .and_then(Json::text)
                        == Ok("cap_start")
                })
                .unwrap();
            req.entry_face_identity = feature.entry_face_identity_for_host_ordinal(lower).unwrap();
            req.pocket.entry = entry;
        }
        feature.blind_pocket(req).unwrap();
        let body = feature.body();
        let map = body.split_edge_face_regions().unwrap();
        let faces = |role: &str| {
            map.iter()
                .enumerate()
                .filter_map(|(i, &r)| {
                    (body.boundary_regions[r]
                        .lineage
                        .field("role")
                        .and_then(Json::text)
                        == Ok(role))
                    .then_some(i)
                })
                .collect::<Vec<_>>()
        };
        let resolver = feature.pick_resolver().unwrap();
        let floor = faces("blind_floor")[0];
        let upper = entry == PocketEntry::Lower;
        let opening = faces(if upper { "cap_start" } else { "cap_end" })[0];
        let walls = faces("blind_wall");
        assert_eq!(walls.len(), 4);
        for wall in walls {
            for pair in [[wall, floor], [floor, wall]] {
                let pick = resolver.resolve_pocket_floor(pair).unwrap().unwrap();
                assert_eq!(pick.contour, "pocket-a");
                assert_eq!(pick.upper, upper);
                assert_eq!(pick.centre_mm, [5., 5., if upper { 3. } else { 5. }]);
                assert_eq!(pick.radius_mm, 2.);
            }
            assert!(resolver
                .resolve_pocket_floor([opening, wall])
                .unwrap()
                .is_none());
        }
        assert!(resolver
            .resolve_pocket_floor([opening, floor])
            .unwrap()
            .is_none());
    }
}

#[test]
fn cli_audit_reports_blind_pocket_operation_kind() {
    let mut feature = NativeFeature::new("native-pocket-cli-audit".into(), recipe()).unwrap();
    let pocket_request = request(&feature, q(2, 1));
    feature.blind_pocket(pocket_request).unwrap();
    let (revision, _) = feature.revision();

    let directory = std::env::temp_dir().join(format!(
        "native-blind-pocket-audit-{}-{}",
        std::process::id(),
        NEXT_AUDIT_DIR.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&directory).unwrap();
    let revision_path = directory.join("native-feature.json");
    let step_path = directory.join("native-feature.step");
    fs::write(&revision_path, revision).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_solidcraft-trivariate"))
        .args([
            "audit-native-feature",
            revision_path.to_str().unwrap(),
            step_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report =
        solidcraft_trivariate::json::parse(std::str::from_utf8(&output.stdout).unwrap()).unwrap();
    let operations = report.field("operations").unwrap().items().unwrap();
    assert_eq!(operations.len(), 1);
    assert_eq!(operations[0].text(), Ok("blind_pocket (local_replacement)"));
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn host_face_resolver_rejects_non_cap_and_unknown_ordinals() {
    let feature = NativeFeature::new("native-pocket-history-d".into(), recipe()).unwrap();
    let body = feature.body();
    let face_regions = body.split_edge_face_regions().unwrap();
    let side = face_regions
        .iter()
        .position(|index| {
            body.boundary_regions[*index]
                .lineage
                .field("role")
                .and_then(Json::text)
                == Ok("lateral")
        })
        .unwrap();
    assert_eq!(
        feature
            .entry_face_identity_for_host_ordinal(side)
            .unwrap_err(),
        "blind_pocket_entry_face_not_cap"
    );
    assert_eq!(
        feature
            .entry_face_identity_for_host_ordinal(face_regions.len())
            .unwrap_err(),
        "blind_pocket_host_face_ordinal_unknown"
    );
}

#[test]
fn circular_floor_chamfer_composes_with_opening_fillet_and_replays() {
    let mut feature = NativeFeature::new("floor-chamfer".into(), recipe()).unwrap();
    let req = request(&feature, q(2, 1));
    let first = feature.blind_pocket(req).unwrap();
    let mut req = feature.edits()[first.index]
        .operation
        .blind_pocket()
        .unwrap()
        .clone();
    feature
        .cap_edit(
            "pocket-a",
            true,
            EdgeOperation::Fillet {
                radius_mm: measure(1, 8),
            },
        )
        .unwrap();
    let chamfer = EdgeOperation::Chamfer {
        setback_first_mm: measure(1, 4),
        setback_second_mm: measure(1, 4),
    };
    let opening = feature.body().clone();
    feature.cap_edit("pocket-a", false, chamfer).unwrap();
    assert_eq!(feature.body().parents.len(), 5);
    assert_eq!(feature.body().interfaces, opening.interfaces);
    feature.body().export_step_split_edges().unwrap();
    assert_eq!(feature.definition_body().unwrap(), *feature.body());
    let saved = NativeFeature::from_json(&feature.to_json()).unwrap();
    assert_eq!(saved.body(), feature.body());
    let orig = feature.revision();
    let too_large = EdgeOperation::Chamfer {
        setback_first_mm: measure(2, 1),
        setback_second_mm: measure(2, 1),
    };
    assert!(feature.cap_edit("pocket-a", false, too_large).is_err());
    assert_eq!(orig, feature.revision());
    req.pocket.depth = q(3, 2);
    feature.replace_blind_pocket("pocket-a", req).unwrap();
    assert_eq!(feature.definition_body().unwrap(), *feature.body());
}
