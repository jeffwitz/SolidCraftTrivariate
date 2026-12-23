//! Restart the library in a separate process: no in-memory token can survive.
use super::*;
use solidcraft_trivariate::section_patches::{
    dimensions, reference_from_json, reference_json, revision_path, verified_revision,
    NativeFeature,
};
use std::{fs, path::Path, process::Command};

fn save(dir: &Path, f: &NativeFeature) -> Json {
    let (text, id) = f.revision();
    let path = dir.join(revision_path(f.uuid(), &id));
    assert!(!path.exists());
    fs::write(&path, &text).unwrap();
    assert_eq!(fs::read_to_string(path).unwrap(), text);
    reference_json(f.uuid(), &id, Some(91))
}
fn load(dir: &Path, r: &Json) -> NativeFeature {
    let rf = reference_from_json(r).unwrap();
    let text = fs::read_to_string(dir.join(revision_path(&rf.uuid, &rf.revision))).unwrap();
    let feature = verified_revision(&text, &rf).unwrap();
    assert_eq!(feature.revision(), (text, rf.revision));
    feature
}
fn policy(v: &Json) -> &Json {
    v.field("section").unwrap().field("replay").unwrap()
}
fn stock(h: i64) -> Json {
    recipe(&vec![[0, 0], [4, 0], [4, 12], [0, 12]], &[], h, ID)
}

#[test]
fn restart_preserves_the_nonoptimal_grid_and_undo_redo() {
    const KEY: &str = "SOLIDCRAFT_RESTART_TEST_DIRECTORY";
    if let Some(dir) = std::env::var_os(KEY) {
        let dir = Path::new(&dir);
        let initial = parse(&fs::read_to_string(dir.join("first")).unwrap()).unwrap();
        let mut f = load(dir, &initial);
        assert_eq!(f.section().recipe().unwrap(), stock(300));
        assert!(f.is_locked_section());
        let before = f.revision();
        assert!(f.edit_locked_section(stock(401)).is_err());
        assert_eq!(before, f.revision());
        f.edit_locked_section(stock(160)).unwrap();
        assert_eq!(
            policy(&f.to_json())
                .field("axial")
                .unwrap()
                .number::<usize>(),
            Ok(2)
        );
        let reference = save(dir, &f);
        fs::write(dir.join("second"), reference.to_string()).unwrap();
        return;
    }
    let dir = std::env::temp_dir().join(format!("solidcraft-locked-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let first = save(
        &dir,
        &NativeFeature::compile_locked_section("locked-stock".into(), stock(300)).unwrap(),
    );
    fs::write(dir.join("first"), first.to_string()).unwrap();
    let status = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "persistence::restart_preserves_the_nonoptimal_grid_and_undo_redo",
        ])
        .env(KEY, &dir)
        .status()
        .unwrap();
    assert!(status.success());
    let second = parse(&fs::read_to_string(dir.join("second")).unwrap()).unwrap();
    assert_ne!(first, second);
    let undo = load(&dir, &first);
    let mut redo = load(&dir, &second);
    replay::scale_z(undo.body(), redo.body(), 300, 160);
    assert_eq!(
        plan_with_bridges(&stock(160)).unwrap().refined.report.axial,
        1
    );
    assert_eq!(redo.definition_body().unwrap(), *redo.body());
    assert_eq!(redo.body().parents[0].shape[2], 3);
    assert_eq!(redo.design_rows().unwrap().len(), 1);
    let original = undo.design_rows().unwrap();
    let via_tree = redo.with_design_lengths(0, &original[0].ticks).unwrap();
    assert_eq!(via_tree.body(), undo.body());
    assert!(dimensions::dimensions(&redo).is_err());
    assert!(dimensions::replay(&redo, parse("{}").unwrap()).is_err());
    assert!(redo.regular_analysis_parents().is_err());
    redo.edit_locked_section(stock(300)).unwrap();
    assert_eq!(undo.revision(), redo.revision());
    assert_ne!(redo.revision(), load(&dir, &second).revision());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn every_proposal_reopens_with_its_own_wall_identities() {
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let holes = [
        vec![[20, 24], [54, 16], [43, 47]],
        vec![[92, 17], [123, 16], [103, 43]],
        vec![[52, 78], [70, 51], [88, 74]],
    ];
    let notch = vec![
        [0, 0],
        [144, 0],
        [144, 96],
        [86, 96],
        [86, 47],
        [58, 47],
        [58, 96],
        [0, 96],
    ];
    let pair = [
        vec![[17, 47], [43, 47], [43, 79], [17, 79]],
        vec![[101, 50], [127, 50], [127, 82], [101, 82]],
    ];
    let chord = [
        vec![[76, 85], [58, 85], [58, 78], [69, 78], [69, 61], [76, 61]],
        vec![[7, 45], [7, 23], [12, 23], [12, 40], [19, 40], [19, 45]],
    ];
    let extension = [vec![
        [110, 37],
        [126, 37],
        [126, 42],
        [115, 42],
        [115, 57],
        [110, 57],
    ]];
    for motion in [ID, [3, 4, 5, -11, 53]] {
        for (old, source) in [
            (recipe(&stock, &[], 23, motion), "rays"),
            (recipe(&notch, &pair, 19, motion), "slide"),
            (recipe(&stock, &chord, 27, motion), "chord"),
            (recipe(&stock, &extension, 26, motion), "extension"),
            (recipe(&stock, &holes, 23, motion), "host"),
            (witness(PLATE, motion), "bridge"),
        ] {
            let saved = NativeFeature::compile_locked_section("perforated".into(), old.clone())
                .unwrap_or_else(|e| panic!("{source}: {e}"))
                .to_json();
            assert_eq!(policy(&saved).field("source").unwrap().text(), Ok(source));
            assert_eq!(saved.field("section").unwrap().field("base").unwrap(), &old);
            let mut f = NativeFeature::from_json(&saved).unwrap();
            assert_eq!(f.body(), &f.definition_body().unwrap());
            let mut shifted = old.clone();
            reindex(&mut shifted, 1, true);
            f.edit_locked_section(shifted).unwrap();
            assert_eq!(f.body().to_json(), *saved.field("body").unwrap());
            let mut restored = NativeFeature::from_json(&f.to_json()).unwrap();
            restored.edit_locked_section(old).unwrap();
            assert_eq!(restored.to_json(), saved);
            assert!(restored.body().export_step_split_edges().is_ok());
        }
    }
}
fn at<'a>(mut data: &'a mut Json, path: &str) -> &'a mut Json {
    for key in path.split('/') {
        data = match data {
            Json::Object(map) => map.get_mut(key).unwrap(),
            Json::Array(v) => &mut v[key.parse::<usize>().unwrap()],
            _ => panic!("missing {path}"),
        };
    }
    data
}

#[test]
fn untrusted_revision_cannot_substitute_correspondence_or_replan() {
    use solidcraft_trivariate::digest::sha256_hex;
    let design = witness(PLATE, ID);
    let original =
        NativeFeature::compile_locked_section("immutable".into(), design.clone()).unwrap();
    let saved = original.to_json();
    let (text, id) = original.revision();
    let mut rf = reference_from_json(&reference_json(original.uuid(), &id, None)).unwrap();
    let mut refused = |input: &Json| {
        // Both outer revision and inner body digests must match even for
        // the negative controls. Reject the contents, not a stale checksum.
        let mut forged = input.clone();
        let digest = sha256_hex(forged.field("body").unwrap().to_string().as_bytes());
        *at(&mut forged, "body_digest") = Json::String(digest);
        let wire = forged.to_string();
        assert_ne!(wire, text);
        rf.revision = sha256_hex(wire.as_bytes());
        assert!(verified_revision(&wire, &rf).is_err());
    };
    for (path, bad) in [
        ("context", r#""unsupported""#),
        ("section/replay", "null"),
        ("section/base/height_mm", "99"),
        (
            "section/replay/context",
            r#""polygonal-section:locked-charts-v2""#,
        ),
        ("section/replay/anchor", r#""foreign""#),
        ("section/replay/source", r#""unknown""#),
        ("section/replay/grade", r#""C""#),
        ("section/replay/definition", r#""stale""#),
        ("section/replay/walls/0/operation", r#""other""#),
        ("section/replay/walls/1/contour", r#""foreign""#),
        ("section/replay/walls/1/pieces/0/0", r#""forged""#),
        ("section/replay/walls/0/pieces/0/1", "[1,5]"),
        ("section/replay/walls/1/pieces/0/2", "[1,2]"),
        ("section/replay/walls/1/pieces/0/2", "[2,2]"),
        ("section/replay/walls/1/pieces/0/2", "[1,0]"),
        ("section/replay/charts/0", "[0,1,1,3]"),
        ("section/replay/charts/0", "[0,1,2,999999]"),
        ("section/replay/cuts/0/1", "[[100000,1],[-100000,1]]"),
        ("section/replay/cuts", "[]"),
        ("section/replay/designated", "[[[12345,1],[0,1]]]"),
        ("section/replay/axial", "0"),
        ("section/replay/axial", "3"),
        ("section/replay/axial", "18446744073709551615"),
        ("section/replay/parents/0/parent", r#""absent""#),
        ("section/replay/parents/0/u", "[]"),
        ("section/replay/parents/0/u", "[1,1]"),
        ("section/replay/parents/0/v", "[0]"),
        ("section/replay/parents/0/u", "[32]"),
        ("section/replay/parents/0/v", "[2]"),
        ("section/treatments", "[{}]"),
        ("edits", "[{}]"),
        ("body/interfaces", "[]"),
        ("body/parents/0/controls/0/3", "0"),
        ("body/parents/0/knots/0", "[]"),
        ("body/boundary_regions/0/lineage", "null"),
    ] {
        let mut forged = saved.clone();
        *at(&mut forged, path) = parse(bad).unwrap();
        refused(&forged);
    }
    for (dst, src) in [
        ("cuts/1", "cuts/0"),
        ("parents/1/parent", "parents/0/parent"),
        ("cuts/0/0", "cuts/0/1"),
    ] {
        let mut forged = saved.clone();
        let node = at(&mut forged, "section/replay");
        *at(node, dst) = at(node, src).clone();
        refused(&forged);
    }
    for n in [256, 257] {
        let mut forged = saved.clone();
        for dir in ["u", "v"] {
            *at(&mut forged, &format!("section/replay/parents/0/{dir}")) =
                Json::Array(vec![parse("16").unwrap(); n]);
        }
        refused(&forged);
    }
    assert_eq!(text, original.revision().0);
    assert!(verified_revision(&text, &rf).is_err());
    let mut reloaded = NativeFeature::from_json(&saved).unwrap();
    let mut blind = design.clone();
    *at(&mut blind, "operations/0/z_interval_mm/1") = parse("1").unwrap();
    let mut reordered = design.clone();
    let Json::Array(ops) = at(&mut reordered, "operations") else {
        unreachable!()
    };
    ops.reverse();
    for job in [blind, reordered, stock(300)] {
        assert!(reloaded.edit_locked_section(job).is_err());
        assert_eq!(text, reloaded.revision().0);
    }
    let mut legacy = NativeFeature::new("legacy".into(), stock(10)).unwrap();
    let old = legacy.revision();
    legacy = NativeFeature::from_json(&legacy.to_json()).unwrap();
    assert!(!legacy.is_locked_section());
    assert!(legacy.edit_locked_section(stock(11)).is_err());
    assert_eq!(legacy.revision(), old);
}

pub(super) fn check_generated(
    old: &Json,
    edited: &Json,
    excessive: Json,
    a: &NurbsBody,
    b: &NurbsBody,
) {
    let load = |f: &NativeFeature| {
        let (text, id) = f.revision();
        let rf = reference_from_json(&reference_json(f.uuid(), &id, Some(21))).unwrap();
        let loaded = verified_revision(&text, &rf).unwrap();
        assert_eq!(loaded.revision(), (text, id));
        loaded
    };
    let first = NativeFeature::compile_locked_section("generated".into(), old.clone()).unwrap();
    let mut next = load(&first);
    assert_eq!(next.body(), a);
    next.edit_locked_section(edited.clone()).unwrap();
    let mut after = load(&next);
    assert_eq!(after.body(), b);
    assert_eq!(
        after.edit_locked_section(excessive),
        Err("locked section edit refused: retained grid cannot certify the volume condition limit")
    );
    assert_eq!(after.revision(), next.revision());
    after.edit_locked_section(old.clone()).unwrap();
    assert_eq!(after.revision(), first.revision());
}
