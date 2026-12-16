//! S4.2: typed native history (cap treatments and local through cuts),
//! persisted in a sidecar revision and replayed after a replacement of the
//! first operation.

use num_rational::BigRational;
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    reference_from_json, reference_json, verified_revision, EditEngine, NativeCapSelection,
    NativeFeature, NativeHistory, NativeOperation, PartitionChange, ThroughCut, ThroughCutRequest,
};

#[path = "references/s4_plates.rs"]
mod plates;
use plates::spline_and_square_plate;

type Q = BigRational;

fn fillet(n: i128, d: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: n,
            denominator: d,
        },
    }
}

fn chamfer(n: i128, d: i128) -> EdgeOperation {
    let m = RationalMeasure {
        numerator: n,
        denominator: d,
    };
    EdgeOperation::Chamfer {
        setback_first_mm: m,
        setback_second_mm: m,
    }
}

fn point(parent: &NurbsVolume, u: f64, v: f64) -> [f64; 2] {
    use num_traits::ToPrimitive;
    let r = |x: f64| Ratio::new((x * 1024.0).round() as i128, 1024).unwrap();
    let e = parent
        .evaluate([r(u), r(v), Ratio::new(0, 1).unwrap()])
        .unwrap();
    [e.point[0].to_f64().unwrap(), e.point[1].to_f64().unwrap()]
}

fn quantized(x: f64) -> Q {
    Q::new(((x * 1024.0).round() as i64).into(), 1024.into())
}

/// A cut request for a circle of radius 1 at the middle of `parent`.
fn request(parent: &NurbsVolume, contour: &str) -> ThroughCutRequest {
    let c = point(parent, 0.5, 0.5);
    ThroughCutRequest {
        cut: ThroughCut {
            contour: contour.into(),
            operation_id: format!("{contour}-op"),
            entity: format!("{contour}:c1"),
            centre: [quantized(c[0]), quantized(c[1])],
            radius: quantized(1.0),
        },
        sketch_feature: "5".into(),
        entities: vec!["c1".into()],
        upper: true,
    }
}

/// The reference order: spline-hole fillet, through cut in a parent the
/// fillet left untouched, chamfer of the new hole. The revision written and
/// read back reproduces the body and the typed edits exactly; replacing the
/// first fillet replays the cut and the chamfer natively (their parents
/// byte-identical, the definition reproduces the body); the cut is reported
/// as a native topology edit with its provenance.
#[test]
fn typed_histories_persist_and_replay_a_cut_after_a_fillet() {
    let mut feature = NativeFeature::new("u-s4".into(), spline_and_square_plate(1.0)).unwrap();
    let first = feature.cap_edit("sk-hole1", true, fillet(1, 1)).unwrap();
    let parent = feature
        .body()
        .parents
        .iter()
        .find(|p| !first.edit.changed.contains(&p.id))
        .unwrap()
        .clone();
    let cut = feature.through_cut(request(&parent, "hole-a")).unwrap();
    assert_eq!(cut.edit.engine, EditEngine::NativeTopologyEdit);
    assert_eq!(cut.edit.partition_change, PartitionChange::LocalReplacement);
    assert_eq!(cut.edit.deleted, vec![parent.id.clone()]);
    assert_eq!(cut.edit.changed.len(), 4);
    let third = feature.cap_edit("hole-a", true, chamfer(1, 4)).unwrap();
    assert_eq!(third.treatment, "added");
    assert_eq!(third.edit.engine, EditEngine::NativeParentEdit);
    assert!(third
        .edit
        .changed
        .iter()
        .all(|id| cut.edit.changed.contains(id)));
    // A duplicate contour id is refused, the feature unchanged.
    let before = feature.revision();
    assert_eq!(
        feature.through_cut(request(&parent, "hole-a")).unwrap_err(),
        "native_feature_duplicate_contour"
    );
    assert_eq!(feature.revision(), before);
    // Persist and reopen.
    let (text, revision) = feature.revision();
    let reference = reference_from_json(&reference_json("u-s4", &revision, Some(3))).unwrap();
    let reopened = verified_revision(&text, &reference).unwrap();
    assert_eq!(reopened.body(), feature.body());
    assert_eq!(reopened.edits(), feature.edits());
    assert_eq!(&reopened.definition_body().unwrap(), feature.body());
    let resized = reopened.with_design_lengths(2, &[750_000]).unwrap();
    assert_eq!(resized.design_rows().unwrap()[2].ticks, [750_000]);
    assert_eq!(resized.edits().len(), 3);
    assert_eq!(&resized.definition_body().unwrap(), resized.body());
    // Replace the first operation on the reopened feature.
    let mut edited = reopened.clone();
    let replaced = edited.cap_edit("sk-hole1", true, fillet(2, 1)).unwrap();
    assert_eq!((replaced.treatment, replaced.index), ("replaced", 0));
    assert_eq!(edited.edits().len(), 3);
    assert_ne!(edited.body(), feature.body());
    let hole_parents: Vec<&String> = feature.edits()[1].changed.iter().collect();
    for id in &hole_parents {
        let a = feature
            .body()
            .parents
            .iter()
            .find(|p| &&p.id == id)
            .unwrap();
        let b = edited.body().parents.iter().find(|p| &&p.id == id).unwrap();
        assert_eq!(
            a, b,
            "{id}: the cut and its chamfer are replayed identically"
        );
    }
    assert_eq!(&edited.definition_body().unwrap(), edited.body());
    // The edited feature persists again.
    let (text2, revision2) = edited.revision();
    let reference2 = reference_from_json(&reference_json("u-s4", &revision2, Some(3))).unwrap();
    assert_eq!(
        verified_revision(&text2, &reference2).unwrap().body(),
        edited.body()
    );
}

/// A replacement of the first operation that makes the cut inadmissible
/// (the cut's parent is now moved by the replaced treatment) refuses the
/// whole replay; the history is unchanged.
#[test]
fn a_replay_that_cannot_place_the_cut_is_refused_atomically() {
    let feature = NativeFeature::new("u-s4b".into(), spline_and_square_plate(1.0)).unwrap();
    let base = feature.body().clone();
    let spline = NativeCapSelection {
        wall_feature: "feature/sk-hole1/wall".into(),
        upper: true,
    };
    let square = NativeCapSelection {
        wall_feature: "feature/sk-hole2/wall".into(),
        upper: true,
    };
    let mut history = NativeHistory::new(base).unwrap();
    history.push(spline, fillet(1, 1)).unwrap();
    let untouched = history.edits()[0].changed.clone();
    // A parent of the square hole's ring, untouched by the spline fillet.
    let parent = history
        .body()
        .parents
        .iter()
        .find(|p| !untouched.contains(&p.id))
        .unwrap()
        .clone();
    history
        .push_operation(
            NativeOperation::ThroughCut {
                request: request(&parent, "hole-b"),
            },
            None,
        )
        .unwrap();
    let before = history.clone();
    let err = history
        .replace_operation(
            0,
            NativeOperation::CapTreatment {
                entities: vec![],
                selection: square,
                operation: fillet(1, 1),
            },
            None,
        )
        .unwrap_err();
    assert_eq!(err, "through_cut_parent_treated");
    assert_eq!(history, before);
    assert_eq!(
        history.replace(1, fillet(1, 1)).unwrap_err(),
        "native_history_not_a_cap_edit"
    );
    assert_eq!(history, before);
}

/// S3 revisions (cap edits without `kind`, `partition_change`, `deleted`)
/// stay readable: the local read adaptation gives the same edits.
#[test]
fn s3_cap_edits_without_a_kind_are_read_as_cap_treatments() {
    let mut feature = NativeFeature::new("u-s3".into(), spline_and_square_plate(1.0)).unwrap();
    feature.cap_edit("sk-hole1", true, fillet(1, 1)).unwrap();
    let mut json = feature.to_json();
    let Json::Object(fields) = &mut json else {
        panic!()
    };
    let Some(Json::Array(edits)) = fields.get_mut("edits") else {
        panic!()
    };
    for e in edits.iter_mut() {
        let Json::Object(e) = e else { panic!() };
        for k in ["kind", "partition_change", "deleted"] {
            assert!(e.remove(k).is_some());
        }
    }
    let read = NativeFeature::from_json(&json).unwrap();
    assert_eq!(read.edits(), feature.edits());
    assert_eq!(read.body(), feature.body());
    // An unknown kind is refused.
    let mut bad = feature.to_json();
    if let Json::Object(f) = &mut bad {
        if let Some(Json::Array(edits)) = f.get_mut("edits") {
            if let Json::Object(e) = &mut edits[0] {
                e.insert("kind".into(), Json::String("boss".into()));
            }
        }
    }
    assert_eq!(
        NativeFeature::from_json(&bad).unwrap_err(),
        "native_feature_unknown_operation_kind"
    );
}

struct CountingBase {
    body: solidcraft_trivariate::nurbs_body::NurbsBody,
    calls: std::cell::Cell<usize>,
}
impl solidcraft_trivariate::section_patches::Source for CountingBase {
    fn base(&self) -> Result<solidcraft_trivariate::nurbs_body::NurbsBody, &'static str> {
        self.calls.set(self.calls.get() + 1);
        Ok(self.body.clone())
    }
    fn rebuild(
        &self,
        _: &[solidcraft_trivariate::section_patches::NativeRequest],
    ) -> Result<solidcraft_trivariate::section_patches::Rebuilt, &'static str> {
        Err("unexpected rebuild")
    }
}

#[test]
fn restored_history_retains_prefixes_only_after_success() {
    let mut seed = 0x9a6d9_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let recipe = plates::spline_and_square_plate_posed(
            1. + (i % 3) as f64,
            i % 4,
            [(seed % 100) as f64, -(((seed >> 32) % 100) as f64)],
        );
        let base = NativeFeature::new("plate".into(), recipe).unwrap();
        let source = CountingBase {
            body: base.body().clone(),
            calls: 0.into(),
        };
        let mut h = NativeHistory::new(source.body.clone()).unwrap();
        for upper in [true, false] {
            h.push(
                NativeCapSelection {
                    wall_feature: "feature/sk-hole1/wall".into(),
                    upper,
                },
                fillet(1, 2),
            )
            .unwrap();
        }
        let mut cold = NativeHistory::restore(h.edits().to_vec(), h.body().clone()).unwrap();
        let before = cold.clone();
        assert!(std::ptr::eq(before.body(), cold.body()));
        assert!(cold
            .replace_with(1, fillet(1000, 1), Some(&source))
            .is_err());
        assert_eq!(cold, before);
        assert!(cold.state(0, None).is_err());
        assert!(cold.state(3, None).is_err());
        cold.replace_with(1, fillet(1, 3), Some(&source)).unwrap();
        h.replace(1, fillet(1, 3)).unwrap();
        assert_eq!(cold, h);
        let calls = source.calls.get();
        cold.replace_with(0, fillet(1, 4), Some(&source)).unwrap();
        h.replace(0, fillet(1, 4)).unwrap();
        assert_eq!(source.calls.get(), calls);
        assert_eq!(cold, h);
        assert_eq!(cold.undo(None).unwrap(), h.undo(None).unwrap());
        assert_eq!(cold, h);
    }
}
