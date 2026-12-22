//! The analytic section loss in 46adee2a, not its singular-face builder.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::parse,
    nurbs_body::map_class::MapClass,
    section_patches::{EditEngine, NativeFeature},
};
#[path = "references/multiblock_volume.rs"]
mod volume;

fn design(seed: u64, turned: bool) -> (NativeFeature, i64, i64, i64, i128) {
    let mut state = seed;
    let mut draw = |range| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % range) as i64
    };
    let (w, h) = (13 + draw(38u64), 11 + draw(29u64));
    let (x, y) = (draw(19u64) - 9, draw(17u64) - 8);
    let ticks = 1 + draw(6u64);
    let s = if turned { 2 } else { 1 };
    let vertices = [[x, y], [x + w, y], [x + w, y + h], [x, y + h]].map(|[a, b]| {
        if turned {
            [-s * b - 11, s * a + 7]
        } else {
            [a, b]
        }
    });
    let recipe=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"base","outer":{{"id":"plate","vertices":{vertices:?},"entity_ids":["a","b","c","d"]}},"operations":[],"height_mm":{}}}"#,s*8)).unwrap();
    (
        NativeFeature::new("plate".into(), recipe).unwrap(),
        s * w,
        s * h,
        s * 8,
        (ticks * s).into(),
    )
}

fn perimeter(seed: u64, turned: bool, upper: bool, round: bool) {
    let (mut f, w, h, z, ticks) = design(seed, turned);
    let bare = f.revision();
    let parent = f.body().parents[0].id.clone();
    let operation = |n, d| {
        let size = RationalMeasure {
            numerator: n,
            denominator: d,
        };
        if round {
            EdgeOperation::Fillet { radius_mm: size }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: size,
                setback_second_mm: size,
            }
        }
    };
    let mut layout = None;
    for d in [4, 8] {
        let report = f.cap_edit("plate", upper, operation(ticks, d)).unwrap();
        assert_eq!(report.index, 0);
        assert!(matches!(report.edit.engine, EditEngine::NativeParentEdit));
        let body = f.body();
        let [p] = body.parents.as_slice() else {
            panic!("lost perimeter factorization")
        };
        assert_eq!(p.id, parent);
        assert!(body.interfaces.is_empty());
        let multiplicities = p.knots.each_ref().map(|knots| {
            knots
                .chunk_by(|a, b| a == b)
                .map(|group| group.len())
                .collect::<Vec<_>>()
        });
        let signature = (p.shape, p.degrees, multiplicities);
        if let Some(first) = layout.replace(signature.clone()) {
            assert_eq!(first, signature);
        }
        let spans = body.certified_spans(4096).unwrap();
        assert!(!spans.is_empty());
        for span in spans {
            match span.class {
                MapClass::Regular => (),
                MapClass::Sectors { rails, .. } if round => {
                    assert_eq!(rails.len(), 4);
                    for axis in [0, 1] {
                        for end in [false, true] {
                            assert!(rails.contains(&[(axis, end), (2, upper)]));
                        }
                    }
                }
                other => panic!("unexpected contact class {other:?}"),
            }
        }
        // Area at inset b is (w-2b)(h-2b). Include the four mitres exactly once.
        let r = ticks as f64 / d as f64;
        let pi = std::f64::consts::PI;
        let (b, b2) = if round {
            (r * r * (1. - pi / 4.), r.powi(3) * (5. / 3. - pi / 2.))
        } else {
            (r * r / 2., r.powi(3) / 3.)
        };
        let expected = (w * h * z) as f64 - 2. * (w + h) as f64 * b + 4. * b2;
        let (actual, minimum) = volume::integrate(&body.conforming_view().unwrap(), 20);
        assert!(
            minimum > 0. && (actual - expected).abs() < 1e-7,
            "{seed}: {actual} vs {expected}"
        );
    }
    let saved = f.revision();
    assert!(f.cap_edit("plate", upper, operation(z.into(), 1)).is_err());
    assert_eq!(saved, f.revision());
    let mut copy = NativeFeature::from_json(&parse(&saved.0).unwrap()).unwrap();
    assert_eq!(copy.revision(), saved);
    copy.remove_cap("plate", upper).unwrap();
    assert_eq!(copy.revision(), bare);
}

#[test]
fn both_historical_mitres_retain_their_parent() {
    for turned in [false, true] {
        perimeter(31, turned, true, true);
        perimeter(13, turned, false, false);
    }
}

#[test]
fn seeded_perimeters_keep_their_layout_as_the_radius_shrinks() {
    for i in 0..50 {
        for turned in [false, true] {
            for round in [true, false] {
                perimeter(i * 1009 + 17, turned, i % 2 != 0, round);
            }
        }
    }
}
