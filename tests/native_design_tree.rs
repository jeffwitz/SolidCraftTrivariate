//! An operation edited on a saved feature must match a fresh construction.
//! No SolidCraft presentation geometry is used in this oracle.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    section_patches::{section_recipe_from_spans, DesignKind, NativeFeature, TreatmentStep},
    tolerance::QUANTUM,
};

const MM: i128 = QUANTUM.denominator;

fn mm(n: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: MM,
    }
}

fn plate(
    x: i64,
    y: i64,
    rotate: bool,
    scale: i128,
    h: f64,
    radius: i128,
    widths: [i128; 2],
) -> NativeFeature {
    let v = [[0, 0], [32, 0], [32, 20], [0, 20]].map(|[a, b]| {
        let [a, b] = if rotate { [-b, a] } else { [a, b] };
        [
            (a * scale as i64 + x) as f64,
            (b * scale as i64 + y) as f64,
            1.,
        ]
    });
    let spans = (0..4)
        .map(|i| vec![v[i], v[(i + 1) % 4]])
        .collect::<Vec<_>>();
    let recipe = section_recipe_from_spans(
        &spans,
        &["a", "b", "c", "d"].map(str::to_string),
        h,
        "support",
    )
    .unwrap();
    let mut feature = NativeFeature::new("base".into(), recipe).unwrap();
    feature
        .cap_edit(
            "support-outline",
            true,
            EdgeOperation::Fillet {
                radius_mm: mm(radius),
            },
        )
        .unwrap();
    feature
        .cap_edit(
            "support-outline",
            false,
            EdgeOperation::Chamfer {
                setback_first_mm: mm(widths[0]),
                setback_second_mm: mm(widths[1]),
            },
        )
        .unwrap();
    feature
}

#[test]
fn seeded_native_tree_matches_fresh_design_after_reopening() {
    let mut seed = 0x75ed_0b52_a461_1023u64;
    let mut draw = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64
    };
    for k in 0..52 {
        let (x, y) = (draw() % 101 - 50, draw() % 97 - 48);
        let s = 1 + (draw() % 3) as i128;
        let h = (6 + draw() % 10) as f64 * s as f64;
        let build = |h, r, w| plate(x, y, k % 2 == 1, s, h, r, w);
        let r = MM * s / 2;
        let w = [r, r];
        let f = build(h, r, w);
        let before = f.revision();
        let source = NativeFeature::from_json(&f.to_json()).unwrap();
        let rows = source.design_rows().unwrap();
        assert_eq!(
            rows.iter().map(|r| r.kind).collect::<Vec<_>>(),
            [
                DesignKind::Extrusion,
                DesignKind::Fillet,
                DesignKind::Chamfer
            ]
        );
        let m = (draw() % 300_000 + 100_000) as i128 * s;
        let (edited, direct) = match k % 3 {
            0 => (
                source
                    .with_design_lengths(0, &[(h as i128 + 1) * MM])
                    .unwrap(),
                build(h + 1., r, w),
            ),
            1 => (source.with_design_lengths(1, &[m]).unwrap(), build(h, m, w)),
            _ => (
                source.with_design_lengths(2, &[m, r]).unwrap(),
                build(h, r, [m, r]),
            ),
        };
        assert_eq!(edited.body(), direct.body());
        assert_eq!(edited.design_rows().unwrap(), direct.design_rows().unwrap());
        let again = NativeFeature::from_json(&edited.to_json()).unwrap();
        assert_eq!(again.definition_body().unwrap(), *edited.body());
        assert_eq!(source.revision(), before);
    }
}

#[test]
fn wrong_address_impossible_replay_and_zero_values_leave_the_source_alone() {
    let f = plate(0, 0, false, 1, 8., MM, [MM, MM]);
    let bytes = f.revision();
    for (i, v) in [
        (0, vec![MM]),
        (1, vec![0]),
        (1, vec![99 * MM]),
        (2, vec![MM]),
        (3, vec![1]),
    ] {
        assert!(f.with_design_lengths(i, &v).is_err());
        assert_eq!(f.revision(), bytes);
    }
    assert_eq!(
        f.with_design_lengths(2, &[MM, MM]).unwrap().revision(),
        bytes
    );
}

#[test]
fn vertical_corner_keeps_its_incident_sketch_entities() {
    let mut f = plate(5, 2, true, 1, 10., MM, [MM, MM]);
    f.remove_cap("support-outline", false).unwrap();
    f.remove_cap("support-outline", true).unwrap();
    let step = TreatmentStep {
        contour: "support-outline".into(),
        first: "a".into(),
        second: "b".into(),
        operation: EdgeOperation::Fillet { radius_mm: mm(MM) },
    };
    f.push_step(step.clone()).unwrap();
    let source = NativeFeature::from_json(&f.to_json()).unwrap();
    let edited = source.with_design_lengths(1, &[2 * MM]).unwrap();
    assert_eq!(
        edited.section().steps()[0],
        TreatmentStep {
            operation: EdgeOperation::Fillet {
                radius_mm: mm(2 * MM)
            },
            ..step
        }
    );
    assert_eq!(&edited.definition_body().unwrap(), edited.body());
}
