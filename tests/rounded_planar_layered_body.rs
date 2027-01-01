#[path = "references/stations/mod.rs"]
mod reference;

use num_bigint::BigInt;
use num_traits::{ToPrimitive, Zero};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json,
    nurbs_body::{
        layered_section::{build, LayeredSectionInput},
        NurbsBody,
    },
    rounded_planar_section::RoundedPlanarBlock,
};
use std::{fs, path::PathBuf};

type TestResult<T> = Result<T, Box<dyn std::error::Error>>;

fn fixture_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rounded_planar_layered_body")
}

fn input(name: &str) -> TestResult<LayeredSectionInput> {
    let root = fixture_root();
    let block_json = json::parse(&fs::read_to_string(
        root.join(format!("{name}.blocks.json")),
    )?)?;
    let layer_json = json::parse(&fs::read_to_string(
        root.join(format!("{name}.layers.json")),
    )?)?;
    Ok(LayeredSectionInput::from_documents(
        &block_json,
        &layer_json,
    )?)
}

fn transformed(
    source: &LayeredSectionInput,
    quarter_turns: usize,
    scale: &Q,
    translation: [i64; 3],
) -> LayeredSectionInput {
    let mut out = source.clone();
    for block in &mut out.blocks {
        for control in &mut block.controls {
            let x = &control[0] * scale;
            let y = &control[1] * scale;
            let (x, y) = match quarter_turns % 4 {
                0 => (x, y),
                1 => (-y, x),
                2 => (-x, -y),
                _ => (y, -x),
            };
            control[0] = x + Q::from_integer(translation[0].into()) * &control[2];
            control[1] = y + Q::from_integer(translation[1].into()) * &control[2];
        }
    }
    out.heights = source
        .heights
        .iter()
        .map(|height| height * scale + Q::from_integer(translation[2].into()))
        .collect();
    out
}

#[test]
fn six_public_layered_sections_lift_to_valid_native_bodies() {
    let cases = [
        ("rod_tangent", 52, 1_850_842.4149),
        ("flange_eight_holes", 72, 241_117.2362),
        ("lever_tangent_top", 37, 120_510.7928),
        ("tube_on_plate", 103, 267_193.5458),
        ("rod_web_from_minus_10", 230, 1_770_042.7185),
        ("rod_three_eyes", 307, 2_209_298.3869),
    ];
    for (name, cells, solidcore_volume) in cases {
        let model = input(name).unwrap();
        let built = build(&model).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(built.active_cells, cells, "{name}");
        assert_eq!(built.section.block_count, model.blocks.len(), "{name}");
        built.body.validate_structure().unwrap();
        let volume = reference::oracle::checked_moments(&built.body, true, |_| true).unwrap()[0];
        let relative = (volume - solidcore_volume).abs() / solidcore_volume;
        assert!(relative < 1.0e-6, "{name}: volume={volume}, rel={relative}");
        let restored = NurbsBody::from_json(&built.body.to_json()).unwrap();
        assert_eq!(
            restored, built.body,
            "{name}: body persistence changed the complex"
        );
    }
}

#[test]
fn every_public_fixture_is_translation_rotation_and_scale_invariant() {
    let scales = [
        Q::new(1.into(), 1_000_000.into()),
        Q::from_integer(1.into()),
        Q::from_integer(1_000_000.into()),
    ];
    for name in [
        "rod_tangent",
        "flange_eight_holes",
        "lever_tangent_top",
        "tube_on_plate",
        "rod_web_from_minus_10",
        "rod_three_eyes",
    ] {
        let source = input(name).unwrap();
        let base = build(&source).unwrap();
        let base_volume =
            reference::oracle::checked_moments(&base.body, true, |_| true).unwrap()[0];
        let variants = [
            transformed(&source, 0, &scales[1], [137, -91, 23]),
            transformed(&source, 1, &scales[1], [0, 0, 0]),
            transformed(&source, 0, &scales[0], [0, 0, 0]),
            transformed(&source, 0, &scales[2], [0, 0, 0]),
        ];
        for (variant, changed) in variants.iter().enumerate() {
            let body =
                build(changed).unwrap_or_else(|error| panic!("{name} variant {variant}: {error}"));
            let volume = reference::oracle::checked_moments(&body.body, true, |_| true).unwrap()[0];
            let scale = match variant {
                2 => scales[0].to_f64().unwrap(),
                3 => scales[2].to_f64().unwrap(),
                _ => 1.0,
            };
            let expected = base_volume * scale.powi(3);
            assert!(
                (volume - expected).abs() <= expected.abs().max(1.0e-24) * 2.0e-9,
                "{name} variant {variant}: {volume} != {expected}"
            );
            assert_eq!(
                body.active_cells, base.active_cells,
                "{name} variant {variant}"
            );
        }
    }
}

fn rectangle(x: i64, y: i64, width: i64, height: i64) -> RoundedPlanarBlock {
    let point = |x: i64, y: i64| {
        [
            Q::from_integer(x.into()),
            Q::from_integer(y.into()),
            Q::from_integer(1.into()),
        ]
    };
    RoundedPlanarBlock {
        degrees: [1, 1],
        controls: vec![
            point(x, y),
            point(x, y + height),
            point(x + width, y),
            point(x + width, y + height),
        ],
    }
}

#[test]
fn seeded_pose_and_scale_variants_preserve_the_extruded_body() {
    let scales = [
        Q::new(1.into(), 1_000_000.into()),
        Q::from_integer(1.into()),
        Q::from_integer(1_000_000.into()),
    ];
    let mut state = 0x7d31_9a6b_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for index in 0..50 {
        let width = (next() % 37 + 2) as i64;
        let height = (next() % 31 + 2) as i64;
        let depth = (next() % 19 + 1) as i64;
        let x = (next() % 201) as i64 - 100;
        let y = (next() % 201) as i64 - 100;
        let scale = scales[index % scales.len()].clone();
        let mut source = vec![rectangle(x, y, width, height)];
        if index % 2 == 0 {
            source.push(rectangle(x + width, y, (next() % 23 + 2) as i64, height));
        }
        let mut rotated = source.clone();
        for block in &mut rotated {
            for control in &mut block.controls {
                let old_x = control[0].clone();
                let old_y = control[1].clone();
                control[0] = -old_y * &scale + Q::from_integer(17.into()) * &scale;
                control[1] = old_x * &scale - Q::from_integer(9.into()) * &scale;
            }
        }
        let original = LayeredSectionInput {
            material: vec![vec![true]; source.len()],
            blocks: source,
            heights: vec![Q::zero(), Q::from_integer(depth.into())],
        };
        let moved = LayeredSectionInput {
            material: vec![vec![true]; rotated.len()],
            blocks: rotated,
            heights: vec![
                Q::from_integer(4.into()) * &scale,
                Q::from_integer(BigInt::from(depth) + BigInt::from(4)) * &scale,
            ],
        };
        let a = build(&original).unwrap();
        let b = build(&moved).unwrap();
        assert_eq!(a.body.parents.len(), original.blocks.len());
        assert_eq!(b.body.parents.len(), moved.blocks.len());
        let va = reference::oracle::checked_moments(&a.body, true, |_| true).unwrap()[0];
        let vb = reference::oracle::checked_moments(&b.body, true, |_| true).unwrap()[0];
        let expected = va * scale.to_f64().unwrap().powi(3);
        assert!(
            (vb - expected).abs() <= expected.abs().max(1.0) * 2.0e-10,
            "seed {index}: {vb} != {expected}"
        );
    }
}

#[test]
fn malformed_layer_data_refuses_without_mutating_the_input() {
    let mut bad = input("rod_tangent").unwrap();
    bad.heights.swap(0, 1);
    let before = bad.clone();
    assert!(build(&bad).unwrap_err().contains("strictly increasing"));
    assert_eq!(bad, before);

    let mut bad = input("rod_tangent").unwrap();
    bad.material[0].pop();
    let before = bad.clone();
    assert!(build(&bad).unwrap_err().contains("material flag"));
    assert_eq!(bad, before);

    let disconnected = LayeredSectionInput {
        blocks: vec![rectangle(0, 0, 4, 3)],
        heights: vec![
            Q::zero(),
            Q::from_integer(1.into()),
            Q::from_integer(2.into()),
            Q::from_integer(3.into()),
        ],
        material: vec![vec![true, false, true]],
    };
    assert!(build(&disconnected)
        .unwrap_err()
        .contains("face-disconnected material"));
}
