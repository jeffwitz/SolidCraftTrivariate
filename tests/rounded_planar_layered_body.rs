#[path = "references/stations/mod.rs"]
mod reference;

use num_traits::{ToPrimitive, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio,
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
        ("rod_tangent", 20, 1_850_842.4149),
        ("flange_eight_holes", 64, 241_117.2362),
        ("lever_tangent_top", 21, 120_510.7928),
        ("tube_on_plate", 71, 267_193.5458),
        ("rod_web_from_minus_10", 86, 1_770_042.7185),
        ("rod_three_eyes", 115, 2_209_298.3869),
    ];
    for (name, parent_runs, solidcore_volume) in cases {
        let model = input(name).unwrap();
        let built = build(&model).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(built.parent_runs, parent_runs, "{name}");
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
fn lifted_parents_use_unit_axial_parameters_and_linear_physical_height() {
    for name in [
        "rod_tangent",
        "flange_eight_holes",
        "lever_tangent_top",
        "tube_on_plate",
        "rod_web_from_minus_10",
        "rod_three_eyes",
    ] {
        let built = build(&input(name).unwrap()).unwrap();
        for parent in &built.body.parents {
            assert_eq!(parent.degrees[2], 1, "{name}: {}", parent.id);
            assert_eq!(
                parent.knots[2][parent.degrees[2]],
                Ratio::new(0, 1).unwrap()
            );
            assert_eq!(parent.knots[2][parent.shape[2]], Ratio::new(1, 1).unwrap());
            let rows = parent.controls.chunks_exact(parent.shape[2]);
            for row in rows {
                let low = Q::new(row[0][2].into(), row[0][3].into());
                let high = Q::new(row[row.len() - 1][2].into(), row[row.len() - 1][3].into());
                for (index, control) in row.iter().enumerate() {
                    let knot = parent.knots[2][index + parent.degrees[2]];
                    let parameter = Q::new(knot.numerator().into(), knot.denominator().into());
                    let expected = &low + (&high - &low) * parameter;
                    assert_eq!(
                        Q::new(control[2].into(), control[3].into()),
                        expected,
                        "{name}: {} control {index}",
                        parent.id
                    );
                }
            }
        }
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
                body.parent_runs, base.parent_runs,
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

fn occupied_run_count(row: &[bool]) -> usize {
    row.iter()
        .enumerate()
        .filter(|(index, occupied)| **occupied && (*index == 0 || !row[*index - 1]))
        .count()
}

fn parent_block_index(parent_id: &str) -> usize {
    parent_id
        .strip_prefix("section-cell-")
        .and_then(|tail| tail.split('-').next())
        .and_then(|index| index.parse().ok())
        .expect("layered-section parent id carries its block origin")
}

fn block_side_is_curved(block: &RoundedPlanarBlock, axis: usize, upper: bool) -> bool {
    let [degree_u, degree_v] = block.degrees;
    let side = if axis == 0 {
        (0..=degree_v)
            .map(|j| block.controls[usize::from(upper) * degree_u * (degree_v + 1) + j].clone())
            .collect::<Vec<_>>()
    } else {
        (0..=degree_u)
            .map(|i| block.controls[i * (degree_v + 1) + usize::from(upper) * degree_v].clone())
            .collect::<Vec<_>>()
    };
    let points = side
        .iter()
        .map(|control| [&control[0] / &control[2], &control[1] / &control[2]])
        .collect::<Vec<_>>();
    let origin = &points[0];
    let direction = [&points[1][0] - &origin[0], &points[1][1] - &origin[1]];
    points.iter().skip(2).any(|point| {
        !(&direction[0] * (&point[1] - &origin[1]) - &direction[1] * (&point[0] - &origin[0]))
            .is_zero()
    })
}

#[test]
fn separate_occupied_runs_share_only_their_exact_height_patches() {
    let source = LayeredSectionInput {
        blocks: vec![rectangle(0, 0, 4, 3), rectangle(4, 0, 3, 3)],
        heights: [0, 1, 2, 3]
            .map(|height| Q::from_integer(height.into()))
            .to_vec(),
        material: vec![vec![true, false, true], vec![true, true, true]],
    };
    let built = build(&source).unwrap();
    assert_eq!(built.body.parents.len(), 3);
    assert_eq!(built.body.interfaces.len(), 2);
    built.body.validate_structure().unwrap();

    let bridge = "section-cell-1-0-3";
    let shared_side = |region: &solidcraft_trivariate::nurbs_interface::BoundaryRegion| {
        region.parent_id == bridge && region.axis == 0 && !region.upper
    };
    let interface_heights = built
        .body
        .interfaces
        .iter()
        .flat_map(|interface| [&interface.first, &interface.second])
        .filter(|region| shared_side(region))
        .map(|region| region.domain[1])
        .collect::<Vec<_>>();
    assert_eq!(interface_heights.len(), 2);
    assert!(interface_heights.contains(&[Ratio::new(0, 1).unwrap(), Ratio::new(1, 3).unwrap()]));
    assert!(interface_heights.contains(&[Ratio::new(2, 3).unwrap(), Ratio::new(1, 1).unwrap()]));

    let exposed_height = built
        .body
        .boundary_regions
        .iter()
        .filter(|region| shared_side(&region.region))
        .map(|region| region.region.domain[1])
        .collect::<Vec<_>>();
    assert_eq!(
        exposed_height,
        vec![[Ratio::new(1, 3).unwrap(), Ratio::new(2, 3).unwrap()]]
    );
}

#[test]
fn curved_neighbors_with_partial_height_overlap_keep_exact_incidence() {
    let source = input("rod_tangent").unwrap();
    let built = build(&source).unwrap();
    assert_eq!(built.body.parents.len(), 20);
    built.body.validate_interface_orientation().unwrap();
    built.body.validate_structure().unwrap();

    let curved_partial = built.body.interfaces.iter().any(|interface| {
        [&interface.first, &interface.second].iter().any(|region| {
            if region.axis > 1 {
                return false;
            }
            let parent = built
                .body
                .parents
                .iter()
                .find(|parent| parent.id == region.parent_id)
                .unwrap();
            let parent_height = [
                parent.knots[2][parent.degrees[2]],
                parent.knots[2][parent.shape[2]],
            ];
            let partial = region.domain[1] != parent_height;
            let block = &source.blocks[parent_block_index(&region.parent_id)];
            partial && block_side_is_curved(block, region.axis, region.upper)
        })
    });
    assert!(
        curved_partial,
        "expected a curved side interface over part of a run"
    );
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
        let first = (next() % 11 + 1) as i64;
        let second = (next() % 13 + 1) as i64;
        let third = (next() % 17 + 1) as i64;
        let neighbor_width = (next() % 23 + 2) as i64;
        let x = (next() % 201) as i64 - 100;
        let y = (next() % 201) as i64 - 100;
        let scale = scales[index % scales.len()].clone();
        let first_material = match index % 3 {
            0 => vec![true, false, true],
            1 => vec![true, true, false],
            _ => vec![false, true, true],
        };
        let original = LayeredSectionInput {
            material: vec![first_material, vec![true, true, true]],
            blocks: vec![
                rectangle(x, y, width, height),
                rectangle(x + width, y, neighbor_width, height),
            ],
            heights: vec![
                Q::zero(),
                Q::from_integer(first.into()),
                Q::from_integer((first + second).into()),
                Q::from_integer((first + second + third).into()),
            ],
        };
        let moved = transformed(&original, index % 4, &scale, [17, -9, 4]);
        let a = build(&original).unwrap();
        let b = build(&moved).unwrap();
        let expected_parents = original
            .material
            .iter()
            .map(|row| occupied_run_count(row))
            .sum::<usize>();
        assert_eq!(a.body.parents.len(), expected_parents);
        assert_eq!(b.body.parents.len(), expected_parents);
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
