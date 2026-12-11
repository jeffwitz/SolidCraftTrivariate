use num_traits::ToPrimitive;
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::incidence::Orientation;
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use solidcraft_trivariate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    blind_pocket, blind_pocket_in_connected_body, blind_pocket_with_mode,
    edit_blind_pocket_opening_rim, edit_cap, CircularBlindPocket, NativeCapSelection,
    PocketConstruction, PocketConstructionMode, PocketEntry, PocketFrame,
};
use std::collections::BTreeSet;

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn measure(n: i128, d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: d,
    }
}

fn source() -> NurbsBody {
    let knots = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                controls.push([i * 8, j * 8, k * 5, 1]);
            }
        }
    }
    let parent = NurbsVolume {
        id: "stock".into(),
        degrees: [1, 1, 1],
        knots: [knots.clone(), knots.clone(), knots],
        shape: [2, 2, 2],
        controls,
    };
    let boundary_regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .map(|(axis, upper)| DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: "stock".into(),
                axis,
                upper,
                domain: [[Ratio::zero(), Ratio::one()]; 2],
            },
            feature: format!("stock/face/{axis}/{upper}"),
            lineage: Json::Null,
            metadata: Json::Object(Default::default()),
        })
        .collect();
    NurbsBody {
        parents: vec![parent],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn request() -> CircularBlindPocket {
    CircularBlindPocket {
        contour: "pocket".into(),
        operation_id: "pocket-op".into(),
        entity: "circle".into(),
        centre: [q(4, 1), q(4, 1)],
        radius: q(2, 1),
        depth: q(2, 1),
        entry: PocketEntry::Upper,
    }
}

fn frame() -> PocketFrame {
    PocketFrame {
        origin: [q(0, 1), q(0, 1), q(0, 1)],
        x_axis: [q(1, 1), q(0, 1), q(0, 1)],
        y_axis: [q(0, 1), q(1, 1), q(0, 1)],
        normal: [q(0, 1), q(0, 1), q(1, 1)],
    }
}

fn transformed_prism(
    id: &str,
    origin: [i64; 3],
    extents: [i64; 3],
    axes: [[i64; 3]; 3],
) -> NurbsVolume {
    let knots = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                let local = [i * extents[0], j * extents[1], k * extents[2]];
                let world: [i64; 3] = std::array::from_fn(|axis| {
                    origin[axis]
                        + axes[0][axis] * local[0]
                        + axes[1][axis] * local[1]
                        + axes[2][axis] * local[2]
                });
                controls.push([world[0], world[1], world[2], 1]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [1, 1, 1],
        knots: [knots.clone(), knots.clone(), knots],
        shape: [2, 2, 2],
        controls,
    }
}

fn face_region(
    parent: &str,
    axis: usize,
    upper: bool,
    domain: [[Ratio; 2]; 2],
) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region: BoundaryRegion {
            parent_id: parent.into(),
            axis,
            upper,
            domain,
        },
        feature: format!("{parent}/face/{axis}/{upper}"),
        lineage: Json::Null,
        metadata: Json::Object(Default::default()),
    }
}

fn unit_range() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}

fn ratio(numerator: i128, denominator: i128) -> Ratio {
    Ratio::new(numerator, denominator).unwrap()
}

fn parametric_range(start: Ratio, end: Ratio) -> [Ratio; 2] {
    [start, end]
}

fn multispan_nonunit_region_body() -> NurbsBody {
    let x_greville = [2_i64, 3, 5, 6];
    let y_greville = [2_i64, 6];
    let z_greville = [2_i64, 4, 6];
    let mut controls = Vec::new();
    for &x in &x_greville {
        for &y in &y_greville {
            for &z in &z_greville {
                controls.push([(x - 2) * 5, (y - 2) * 5, (z - 2) * 5, 2]);
            }
        }
    }
    let parent = NurbsVolume {
        id: "multispan".into(),
        degrees: [1, 1, 1],
        knots: [
            vec![
                ratio(2, 1),
                ratio(2, 1),
                ratio(3, 1),
                ratio(5, 1),
                ratio(6, 1),
                ratio(6, 1),
            ],
            vec![ratio(2, 1), ratio(2, 1), ratio(6, 1), ratio(6, 1)],
            vec![
                ratio(2, 1),
                ratio(2, 1),
                ratio(4, 1),
                ratio(6, 1),
                ratio(6, 1),
            ],
        ],
        shape: [4, 2, 3],
        controls,
    };
    let whole = [parametric_range(ratio(2, 1), ratio(6, 1)); 2];
    let mut boundary_regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .filter(|face| *face != (1, true))
        .map(|(axis, upper)| face_region("multispan", axis, upper, whole.clone()))
        .collect::<Vec<_>>();
    let split = ratio(5, 2);
    for (index, domain) in [
        [
            parametric_range(ratio(2, 1), split.clone()),
            parametric_range(ratio(2, 1), ratio(6, 1)),
        ],
        [
            parametric_range(split.clone(), ratio(6, 1)),
            parametric_range(ratio(2, 1), split.clone()),
        ],
        [
            parametric_range(split, ratio(6, 1)),
            parametric_range(ratio(5, 2), ratio(6, 1)),
        ],
    ]
    .into_iter()
    .enumerate()
    {
        let mut region = face_region("multispan", 1, true, domain);
        region.feature = format!("multispan/top/region-{index}");
        boundary_regions.push(region);
    }
    NurbsBody {
        parents: vec![parent],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn affine_parent_volume(parent: &NurbsVolume) -> i64 {
    assert_eq!(parent.shape, [2, 2, 2]);
    let point = |i: usize, j: usize, k: usize| {
        let control = parent.controls[(i * 2 + j) * 2 + k];
        assert_eq!(control[3], 1, "the T1 oracle expects affine unit weights");
        [control[0], control[1], control[2]]
    };
    let origin = point(0, 0, 0);
    let u: [i64; 3] = std::array::from_fn(|axis| point(1, 0, 0)[axis] - origin[axis]);
    let v: [i64; 3] = std::array::from_fn(|axis| point(0, 1, 0)[axis] - origin[axis]);
    let w: [i64; 3] = std::array::from_fn(|axis| point(0, 0, 1)[axis] - origin[axis]);
    let det = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]);
    det.abs()
}

fn partial_interface_body() -> NurbsBody {
    let axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let target = transformed_prism("target", [0, 0, 0], [10, 10, 10], axes);
    let neighbor = transformed_prism("neighbor", [10, 0, 0], [5, 10, 5], axes);
    let half = Ratio::new(1, 2).unwrap();
    let mut boundary_regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .filter(|face| *face != (0, true))
        .map(|(axis, upper)| face_region("target", axis, upper, [unit_range(), unit_range()]))
        .collect::<Vec<_>>();
    boundary_regions.push(face_region(
        "target",
        0,
        true,
        [unit_range(), [half.clone(), Ratio::one()]],
    ));
    boundary_regions.extend(
        (0..3)
            .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
            .filter(|face| *face != (0, false))
            .map(|(axis, upper)| {
                face_region("neighbor", axis, upper, [unit_range(), unit_range()])
            }),
    );
    NurbsBody {
        parents: vec![target, neighbor],
        interfaces: vec![VolumeInterface {
            first: BoundaryRegion {
                parent_id: "target".into(),
                axis: 0,
                upper: true,
                domain: [unit_range(), [Ratio::zero(), half]],
            },
            second: BoundaryRegion {
                parent_id: "neighbor".into(),
                axis: 0,
                upper: false,
                domain: [unit_range(), unit_range()],
            },
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        }],
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

const GENERATED_CASE_SEED: u64 = 0x5c71_0a9d_27e4_b683;

fn next_generated_u64(state: &mut u64) -> u64 {
    let mut value = *state;
    value ^= value << 13;
    value ^= value >> 7;
    value ^= value << 17;
    *state = value;
    value
}

fn generated_case(case: usize) -> (NurbsBody, CircularBlindPocket, PocketFrame) {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, 1], [0, -1, 0]],
        [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let mut state = GENERATED_CASE_SEED ^ (case as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let scale = 1 + (next_generated_u64(&mut state) % 3) as i64;
    let width = (6 + (next_generated_u64(&mut state) % 5) as i64) * scale;
    let height = (7 + (next_generated_u64(&mut state) % 4) as i64) * scale;
    let stock_depth = (8 + 2 * (next_generated_u64(&mut state) % 3) as i64) * scale;
    let axes = frames[(next_generated_u64(&mut state) as usize) % frames.len()];
    let origin = [
        (next_generated_u64(&mut state) % 101) as i64 - 50,
        (next_generated_u64(&mut state) % 101) as i64 - 50,
        (next_generated_u64(&mut state) % 61) as i64 - 30,
    ];
    let neighbor_origin = std::array::from_fn(|a| origin[a] + axes[0][a] * width);
    let target = transformed_prism("target", origin, [width, height, stock_depth], axes);
    let neighbor = transformed_prism(
        "neighbor",
        neighbor_origin,
        [(2 + (case % 3) as i64) * scale, height, stock_depth / 2],
        axes,
    );
    let half = Ratio::new(1, 2).unwrap();
    let mut regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .filter(|face| *face != (0, true))
        .map(|(axis, upper)| face_region("target", axis, upper, [unit_range(), unit_range()]))
        .collect::<Vec<_>>();
    regions.push(face_region(
        "target",
        0,
        true,
        [unit_range(), [half.clone(), Ratio::one()]],
    ));
    regions.extend(
        (0..3)
            .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
            .filter(|face| *face != (0, false))
            .map(|(axis, upper)| {
                face_region("neighbor", axis, upper, [unit_range(), unit_range()])
            }),
    );
    let body = NurbsBody {
        parents: vec![target, neighbor],
        interfaces: vec![VolumeInterface {
            first: BoundaryRegion {
                parent_id: "target".into(),
                axis: 0,
                upper: true,
                domain: [unit_range(), [Ratio::zero(), half]],
            },
            second: BoundaryRegion {
                parent_id: "neighbor".into(),
                axis: 0,
                upper: false,
                domain: [unit_range(), unit_range()],
            },
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        }],
        boundary_regions: regions,
        embedded_edges: Vec::new(),
    };
    body.validate_structure().unwrap();
    body.validate_interface_orientation().unwrap();
    let radius_divisor = [3, 4, 5][(next_generated_u64(&mut state) % 3) as usize];
    let radius = q(width.min(height), radius_divisor);
    let free_x = q(width, 1) - &radius - &radius;
    let free_y = q(height, 1) - &radius - &radius;
    let fraction_x = q([1, 3][(next_generated_u64(&mut state) % 2) as usize], 4);
    let fraction_y = q([1, 3][(next_generated_u64(&mut state) % 2) as usize], 4);
    let depth_numerator =
        [(1, 4), (1, 3), (1, 2), (2, 5)][(next_generated_u64(&mut state) % 4) as usize];
    let pocket = CircularBlindPocket {
        contour: format!("pocket-{case}"),
        operation_id: format!("pocket-op-{case}"),
        entity: format!("circle-{case}"),
        centre: [&radius + fraction_x * free_x, &radius + fraction_y * free_y],
        radius,
        depth: q(stock_depth * depth_numerator.0, depth_numerator.1),
        entry: if next_generated_u64(&mut state) % 2 == 0 {
            PocketEntry::Upper
        } else {
            PocketEntry::Lower
        },
    };
    let frame = PocketFrame {
        origin: origin.map(|x| q(x, 1)),
        x_axis: axes[0].map(|x| q(x, 1)),
        y_axis: axes[1].map(|x| q(x, 1)),
        normal: axes[2].map(|x| q(x, 1)),
    };
    (body, pocket, frame)
}

#[derive(Clone, Copy, Debug)]
struct MetamorphicPose {
    translation: [i64; 3],
    rotation: [[i64; 3]; 3],
    scale: i64,
}

#[derive(Debug, PartialEq, Eq)]
struct NormalizedParent {
    id: String,
    degrees: [usize; 3],
    knots: [Vec<Ratio>; 3],
    shape: [usize; 3],
    controls: Vec<[Q; 4]>,
}

fn rotate_q(rotation: [[i64; 3]; 3], vector: &[Q; 3]) -> [Q; 3] {
    std::array::from_fn(|axis| {
        (0..3).fold(q(0, 1), |sum, source_axis| {
            match rotation[axis][source_axis] {
                1 => sum + vector[source_axis].clone(),
                -1 => sum - vector[source_axis].clone(),
                _ => sum,
            }
        })
    })
}

fn transformed_case(
    source: &NurbsBody,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
    pose: MetamorphicPose,
) -> (NurbsBody, CircularBlindPocket, PocketFrame) {
    let mut body = source.clone();
    for parent in &mut body.parents {
        for control in &mut parent.controls {
            let original = [control[0], control[1], control[2]];
            for axis in 0..3 {
                let rotated = (0..3)
                    .map(|source_axis| pose.rotation[axis][source_axis] * original[source_axis])
                    .sum::<i64>();
                control[axis] = pose.translation[axis] * control[3] + pose.scale * rotated;
            }
        }
    }

    let scale = q(pose.scale, 1);
    let mut pocket = pocket.clone();
    pocket.centre = pocket.centre.map(|coordinate| coordinate * scale.clone());
    pocket.radius *= scale.clone();
    pocket.depth *= scale.clone();

    let rotated_origin = rotate_q(pose.rotation, &frame.origin);
    let frame = PocketFrame {
        origin: std::array::from_fn(|axis| {
            q(pose.translation[axis], 1) + scale.clone() * rotated_origin[axis].clone()
        }),
        x_axis: rotate_q(pose.rotation, &frame.x_axis),
        y_axis: rotate_q(pose.rotation, &frame.y_axis),
        normal: rotate_q(pose.rotation, &frame.normal),
    };
    (body, pocket, frame)
}

fn normalized_parent(parent: &NurbsVolume, pose: MetamorphicPose) -> NormalizedParent {
    let reference_weight = q(parent.controls[0][3], 1);
    let controls = parent
        .controls
        .iter()
        .map(|control| {
            let weight = q(control[3], 1);
            let shifted: [Q; 3] = std::array::from_fn(|axis| {
                q(control[axis], 1) - q(pose.translation[axis], 1) * weight.clone()
            });
            let local: [Q; 3] = std::array::from_fn(|axis| {
                let rotated_back = (0..3).fold(q(0, 1), |sum, world_axis| {
                    match pose.rotation[world_axis][axis] {
                        1 => sum + shifted[world_axis].clone(),
                        -1 => sum - shifted[world_axis].clone(),
                        _ => sum,
                    }
                });
                rotated_back / q(pose.scale, 1)
            });
            [
                local[0].clone() / weight.clone(),
                local[1].clone() / weight.clone(),
                local[2].clone() / weight.clone(),
                weight / reference_weight.clone(),
            ]
        })
        .collect();
    NormalizedParent {
        id: parent.id.clone(),
        degrees: parent.degrees,
        knots: parent.knots.clone(),
        shape: parent.shape,
        controls,
    }
}

fn normalized_parents(body: &NurbsBody, pose: MetamorphicPose) -> Vec<NormalizedParent> {
    body.parents
        .iter()
        .map(|parent| normalized_parent(parent, pose))
        .collect()
}

fn measure_q(value: &Q) -> RationalMeasure {
    RationalMeasure {
        numerator: value.numer().to_i128().unwrap(),
        denominator: value.denom().to_i128().unwrap(),
    }
}

fn assert_floor_and_neighbors_exact(
    before: &NurbsBody,
    floor_feature: &str,
    wall_feature: &str,
    edit: &solidcraft_trivariate::section_patches::NativeCapEdit,
) {
    assert_eq!(edit.body.parents.len(), before.parents.len());
    assert_eq!(
        edit.body.parents.iter().map(|p| &p.id).collect::<Vec<_>>(),
        before.parents.iter().map(|p| &p.id).collect::<Vec<_>>(),
        "parent identities and order are retained"
    );
    assert_eq!(
        edit.body.interfaces, before.interfaces,
        "interface maps and orientations are unchanged"
    );
    let floor_ids = before
        .boundary_regions
        .iter()
        .filter(|region| region.feature == floor_feature)
        .map(|region| region.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floor_ids.is_empty());
    for id in &floor_ids {
        assert_eq!(
            edit.body.parent(id).unwrap(),
            before.parent(id).unwrap(),
            "floor parent {id} is exact"
        );
    }
    let floor_before = before
        .boundary_regions
        .iter()
        .filter(|region| region.feature == floor_feature)
        .cloned()
        .collect::<Vec<_>>();
    let floor_after = edit
        .body
        .boundary_regions
        .iter()
        .filter(|region| region.feature == floor_feature)
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(floor_after, floor_before, "floor design regions are exact");
    let wall_ids = before
        .boundary_regions
        .iter()
        .filter(|region| region.feature == wall_feature)
        .map(|region| region.region.parent_id.as_str())
        .collect::<BTreeSet<_>>();
    assert!(!edit.changed.is_empty());
    assert!(edit.changed.iter().all(|id| wall_ids.contains(id.as_str())));
    for parent in &before.parents {
        if !edit.changed.contains(&parent.id) {
            assert_eq!(
                edit.body.parent(&parent.id).unwrap(),
                parent,
                "untouched parent {} is exact",
                parent.id
            );
        }
    }
    edit.body.validate_structure().unwrap();
    edit.body.validate_interface_orientation().unwrap();
}

#[test]
fn edits_only_the_opening_rim_and_preserves_the_blind_floor() {
    let source_body = source();
    let pocket = request();
    let edit = blind_pocket(&source_body, &pocket, &frame()).unwrap();
    assert_eq!(edit.body.parents.len(), 5);
    let before = edit.body.clone();
    let floor_parent = before
        .boundary_regions
        .iter()
        .find(|region| region.feature == "feature/pocket/floor")
        .expect("floor region")
        .region
        .parent_id
        .clone();
    let floor_regions: Vec<_> = before
        .boundary_regions
        .iter()
        .filter(|region| region.feature == "feature/pocket/floor")
        .cloned()
        .collect();
    let result = edit_cap(
        &edit.body,
        &NativeCapSelection {
            wall_feature: "feature/pocket/wall".into(),
            upper: true,
        },
        EdgeOperation::Fillet {
            radius_mm: measure(1, 2),
        },
    )
    .unwrap_or_else(|error| panic!("upper opening-rim fillet refused: {error}"));
    assert_eq!(edit.body, before, "source pocket must remain unchanged");
    assert!(
        !result.changed.contains(&floor_parent),
        "floor parent must stay byte-identical"
    );
    assert_eq!(
        result.body.parent(&floor_parent).unwrap(),
        before.parent(&floor_parent).unwrap()
    );
    assert_eq!(
        result.body.interfaces, before.interfaces,
        "floor interfaces remain the same exact maps"
    );
    assert_eq!(
        result
            .body
            .boundary_regions
            .iter()
            .filter(|r| r.feature == "feature/pocket/floor")
            .cloned()
            .collect::<Vec<_>>(),
        floor_regions
    );
    result.body.validate_structure().unwrap();
    result.body.validate_interface_orientation().unwrap();
    let wrong_rim = edit_cap(
        &before,
        &NativeCapSelection {
            wall_feature: "feature/pocket/wall".into(),
            upper: false,
        },
        EdgeOperation::Fillet {
            radius_mm: measure(1, 2),
        },
    );
    assert_eq!(
        wrong_rim.unwrap_err(),
        "native_cap_blind_wall_not_at_selected_cap"
    );
    assert_eq!(before, edit.body, "wrong-rim refusal is atomic");
    let reaches_floor = edit_cap(
        &before,
        &NativeCapSelection {
            wall_feature: "feature/pocket/wall".into(),
            upper: true,
        },
        EdgeOperation::Fillet {
            radius_mm: measure(2, 1),
        },
    );
    assert_eq!(
        reaches_floor.unwrap_err(),
        "native_cap_blind_floor_clearance"
    );
    assert_eq!(before, edit.body, "floor-clearance refusal is atomic");

    let regular_source = source();
    let regular_pocket = blind_pocket_with_mode(
        &regular_source,
        &request(),
        &frame(),
        PocketConstructionMode::RegularOnly,
    )
    .unwrap();
    assert!(matches!(
        regular_pocket.construction,
        PocketConstruction::RegularNine { .. }
    ));
    assert_eq!(regular_pocket.body.parents.len(), 9);
    let regular_before = regular_pocket.body.clone();
    let regular_edit = edit_blind_pocket_opening_rim(
        &regular_before,
        &NativeCapSelection {
            wall_feature: "feature/pocket/wall".into(),
            upper: true,
        },
        &frame(),
        EdgeOperation::Chamfer {
            setback_first_mm: measure(1, 4),
            setback_second_mm: measure(1, 4),
        },
    )
    .unwrap_or_else(|error| panic!("regular-nine opening chamfer refused: {error}"));
    assert_floor_and_neighbors_exact(
        &regular_before,
        "feature/pocket/floor",
        "feature/pocket/wall",
        &regular_edit,
    );
}

#[test]
fn connected_opening_rims_accept_fifty_generated_pose_and_scale_cases() {
    let mut accepted = 0;
    for case in 0..50 {
        let (source, pocket, frame) = generated_case(case);
        let baseline = source.clone();
        let pocketed = blind_pocket_in_connected_body(&source, "target", &pocket, &frame)
            .unwrap_or_else(|error| panic!("case {case}: pocket construction refused: {error}"));
        assert_eq!(source, baseline, "case {case}: source changed");
        assert_eq!(
            pocketed.construction,
            PocketConstruction::CompactCoons,
            "case {case}: expected the nominal compact construction"
        );
        assert_eq!(
            pocketed.body.parents.len(),
            source.parents.len() + 4,
            "case {case}: compact pocket parent count"
        );
        let before = pocketed.body.clone();
        let wall_feature = format!("feature/{}/wall", pocket.contour);
        let floor_feature = format!("feature/{}/floor", pocket.contour);
        let selection = NativeCapSelection {
            wall_feature: wall_feature.clone(),
            upper: pocket.entry == PocketEntry::Upper,
        };
        let size = measure_q(&(&pocket.radius / q(16, 1)));
        let operations = [
            EdgeOperation::Fillet {
                radius_mm: size.clone(),
            },
            EdgeOperation::Chamfer {
                setback_first_mm: size.clone(),
                setback_second_mm: size.clone(),
            },
        ];
        for operation in operations {
            let operation_description = format!("{operation:?}");
            let edit = edit_blind_pocket_opening_rim(&before, &selection, &frame, operation)
                .unwrap_or_else(|error| {
                    panic!(
                        "case {case} {pocket:?}, {operation_description}: opening-rim edit refused: {error}"
                    )
                });
            assert_floor_and_neighbors_exact(&before, &floor_feature, &wall_feature, &edit);
            assert!(
                edit.certified_cells > 0,
                "case {case}: no 3D cells certified"
            );
            assert_eq!(
                edit.body.parent("neighbor").unwrap(),
                before.parent("neighbor").unwrap(),
                "case {case}: connected neighbor changed"
            );
        }
        if case == 0 {
            let wrong_cap = NativeCapSelection {
                wall_feature: wall_feature.clone(),
                upper: pocket.entry != PocketEntry::Upper,
            };
            let refusal = edit_blind_pocket_opening_rim(
                &before,
                &wrong_cap,
                &frame,
                EdgeOperation::Fillet {
                    radius_mm: measure(1, 4),
                },
            );
            assert_eq!(
                refusal.unwrap_err(),
                "native_cap_blind_wall_not_at_selected_cap"
            );
            assert_eq!(before, pocketed.body, "wrong-cap refusal is atomic");
            let reaches_floor = edit_blind_pocket_opening_rim(
                &before,
                &selection,
                &frame,
                EdgeOperation::Fillet {
                    radius_mm: measure_q(&pocket.depth),
                },
            );
            assert_eq!(
                reaches_floor.unwrap_err(),
                "native_cap_blind_floor_clearance"
            );
            assert_eq!(before, pocketed.body, "floor-clearance refusal is atomic");
        }
        accepted += 1;
    }
    assert_eq!(accepted, 50);
}

#[test]
fn one_connected_rim_witness_is_invariant_under_exact_pose_and_scale_changes() {
    let (source, pocket, frame) = generated_case(0);
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let signed_permutation = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
    let poses = [
        MetamorphicPose {
            translation: [0; 3],
            rotation: identity,
            scale: 1,
        },
        MetamorphicPose {
            translation: [37, -29, 11],
            rotation: identity,
            scale: 1,
        },
        MetamorphicPose {
            translation: [-13, 23, 31],
            rotation: signed_permutation,
            scale: 1,
        },
        MetamorphicPose {
            translation: [0; 3],
            rotation: identity,
            scale: 2,
        },
    ];
    let base_size = &pocket.radius / q(16, 1);

    for chamfer in [false, true] {
        let mut reference = None;
        for pose in poses {
            let (variant_source, variant_pocket, variant_frame) =
                transformed_case(&source, &pocket, &frame, pose);
            let pocketed = blind_pocket_in_connected_body(
                &variant_source,
                "target",
                &variant_pocket,
                &variant_frame,
            )
            .expect("transformed connected pocket is admitted");
            assert_eq!(pocketed.construction, PocketConstruction::CompactCoons);
            assert_eq!(
                pocketed.body.parents.len(),
                variant_source.parents.len() + 4
            );
            let wall_feature = format!("feature/{}/wall", variant_pocket.contour);
            let floor_feature = format!("feature/{}/floor", variant_pocket.contour);
            let selection = NativeCapSelection {
                wall_feature,
                upper: variant_pocket.entry == PocketEntry::Upper,
            };
            let requested_size = &base_size * q(pose.scale, 1);
            let edit = edit_blind_pocket_opening_rim(
                &pocketed.body,
                &selection,
                &variant_frame,
                if chamfer {
                    EdgeOperation::Chamfer {
                        setback_first_mm: measure_q(&requested_size),
                        setback_second_mm: measure_q(&requested_size),
                    }
                } else {
                    EdgeOperation::Fillet {
                        radius_mm: measure_q(&requested_size),
                    }
                },
            )
            .unwrap_or_else(|error| {
                panic!(
                    "pose {pose:?}, case {chamfer}: transformed opening-rim treatment refused: {error}"
                )
            });
            assert_floor_and_neighbors_exact(
                &pocketed.body,
                &floor_feature,
                &selection.wall_feature,
                &edit,
            );
            let normalized = normalized_parents(&edit.body, pose);
            if let Some(expected) = &reference {
                assert_eq!(
                    &normalized, expected,
                    "same witness must have exactly equal normalized parent maps"
                );
            } else {
                reference = Some(normalized);
            }
        }
    }
}

#[test]
fn larger_eccentric_rim_candidate_refuses_atomically() {
    let (source, pocket, frame) = generated_case(7);
    assert_eq!(pocket.radius, q(8, 3));
    let pocketed = blind_pocket_in_connected_body(&source, "target", &pocket, &frame).unwrap();
    let selection = NativeCapSelection {
        wall_feature: format!("feature/{}/wall", pocket.contour),
        upper: pocket.entry == PocketEntry::Upper,
    };
    let before = pocketed.body.clone();
    let result = edit_blind_pocket_opening_rim(
        &before,
        &selection,
        &frame,
        EdgeOperation::Fillet {
            radius_mm: measure_q(&(&pocket.radius * q(3, 16))),
        },
    );
    assert_eq!(
        result.unwrap_err(),
        "native_cap_cell_folds",
        "the larger generated candidate remains explicitly refused"
    );
    assert_eq!(before, pocketed.body, "certificate refusal is atomic");
}

#[test]
fn partial_interface_region_crossing_parent_span_exports_split_step() {
    let body = partial_interface_body();
    let original = body.clone();
    body.validate_structure().unwrap();
    body.validate_interface_orientation().unwrap();
    assert_eq!(body.parents.len(), 2);
    assert_eq!(
        body.parents.iter().map(affine_parent_volume).sum::<i64>(),
        1_250,
        "the independent affine oracle gives 10x10x10 + 5x10x5"
    );
    assert!(body
        .parents
        .iter()
        .all(|parent| parent.knots.iter().all(|knots| knots.len() == 4)));
    let step = body
        .export_step_split_edges()
        .expect("partial boundary faces remain closed");
    assert_eq!(
        step.matches("ADVANCED_FACE").count(),
        11,
        "all six target regions and five neighbor regions must be exported"
    );
    assert_eq!(
        body, original,
        "derived boundary extraction must not mutate native parents"
    );
}

#[test]
fn partial_region_restriction_handles_multispan_nonunit_tangent_axes() {
    let body = multispan_nonunit_region_body();
    let original = body.clone();
    body.validate_structure().unwrap();
    body.validate_interface_orientation().unwrap();
    let parent = &body.parents[0];
    assert_eq!(parent.domain().unwrap(), [[ratio(2, 1), ratio(6, 1)]; 3]);
    assert_eq!(parent.shape, [4, 2, 3]);
    assert_eq!(
        parent.knots[0],
        vec![
            ratio(2, 1),
            ratio(2, 1),
            ratio(3, 1),
            ratio(5, 1),
            ratio(6, 1),
            ratio(6, 1)
        ]
    );
    assert_eq!(
        parent.knots[2],
        vec![
            ratio(2, 1),
            ratio(2, 1),
            ratio(4, 1),
            ratio(6, 1),
            ratio(6, 1)
        ]
    );
    assert!(!parent.knots[0].contains(&ratio(5, 2)));
    assert!(!parent.knots[2].contains(&ratio(5, 2)));
    let step = body
        .export_step_split_edges()
        .expect("a partial region crossing several spans remains closed");
    assert_eq!(
        step.matches("ADVANCED_FACE").count(),
        8,
        "five full sides and three regions on the permuted upper face are retained"
    );
    assert_eq!(
        body, original,
        "temporary knot insertion leaves the parent unchanged"
    );
}

#[test]
fn connected_blind_pocket_and_opening_rim_export_split_step() {
    let (source, pocket, frame) = generated_case(0);
    let source_before = source.clone();
    let pocketed = blind_pocket_in_connected_body(&source, "target", &pocket, &frame).unwrap();
    let selection = NativeCapSelection {
        wall_feature: format!("feature/{}/wall", pocket.contour),
        upper: pocket.entry == PocketEntry::Upper,
    };
    let size = &pocket.radius / q(16, 1);
    let fillet = edit_blind_pocket_opening_rim(
        &pocketed.body,
        &selection,
        &frame,
        EdgeOperation::Fillet {
            radius_mm: measure_q(&size),
        },
    )
    .expect("the kernel fillet itself is certified");
    let chamfer = edit_blind_pocket_opening_rim(
        &pocketed.body,
        &selection,
        &frame,
        EdgeOperation::Chamfer {
            setback_first_mm: measure_q(&size),
            setback_second_mm: measure_q(&size),
        },
    )
    .expect("the kernel chamfer itself is certified");

    let observations = [
        ("source", source.export_step_split_edges()),
        ("pocket", pocketed.body.export_step_split_edges()),
        ("fillet", fillet.body.export_step_split_edges()),
        ("chamfer", chamfer.body.export_step_split_edges()),
    ];
    assert!(
        observations.iter().all(|(_, result)| result.is_ok()),
        "all native split-edge STEP paths should export: {observations:#?}"
    );
    if let Some(directory) = std::env::var_os("SCT_STEP_OUTPUT_DIR") {
        let directory = std::path::PathBuf::from(directory);
        std::fs::create_dir_all(&directory).unwrap();
        for (name, result) in &observations {
            std::fs::write(
                directory.join(format!("{name}.step")),
                result.as_ref().unwrap(),
            )
            .unwrap();
        }
    }
    assert_eq!(
        source, source_before,
        "export must not mutate native parents"
    );
}

#[test]
#[ignore = "diagnostic only: the legacy conforming-view exporter is not a qualification gate"]
fn connected_blind_pocket_and_opening_rim_legacy_step_compatibility_diagnostic() {
    let (source, pocket, frame) = generated_case(0);
    let pocketed = blind_pocket_in_connected_body(&source, "target", &pocket, &frame).unwrap();
    let selection = NativeCapSelection {
        wall_feature: format!("feature/{}/wall", pocket.contour),
        upper: pocket.entry == PocketEntry::Upper,
    };
    let size = &pocket.radius / q(16, 1);
    let fillet = edit_blind_pocket_opening_rim(
        &pocketed.body,
        &selection,
        &frame,
        EdgeOperation::Fillet {
            radius_mm: measure_q(&size),
        },
    )
    .expect("the kernel fillet itself is certified");
    let chamfer = edit_blind_pocket_opening_rim(
        &pocketed.body,
        &selection,
        &frame,
        EdgeOperation::Chamfer {
            setback_first_mm: measure_q(&size),
            setback_second_mm: measure_q(&size),
        },
    )
    .expect("the kernel chamfer itself is certified");
    let diagnostics = [
        ("source", source.export_step().map(|s| s.len())),
        ("pocket", pocketed.body.export_step().map(|s| s.len())),
        ("fillet", fillet.body.export_step().map(|s| s.len())),
        ("chamfer", chamfer.body.export_step().map(|s| s.len())),
    ];
    eprintln!("legacy STEP compatibility: {diagnostics:#?}");
}

#[test]
#[ignore = "T3 discrete-size sweep: 200 native 3D certificates across 50 seeded bodies"]
fn opening_rim_accepts_r12_and_r8_on_fifty_seeded_connected_bodies() {
    let mut accepted = 0;
    for case in 0..50 {
        let (source, pocket, frame) = generated_case(case);
        let pocketed = blind_pocket_in_connected_body(&source, "target", &pocket, &frame)
            .unwrap_or_else(|error| panic!("case {case}: pocket refused: {error}"));
        let before = pocketed.body;
        let wall_feature = format!("feature/{}/wall", pocket.contour);
        let floor_feature = format!("feature/{}/floor", pocket.contour);
        let selection = NativeCapSelection {
            wall_feature: wall_feature.clone(),
            upper: pocket.entry == PocketEntry::Upper,
        };
        for divisor in [12, 8] {
            let size = &pocket.radius / q(divisor, 1);
            let operations = [
                (
                    "fillet",
                    EdgeOperation::Fillet {
                        radius_mm: measure_q(&size),
                    },
                ),
                (
                    "symmetric chamfer",
                    EdgeOperation::Chamfer {
                        setback_first_mm: measure_q(&size),
                        setback_second_mm: measure_q(&size),
                    },
                ),
            ];
            for (name, operation) in operations {
                let edit = edit_blind_pocket_opening_rim(&before, &selection, &frame, operation)
                    .unwrap_or_else(|error| {
                        panic!("case {case}, radius/{divisor}, {name}: {error}")
                    });
                assert_floor_and_neighbors_exact(&before, &floor_feature, &wall_feature, &edit);
                assert!(edit.certified_cells > 0);
                accepted += 1;
            }
        }
    }
    assert_eq!(accepted, 200);
}

/// For the complete circle the independent meridian equation is
/// rho = R - a + a |z-zfloor| / b at every intermediate height.
#[test]
fn floor_chamfer_certifies_and_matches_cone_on_fifty_connected_pockets() {
    use solidcraft_trivariate::edge_ops::request::design_face_name;
    use solidcraft_trivariate::json::object;
    use solidcraft_trivariate::section_patches::{
        BlindPocketRequest, NativeHistory, NativeOperation,
    };
    let mut exported = 0;
    for case in 0..150 {
        let (mut source, pocket, frame) = generated_case(case);
        let upper = pocket.entry == PocketEntry::Upper;
        let role = if upper { "cap_end" } else { "cap_start" };
        for r in &mut source.boundary_regions {
            if r.region.axis == 2 && r.region.upper == upper && r.region.parent_id == "target" {
                r.lineage = object([
                    ("role", Json::String(role.into())),
                    ("operation_id", Json::String("stock-op".into())),
                ]);
            }
        }
        let neighbor = source.parent("neighbor").unwrap().clone();
        let mut h = NativeHistory::new(source).unwrap();
        h.push_operation(
            NativeOperation::BlindPocket {
                request: BlindPocketRequest {
                    pocket: pocket.clone(),
                    frame: frame.clone(),
                    sketch_feature: "circle-sketch".into(),
                    entities: vec![pocket.entity.clone()],
                    host_entry_face: "entry".into(),
                    entry_face_identity: design_face_name("stock-op", role, None),
                    entry_region: None,
                    target_parent_hint: None,
                },
            },
            None,
        )
        .unwrap();
        let selection = NativeCapSelection {
            wall_feature: format!("feature/{}/wall", pocket.contour),
            upper: !upper,
        };
        let before_shell = h.body().export_step_split_edges();
        let a = &pocket.radius / q(4, 1);
        let b = &pocket.depth / q(5, 1);
        h.push(
            selection,
            EdgeOperation::Chamfer {
                setback_first_mm: measure_q(&a),
                setback_second_mm: measure_q(&b),
            },
        )
        .unwrap_or_else(|e| panic!("case {case}: {e}"));
        let body = h.body();
        assert_eq!(body.parent("neighbor").unwrap(), &neighbor);
        assert_eq!(body.parents.len(), 6);
        match before_shell {
            Ok(_) => {
                body.export_step_split_edges()
                    .unwrap_or_else(|e| panic!("case {case}: {e}"));
                exported += 1;
            }
            Err(e) => eprintln!("case {case}: source pocket STEP refused before treatment: {e}"),
        }
        let mut tested = 0;
        for r in body
            .boundary_regions
            .iter()
            .filter(|r| r.lineage.field("role").and_then(Json::text) == Ok("cap_chamfer"))
        {
            let side = &r.region;
            let parent = body.parent(&side.parent_id).unwrap();
            let dom = parent.domain().unwrap();
            let mut uvw = [Ratio::zero(); 3];
            uvw[side.axis] = dom[side.axis][usize::from(side.upper)];
            let to_q = |v: Ratio| Q::new(v.numerator().into(), v.denominator().into());
            let to_r = |v: &Q| {
                Ratio::new(v.numer().to_i128().unwrap(), v.denom().to_i128().unwrap()).unwrap()
            };
            let [u0, u1] = side.domain[0].map(to_q);
            uvw[1 - side.axis] = to_r(&((&u0 + u1) / q(2, 1)));
            let [lo, hi] = side.domain[1].map(to_q);
            let mut zvals = Vec::new();
            for l in [q(0, 1), q(1, 3), q(1, 1)] {
                let t = if upper { l.clone() } else { q(1, 1) - &l };
                uvw[2] = to_r(&(&lo + (&hi - &lo) * t));
                let point = parent.evaluate(uvw).unwrap().point;
                let local = |axis: &[Q; 3]| {
                    (0..3)
                        .map(|d| (&point[d] - &frame.origin[d]) * &axis[d])
                        .sum::<Q>()
                };
                let x = local(&frame.x_axis) - &pocket.centre[0];
                let y = local(&frame.y_axis) - &pocket.centre[1];
                let radius = &pocket.radius - &a + &a * &l;
                assert_eq!(&x * &x + &y * &y, &radius * &radius, "case {case}, t={l}");
                zvals.push(local(&frame.normal));
            }
            let dz = if upper { b.clone() } else { -b.clone() };
            assert_eq!(&zvals[1] - &zvals[0], &dz / q(3, 1));
            assert_eq!(&zvals[2] - &zvals[0], dz);
            tested += 1;
        }
        assert_eq!(tested, 4);
        if exported == 50 {
            break;
        }
    }
    assert_eq!(exported, 50);
}
