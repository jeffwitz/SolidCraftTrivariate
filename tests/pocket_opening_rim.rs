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

fn generated_case(case: usize) -> (NurbsBody, CircularBlindPocket, PocketFrame) {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, 1], [0, -1, 0]],
        [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let scale = 1 + (case % 3) as i64;
    let width = (6 + (case % 5) as i64) * scale;
    let height = (7 + ((case / 5) % 4) as i64) * scale;
    let stock_depth = (8 + 2 * ((case / 7) % 3) as i64) * scale;
    let axes = frames[case % frames.len()];
    let origin = [
        case as i64 * 5 - 100,
        31 - case as i64 * 3,
        4 + case as i64 % 7,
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
    let pocket = CircularBlindPocket {
        contour: format!("pocket-{case}"),
        operation_id: format!("pocket-op-{case}"),
        entity: format!("circle-{case}"),
        centre: [q(width, 2), q(height, 2)],
        radius: q(width.min(height), [3, 4, 5][case % 3]),
        depth: q(stock_depth * [1, 1, 1, 2][case % 4], [4, 3, 2, 5][case % 4]),
        entry: if case % 2 == 0 {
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
        let size = measure(1 + (case % 3) as i128, 4);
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
            let edit = edit_blind_pocket_opening_rim(&before, &selection, &frame, operation)
                .unwrap_or_else(|error| panic!("case {case}: opening-rim edit refused: {error}"));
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
