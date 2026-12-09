pub use solidcraft_trivariate::{json, nurbs_body, nurbs_interface, section_patches};

use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::incidence::Orientation;
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use solidcraft_trivariate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    blind_pocket_in_connected_body, blind_pocket_with_mode, CircularBlindPocket,
    PocketConstruction, PocketConstructionMode, PocketEntry, PocketFrame,
};
use std::collections::BTreeSet;

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn ratio(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}

fn unit() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}

fn region(parent_id: &str, axis: usize, upper: bool, domain: [[Ratio; 2]; 2]) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: parent_id.into(),
        axis,
        upper,
        domain,
    }
}

fn design(region: BoundaryRegion, feature: &str) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region,
        feature: feature.into(),
        lineage: Json::Null,
        metadata: Json::Object(Default::default()),
    }
}

fn prism(id: &str, origin: [i64; 3], extents: [i64; 3], axes: [[i64; 3]; 3]) -> NurbsVolume {
    let knots = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                let local = [
                    i as i64 * extents[0],
                    j as i64 * extents[1],
                    k as i64 * extents[2],
                ];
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

fn all_faces_except(parent_id: &str, omitted: &[(usize, bool)]) -> Vec<DesignBoundaryRegion> {
    (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .filter(|face| !omitted.contains(face))
        .map(|(axis, upper)| {
            design(
                region(parent_id, axis, upper, [unit(), unit()]),
                &format!("{parent_id}/face/{axis}/{upper}"),
            )
        })
        .collect()
}

fn frame_at(origin: [i64; 3], axes: [[i64; 3]; 3]) -> PocketFrame {
    PocketFrame {
        origin: origin.map(|value| q(value, 1)),
        x_axis: axes[0].map(|value| q(value, 1)),
        y_axis: axes[1].map(|value| q(value, 1)),
        normal: axes[2].map(|value| q(value, 1)),
    }
}

fn axes_for(index: usize) -> [[i64; 3]; 3] {
    [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, 1], [0, -1, 0]],
    ][index % 4]
}

fn connected_body_case(seed: usize) -> (NurbsBody, CircularBlindPocket, PocketFrame) {
    let target_id = "target";
    let neighbor_id = "neighbor";
    let scale = 1 + (seed % 3) as i64;
    let width = (4 + (seed % 3) as i64) * scale;
    let height = (4 + ((seed / 3) % 3) as i64) * scale;
    let depth = (4 + 2 * ((seed / 9) % 3) as i64) * scale;
    let axes = axes_for(seed);
    let origin = [7 * seed as i64, -3 * seed as i64, 2 * seed as i64];
    let neighbor_origin = std::array::from_fn(|axis| origin[axis] + axes[0][axis] * width);
    let neighbor_depth = depth / 2;
    let mut boundary_regions = all_faces_except(target_id, &[(0, true)]);
    boundary_regions.push(design(
        region(target_id, 0, true, [unit(), [ratio(1, 2), Ratio::one()]]),
        "target/shared-side-exposed-remainder",
    ));
    boundary_regions.extend(all_faces_except(neighbor_id, &[(0, false)]));
    let interface = VolumeInterface {
        first: region(target_id, 0, true, [unit(), [Ratio::zero(), ratio(1, 2)]]),
        second: region(neighbor_id, 0, false, [unit(), unit()]),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    let source = NurbsBody {
        parents: vec![
            prism(target_id, origin, [width, height, depth], axes),
            prism(
                neighbor_id,
                neighbor_origin,
                [(2 + (seed % 3) as i64) * scale, height, neighbor_depth],
                axes,
            ),
        ],
        interfaces: vec![interface],
        boundary_regions,
        embedded_edges: Vec::new(),
    };
    let request = CircularBlindPocket {
        contour: format!("blind-pocket-{seed}"),
        operation_id: format!("blind-pocket-op-{seed}"),
        entity: format!("circle-{seed}"),
        centre: [q(width, 2), q(height, 2)],
        radius: q((1 + (seed % 3) as i64) * scale, 2),
        depth: q((1 + (seed % 2) as i64) * scale, 1),
        entry: if seed % 2 == 0 {
            PocketEntry::Upper
        } else {
            PocketEntry::Lower
        },
    };
    (source, request, frame_at(origin, axes))
}

fn cap_connected_body() -> NurbsBody {
    let target_id = "lower";
    let neighbor_id = "upper";
    let mut boundary_regions = all_faces_except(target_id, &[(2, true)]);
    boundary_regions.extend(all_faces_except(neighbor_id, &[(2, false)]));
    NurbsBody {
        parents: vec![
            prism(
                target_id,
                [0, 0, 0],
                [4, 4, 4],
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            ),
            prism(
                neighbor_id,
                [0, 0, 4],
                [4, 4, 2],
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            ),
        ],
        interfaces: vec![VolumeInterface {
            first: region(target_id, 2, true, [unit(), unit()]),
            second: region(neighbor_id, 2, false, [unit(), unit()]),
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

fn pocket(depth: Q) -> CircularBlindPocket {
    CircularBlindPocket {
        contour: "blind-pocket".into(),
        operation_id: "blind-pocket-op".into(),
        entity: "circle".into(),
        centre: [q(2, 1), q(2, 1)],
        radius: q(1, 2),
        depth,
        entry: PocketEntry::Upper,
    }
}

fn assert_replacement_counts(
    source: &NurbsBody,
    edit: &solidcraft_trivariate::section_patches::BlindPocketEdit,
) {
    let expected_created = match &edit.construction {
        PocketConstruction::CompactCoons => 5,
        PocketConstruction::RegularNine { .. } => 9,
    };
    assert_eq!(edit.created.len(), expected_created);
    assert_eq!(
        edit.body.parents.len(),
        source.parents.len() + expected_created - 1
    );
    let unique = edit.created.iter().collect::<BTreeSet<_>>();
    assert_eq!(unique.len(), edit.created.len());
    for id in &edit.created {
        assert!(
            edit.body.parent(id).is_ok(),
            "created parent {id} is missing"
        );
    }
}

fn assert_preserved_interfaces(
    source: &NurbsBody,
    edit: &solidcraft_trivariate::section_patches::BlindPocketEdit,
    target_id: &str,
) {
    let mut matched = BTreeSet::new();
    for old in source
        .interfaces
        .iter()
        .filter(|link| link.first.parent_id == target_id || link.second.parent_id == target_id)
    {
        let target_is_first = old.first.parent_id == target_id;
        let old_target = if target_is_first {
            &old.first
        } else {
            &old.second
        };
        let old_neighbor = if target_is_first {
            &old.second
        } else {
            &old.first
        };
        let old_certificate = old
            .compare(
                source.parent(&old.first.parent_id).unwrap(),
                source.parent(&old.second.parent_id).unwrap(),
            )
            .unwrap();
        let candidates = edit
            .body
            .interfaces
            .iter()
            .enumerate()
            .filter(|(_, candidate)| {
                let (candidate_target, candidate_neighbor) = if target_is_first {
                    (&candidate.first, &candidate.second)
                } else {
                    (&candidate.second, &candidate.first)
                };
                candidate_neighbor == old_neighbor
                    && candidate.orientation == old.orientation
                    && candidate_target.parent_id != target_id
                    && candidate_target.axis == old_target.axis
                    && candidate_target.upper == old_target.upper
                    && candidate_target.domain == old_target.domain
            })
            .collect::<Vec<_>>();
        assert_eq!(
            candidates.len(),
            1,
            "interface was not transferred uniquely"
        );
        let (index, new) = candidates[0];
        assert!(
            matched.insert(index),
            "two source interfaces map to one result"
        );
        let (new_target, new_neighbor) = if target_is_first {
            (&new.first, &new.second)
        } else {
            (&new.second, &new.first)
        };
        assert!(edit.created.contains(&new_target.parent_id));
        assert_eq!(new_neighbor, old_neighbor, "neighbor parameter map changed");
        let mut expected_target = old_target.clone();
        expected_target.parent_id = new_target.parent_id.clone();
        assert_eq!(new_target, &expected_target, "target parameter map changed");
        let new_certificate = new
            .compare(
                edit.body.parent(&new.first.parent_id).unwrap(),
                edit.body.parent(&new.second.parent_id).unwrap(),
            )
            .unwrap_or_else(|error| panic!("transferred exact interface failed: {error:?}"));
        assert!(old_certificate.compared_cells > 0);
        assert!(new_certificate.compared_cells > 0);
    }
    assert_eq!(
        matched.len(),
        source
            .interfaces
            .iter()
            .filter(|link| {
                link.first.parent_id == target_id || link.second.parent_id == target_id
            })
            .count()
    );
}

fn multiple_lateral_interfaces_body() -> NurbsBody {
    let target_id = "target";
    let x_neighbor_id = "neighbor-x";
    let y_neighbor_id = "neighbor-y";
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let y_neighbor_axes = [[0, 0, -1], [0, 1, 0], [1, 0, 0]];
    let mut boundary_regions = all_faces_except(target_id, &[(0, true), (1, true)]);
    boundary_regions.push(design(
        region(
            target_id,
            0,
            true,
            [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
        ),
        "target/x-interface-remainder",
    ));
    boundary_regions.push(design(
        region(
            target_id,
            1,
            true,
            [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
        ),
        "target/y-interface-remainder",
    ));
    boundary_regions.extend(all_faces_except(x_neighbor_id, &[(0, false)]));
    boundary_regions.extend(all_faces_except(y_neighbor_id, &[(1, false)]));
    NurbsBody {
        parents: vec![
            prism(target_id, [0, 0, 0], [6, 6, 4], identity),
            prism(x_neighbor_id, [6, 0, 0], [2, 3, 4], identity),
            prism(y_neighbor_id, [0, 6, 4], [4, 2, 3], y_neighbor_axes),
        ],
        interfaces: vec![
            VolumeInterface {
                first: region(
                    target_id,
                    0,
                    true,
                    [[ratio(0, 1), ratio(1, 2)], [ratio(0, 1), ratio(1, 1)]],
                ),
                second: region(x_neighbor_id, 0, false, [unit(), unit()]),
                orientation: Orientation {
                    swap: false,
                    flip_first: false,
                    flip_second: false,
                },
            },
            VolumeInterface {
                first: region(
                    target_id,
                    1,
                    true,
                    [[ratio(0, 1), ratio(1, 2)], [ratio(0, 1), ratio(1, 1)]],
                ),
                second: region(y_neighbor_id, 1, false, [unit(), unit()]),
                orientation: Orientation {
                    swap: true,
                    flip_first: false,
                    flip_second: true,
                },
            },
        ],
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn connected_storage_fallback_case() -> (NurbsBody, NurbsBody, CircularBlindPocket, PocketFrame) {
    let axes = [[0, 1, 0], [0, 0, 1], [1, 0, 0]];
    let origin = [-67, 0, 12];
    let target = prism("target", origin, [8, 7, 13], axes);
    let neighbor_origin = std::array::from_fn(|axis| origin[axis] - 2 * axes[0][axis]);
    let neighbor = prism("neighbor", neighbor_origin, [2, 7, 13], axes);
    let mut boundary_regions = all_faces_except("target", &[(0, false)]);
    boundary_regions.extend(all_faces_except("neighbor", &[(0, true)]));
    let interface = VolumeInterface {
        first: region("neighbor", 0, true, [unit(), unit()]),
        second: region("target", 0, false, [unit(), unit()]),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    let body = NurbsBody {
        parents: vec![neighbor, target.clone()],
        interfaces: vec![interface],
        boundary_regions,
        embedded_edges: Vec::new(),
    };
    let isolated = NurbsBody {
        parents: vec![target],
        interfaces: Vec::new(),
        boundary_regions: all_faces_except("target", &[]),
        embedded_edges: Vec::new(),
    };
    let request = CircularBlindPocket {
        contour: "pocket-storage-fallback".into(),
        operation_id: "op-storage-fallback".into(),
        entity: "circle-storage-fallback".into(),
        centre: [q(752, 101), q(413, 101)],
        radius: q(1386, 2525),
        depth: q(1287, 100),
        entry: PocketEntry::Upper,
    };
    (body, isolated, request, frame_at(origin, axes))
}

fn target_last_with_reversed_interfaces(mut body: NurbsBody) -> NurbsBody {
    let parents = body.parents.clone();
    body.parents = vec![parents[1].clone(), parents[2].clone(), parents[0].clone()];
    for link in &mut body.interfaces {
        std::mem::swap(&mut link.first, &mut link.second);
        let orientation = link.orientation;
        link.orientation = if orientation.swap {
            Orientation {
                swap: true,
                flip_first: orientation.flip_second,
                flip_second: orientation.flip_first,
            }
        } else {
            orientation
        };
    }
    body
}

#[test]
fn connected_blind_pocket_preserves_partial_interfaces_on_fifty_seeded_cases() {
    let mut compact_cases = 0;
    let mut fallback_cases = 0;
    for seed in 0..50 {
        let (source, request, frame) = connected_body_case(seed);
        source.validate_structure().unwrap();
        source.validate_interface_orientation().unwrap();
        let baseline = source.clone();

        let edit = blind_pocket_in_connected_body(&source, "target", &request, &frame)
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));

        match &edit.construction {
            PocketConstruction::CompactCoons => compact_cases += 1,
            PocketConstruction::RegularNine { .. } => fallback_cases += 1,
        }

        assert_eq!(source, baseline, "seed {seed}: input mutated");
        assert_replacement_counts(&baseline, &edit);
        assert_preserved_interfaces(&baseline, &edit, "target");
        for original in baseline
            .parents
            .iter()
            .filter(|parent| parent.id != "target")
        {
            assert_eq!(
                edit.body.parent(&original.id).unwrap(),
                original,
                "seed {seed}: neighboring parent changed"
            );
        }
        edit.body
            .validate_structure()
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));
        edit.body
            .validate_interface_orientation()
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));
    }
    assert_eq!(
        compact_cases, 50,
        "seeded connected class should use compact fill"
    );
    assert_eq!(
        fallback_cases, 0,
        "seeded connected class unexpectedly fell back"
    );
}

#[test]
fn connected_blind_pocket_preserves_two_lateral_interfaces_with_swap_and_flip() {
    let source = multiple_lateral_interfaces_body();
    source.validate_structure().unwrap();
    source.validate_interface_orientation().unwrap();
    assert_eq!(source.interfaces.len(), 2);
    assert!(source.interfaces[1].orientation.swap);
    assert!(source.interfaces[1].orientation.flip_second);
    let baseline = source.clone();
    let neighbors = baseline.parents[1..].to_vec();
    let request = pocket(q(1, 1));
    let frame = frame_at([0, 0, 0], axes_for(0));

    let edit = blind_pocket_in_connected_body(&source, "target", &request, &frame)
        .unwrap_or_else(|error| panic!("two-face transfer: {error}"));

    assert_eq!(source, baseline);
    assert_eq!(edit.construction, PocketConstruction::CompactCoons);
    assert_replacement_counts(&baseline, &edit);
    assert_preserved_interfaces(&baseline, &edit, "target");
    for neighbor in &neighbors {
        assert_eq!(edit.body.parent(&neighbor.id).unwrap(), neighbor);
    }
    edit.body.validate_structure().unwrap();
    edit.body.validate_interface_orientation().unwrap();
}

#[test]
fn connected_blind_pocket_handles_nonzero_target_as_second_interface_side() {
    let source = target_last_with_reversed_interfaces(multiple_lateral_interfaces_body());
    source.validate_structure().unwrap();
    source.validate_interface_orientation().unwrap();
    assert_eq!(source.parents[2].id, "target");
    assert!(source
        .interfaces
        .iter()
        .all(|link| { link.first.parent_id != "target" && link.second.parent_id == "target" }));
    assert!(source.interfaces.iter().any(|link| {
        link.second.axis == 1
            && link.orientation.swap
            && link.orientation.flip_first
            && !link.orientation.flip_second
    }));
    let baseline = source.clone();
    let neighbors = baseline.parents[..2].to_vec();
    let request = pocket(q(1, 1));
    let frame = frame_at([0, 0, 0], axes_for(0));

    let edit = blind_pocket_in_connected_body(&source, "target", &request, &frame)
        .unwrap_or_else(|error| panic!("target on second interface side: {error}"));

    assert_eq!(source, baseline, "accepted operation mutated its input");
    assert_eq!(edit.construction, PocketConstruction::CompactCoons);
    assert_replacement_counts(&baseline, &edit);
    assert_eq!(edit.body.parents.len(), baseline.parents.len() + 4);
    assert_preserved_interfaces(&baseline, &edit, "target");
    for neighbor in &neighbors {
        assert_eq!(edit.body.parent(&neighbor.id).unwrap(), neighbor);
    }
    edit.body.validate_structure().unwrap();
    edit.body.validate_interface_orientation().unwrap();

    let mut near_miss = request;
    near_miss.centre[0] = q(1, 10);
    assert_eq!(
        blind_pocket_in_connected_body(&source, "target", &near_miss, &frame),
        Err("through_cut_crosses_parent_boundary")
    );
    assert_eq!(source, baseline, "near-miss refusal mutated its input");
}

#[test]
fn connected_blind_pocket_preserves_neighbor_on_regular_storage_fallback() {
    let (source, isolated, request, frame) = connected_storage_fallback_case();
    source.validate_structure().unwrap();
    source.validate_interface_orientation().unwrap();
    let baseline = source.clone();
    let neighbor = source.parent("neighbor").unwrap().clone();

    assert!(matches!(
        blind_pocket_with_mode(
            &isolated,
            &request,
            &frame,
            PocketConstructionMode::CompactOnly,
        ),
        Err("blind_pocket_coefficients_exceed_storage")
    ));
    let edit = blind_pocket_in_connected_body(&source, "target", &request, &frame)
        .unwrap_or_else(|error| panic!("connected regular fallback: {error}"));

    assert_eq!(source, baseline, "accepted operation mutated its input");
    assert_eq!(
        edit.construction,
        PocketConstruction::RegularNine {
            fallback_reason: "blind_pocket_compact_coefficients_exceed_storage",
        }
    );
    assert_replacement_counts(&baseline, &edit);
    assert_eq!(edit.body.parents.len(), baseline.parents.len() + 8);
    assert_preserved_interfaces(&baseline, &edit, "target");
    assert_eq!(edit.body.parent("neighbor").unwrap(), &neighbor);
    edit.body.validate_structure().unwrap();
    edit.body.validate_interface_orientation().unwrap();

    let mut near_miss = request;
    near_miss.centre[0] = q(1, 10);
    assert_eq!(
        blind_pocket_in_connected_body(&source, "target", &near_miss, &frame),
        Err("through_cut_crosses_parent_boundary")
    );
    assert_eq!(source, baseline, "near-miss refusal mutated its input");
}

#[test]
fn connected_blind_pocket_refusals_are_typed_and_atomic() {
    let (source, valid_request, frame) = connected_body_case(0);
    let baseline = source.clone();
    let mut invalid_depth = valid_request.clone();
    invalid_depth.depth = q(5, 1);
    assert_eq!(
        blind_pocket_in_connected_body(&source, "target", &invalid_depth, &frame),
        Err("blind_pocket_depth_outside_parent")
    );
    assert_eq!(source, baseline);

    let mut near_miss = valid_request;
    near_miss.centre[0] = q(1, 10);
    assert_eq!(
        blind_pocket_in_connected_body(&source, "target", &near_miss, &frame),
        Err("through_cut_crosses_parent_boundary")
    );
    assert_eq!(source, baseline);

    assert_eq!(
        blind_pocket_in_connected_body(&source, "missing", &pocket(q(1, 1)), &frame),
        Err("connected_blind_pocket_target_missing")
    );
    assert_eq!(source, baseline);

    let cap_connected = cap_connected_body();
    cap_connected.validate_structure().unwrap();
    let cap_baseline = cap_connected.clone();
    assert_eq!(
        blind_pocket_in_connected_body(
            &cap_connected,
            "lower",
            &pocket(q(1, 1)),
            &frame_at([0, 0, 0], axes_for(0)),
        ),
        Err("connected_blind_pocket_opposite_cap_interface_unsupported")
    );
    assert_eq!(cap_connected, cap_baseline);
}
