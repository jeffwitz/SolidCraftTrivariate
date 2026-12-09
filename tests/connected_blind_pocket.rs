pub use solidcraft_trivariate::{json, nurbs_body, nurbs_interface, section_patches};

#[path = "../src/section_patches/connected_blind_pocket.rs"]
mod connected_blind_pocket;

use connected_blind_pocket::blind_pocket_in_connected_body;
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::incidence::Orientation;
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use solidcraft_trivariate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{CircularBlindPocket, PocketEntry, PocketFrame};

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

#[test]
fn connected_blind_pocket_preserves_partial_interfaces_on_fifty_seeded_cases() {
    for seed in 0..50 {
        let (source, request, frame) = connected_body_case(seed);
        source.validate_structure().unwrap();
        source.validate_interface_orientation().unwrap();
        let baseline = source.clone();
        let neighbor = source.parents[1].clone();
        let old_interface = baseline.interfaces[0].clone();
        let old_certificate = old_interface
            .compare(
                baseline.parent("target").unwrap(),
                baseline.parent("neighbor").unwrap(),
            )
            .unwrap();

        let edit = blind_pocket_in_connected_body(&source, "target", &request, &frame)
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));

        assert_eq!(source, baseline, "seed {seed}: input mutated");
        assert_eq!(edit.body.parents.len(), 10, "seed {seed}: parent count");
        assert_eq!(
            edit.body.interfaces.len(),
            17,
            "seed {seed}: interface count"
        );
        assert_eq!(edit.created.len(), 9, "seed {seed}: created IDs");
        assert_eq!(
            edit.body.parent("neighbor").unwrap(),
            &neighbor,
            "seed {seed}: neighboring parent changed"
        );
        let external_link = edit
            .body
            .interfaces
            .iter()
            .find(|link| link.first.parent_id == "neighbor" || link.second.parent_id == "neighbor")
            .unwrap_or_else(|| panic!("seed {seed}: transferred interface missing"));
        assert!(
            edit.created[..4].contains(&external_link.first.parent_id),
            "seed {seed}: interface did not map to a ring parent"
        );
        assert_eq!(external_link.first.domain, old_interface.first.domain);
        assert_eq!(external_link.first.axis, old_interface.first.axis);
        assert_eq!(external_link.first.upper, old_interface.first.upper);
        assert_eq!(external_link.second, old_interface.second);
        let new_certificate = external_link
            .compare(
                edit.body.parent(&external_link.first.parent_id).unwrap(),
                edit.body.parent(&external_link.second.parent_id).unwrap(),
            )
            .unwrap_or_else(|error| panic!("seed {seed}: exact interface failed: {error:?}"));
        assert!(
            old_certificate.compared_cells > 0,
            "seed {seed}: source trace"
        );
        assert!(
            new_certificate.compared_cells > 0,
            "seed {seed}: result trace"
        );
        edit.body
            .validate_structure()
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));
        edit.body
            .validate_interface_orientation()
            .unwrap_or_else(|error| panic!("seed {seed}: {error}"));
    }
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
