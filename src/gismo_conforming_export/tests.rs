use super::*;
use crate::{
    incidence::Orientation, json::object, nurbs_body::DesignBoundaryRegion,
    nurbs_interface::BoundaryRegion,
};

fn ratio(numerator: i128, denominator: i128) -> Ratio {
    Ratio::new(numerator, denominator).unwrap()
}

fn box_parent(id: &str, x0: i64, x1: i64, y1: i64) -> NurbsVolume {
    let controls = (0..=1)
        .flat_map(|u| {
            (0..=1).flat_map(move |v| (0..=1).map(move |w| [x0 + (x1 - x0) * u, y1 * v, w, 1]))
        })
        .collect();
    NurbsVolume::from_bezier(&BracketBlock {
        id: id.into(),
        degrees: [1; 3],
        controls,
    })
    .unwrap()
}

fn swapped_reversed_neighbor() -> NurbsVolume {
    let controls = (0..=1)
        .flat_map(|u| (0..=1).flat_map(move |v| (0..=1).map(move |w| [1 + u, w, 1 - v, 1])))
        .collect();
    NurbsVolume::from_bezier(&BracketBlock {
        id: "small-parent".into(),
        degrees: [1; 3],
        controls,
    })
    .unwrap()
}

fn face(
    parent: &NurbsVolume,
    axis: usize,
    upper: bool,
    domain: [[Ratio; 2]; 2],
) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region: BoundaryRegion {
            parent_id: parent.id.clone(),
            axis,
            upper,
            domain,
        },
        feature: format!("{}-{}-{upper}", parent.id, axis),
        lineage: Json::Null,
        metadata: object([]),
    }
}

fn partial_two_parent_body() -> NurbsBody {
    let large = box_parent("large-parent", 0, 1, 2);
    let small = box_parent("small-parent", 1, 2, 1);
    let full =
        |parent: &NurbsVolume, axis, upper| BoundaryRegion::whole(parent, axis, upper).unwrap();
    let interface = VolumeInterface {
        first: BoundaryRegion {
            parent_id: large.id.clone(),
            axis: 0,
            upper: true,
            domain: [[ratio(0, 1), ratio(1, 2)], [ratio(0, 1), ratio(1, 1)]],
        },
        second: full(&small, 0, false),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    let mut boundary_regions = Vec::new();
    for (parent, is_large) in [(&large, true), (&small, false)] {
        for axis in 0..3 {
            for upper in [false, true] {
                if parent.id == small.id && axis == 0 && !upper {
                    continue;
                }
                if is_large && axis == 0 && upper {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
                    ));
                } else {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        full(parent, axis, upper).domain,
                    ));
                }
            }
        }
    }
    NurbsBody {
        parents: vec![large, small],
        interfaces: vec![interface],
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn partial_two_parent_body_with_swapped_reversed_interface() -> NurbsBody {
    let large = box_parent("large-parent", 0, 1, 2);
    let small = swapped_reversed_neighbor();
    let full =
        |parent: &NurbsVolume, axis, upper| BoundaryRegion::whole(parent, axis, upper).unwrap();
    let interface = VolumeInterface {
        first: BoundaryRegion {
            parent_id: large.id.clone(),
            axis: 0,
            upper: true,
            domain: [[ratio(0, 1), ratio(1, 2)], [ratio(0, 1), ratio(1, 1)]],
        },
        second: full(&small, 0, false),
        orientation: Orientation {
            swap: true,
            flip_first: false,
            flip_second: true,
        },
    };
    let mut boundary_regions = Vec::new();
    for (parent, is_large) in [(&large, true), (&small, false)] {
        for axis in 0..3 {
            for upper in [false, true] {
                if parent.id == small.id && axis == 0 && !upper {
                    continue;
                }
                if is_large && axis == 0 && upper {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
                    ));
                } else {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        full(parent, axis, upper).domain,
                    ));
                }
            }
        }
    }
    NurbsBody {
        parents: vec![large, small],
        interfaces: vec![interface],
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn assert_xml_parent_ids(representation: &GismoConformingViewRepresentation) {
    let map = representation
        .geometry_map_json
        .field("parents")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(map.len(), 3);
    for (index, entry) in map.iter().enumerate() {
        assert_eq!(
            entry.field("gismo_id").unwrap().number::<u32>().unwrap(),
            index as u32
        );
    }
}

fn assert_source_parent_provenance(
    body: &NurbsBody,
    representation: &GismoConformingViewRepresentation,
) {
    let map = representation
        .geometry_map_json
        .field("parents")
        .unwrap()
        .items()
        .unwrap();
    let parent_cells = body
        .conforming_view()
        .unwrap()
        .field("parent_cells")
        .unwrap()
        .items()
        .unwrap()
        .to_vec();
    let source_by_block: BTreeMap<_, _> = parent_cells
        .iter()
        .map(|row| {
            (
                row.field("block").unwrap().text().unwrap().to_owned(),
                (
                    row.field("parent").unwrap().text().unwrap().to_owned(),
                    row.field("domain").unwrap().to_string(),
                ),
            )
        })
        .collect();
    for entry in map {
        let block_id = entry.field("temporary_block_id").unwrap().text().unwrap();
        let (parent_id, domain) = &source_by_block[block_id];
        assert_eq!(
            entry.field("native_parent_id").unwrap().text().unwrap(),
            parent_id
        );
        assert_eq!(
            entry.field("source_parameter_domain").unwrap().to_string(),
            *domain
        );
    }
}

fn assert_interface_provenance(representation: &GismoConformingViewRepresentation) {
    let interfaces = representation
        .boundary_map_json
        .field("interfaces")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(interfaces.len(), 2);
    let parent_interface = interfaces
        .iter()
        .find(|entry| entry.field("kind").unwrap().text().unwrap() == "source_parent_interface")
        .unwrap();
    let sides = [
        parent_interface.field("first").unwrap(),
        parent_interface.field("second").unwrap(),
    ];
    assert!(sides
        .iter()
        .all(|side| { side.field("axis").unwrap().number::<usize>().unwrap() == 0 }));
    assert_eq!(
        sides
            .iter()
            .map(|side| side.field("upper").unwrap().bool().unwrap())
            .collect::<BTreeSet<_>>(),
        BTreeSet::from([false, true])
    );
    assert_eq!(
        sides
            .iter()
            .map(|side| side.field("native_parent_id").unwrap().text().unwrap())
            .collect::<BTreeSet<_>>(),
        BTreeSet::from(["large-parent", "small-parent"])
    );
    let orientation = parent_interface.field("orientation").unwrap();
    for flag in ["swap", "flip_first", "flip_second"] {
        assert!(!orientation.field(flag).unwrap().bool().unwrap());
    }
    for interface in interfaces {
        for name in ["first", "second"] {
            let side = interface.field(name).unwrap();
            let expected_domain = match side.field("native_parent_id").unwrap().text().unwrap() {
                "large-parent" if interface == parent_interface => "[[[0,1],[1,2]],[[0,1],[1,1]]]",
                _ => "[[[0,1],[1,1]],[[0,1],[1,1]]]",
            };
            assert_eq!(side.field("domain").unwrap().to_string(), expected_domain);
        }
        for name in ["first", "second"] {
            let side = interface.field(name).unwrap();
            assert!(side.field("temporary_block_id").is_ok());
            assert!(side.field("native_parent_id").is_ok());
            assert!(side.field("gismo_id").is_ok());
        }
    }
    assert_eq!(
        representation
            .boundary_map_json
            .field("source_parent_interfaces")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        1
    );
}

fn assert_provenance_is_explicit(
    body: &NurbsBody,
    representation: &GismoConformingViewRepresentation,
) {
    assert_xml_parent_ids(representation);
    assert_source_parent_provenance(body, representation);
    assert_interface_provenance(representation);
}

#[test]
fn mapping_is_deterministic_and_source_parents_are_immutable() {
    let body = partial_two_parent_body();
    let before = body.to_json().to_string();
    let first = export_conforming_geometry_view(&body).unwrap();
    let second = export_conforming_geometry_view(&body).unwrap();
    assert_eq!(first, second);
    assert_provenance_is_explicit(&body, &first);
    assert_eq!(body.to_json().to_string(), before);

    let mut reversed = body.clone();
    reversed.parents.reverse();
    reversed.boundary_regions.reverse();
    let reversed_before = reversed.to_json().to_string();
    let reordered = export_conforming_geometry_view(&reversed).unwrap();
    assert_eq!(first, reordered);
    assert_eq!(reversed.to_json().to_string(), reversed_before);
}

#[test]
fn degree_incompatible_temporary_trace_refuses_without_mutation() {
    let mut body = partial_two_parent_body();
    body.parents[0] = body.parents[0].elevate_degree(1, 2).unwrap();
    let before = body.to_json().to_string();
    let error = export_conforming_geometry_view(&body).unwrap_err();
    assert!(
        error.starts_with("refused:gismo_conforming_degree_mismatch:"),
        "{error}"
    );
    assert_eq!(body.to_json().to_string(), before);
}

#[test]
fn swapped_reversed_partial_interface_is_exported_explicitly() {
    let body = partial_two_parent_body_with_swapped_reversed_interface();
    body.validate_interface_orientation().unwrap();
    let before = body.to_json().to_string();
    let representation = export_conforming_geometry_view(&body).unwrap();
    assert_eq!(body.to_json().to_string(), before);
    let interfaces = representation
        .boundary_map_json
        .field("interfaces")
        .unwrap()
        .items()
        .unwrap();
    let source_interface = interfaces
        .iter()
        .find(|entry| entry.field("kind").unwrap().text().unwrap() == "source_parent_interface")
        .unwrap();
    let orientation = source_interface.field("orientation").unwrap();
    assert!(orientation.field("swap").unwrap().bool().unwrap());
    assert!(!orientation.field("flip_first").unwrap().bool().unwrap());
    assert!(orientation.field("flip_second").unwrap().bool().unwrap());
    let first = source_interface.field("first").unwrap();
    let second = source_interface.field("second").unwrap();
    assert_eq!(
        first.field("native_parent_id").unwrap().text().unwrap(),
        "large-parent"
    );
    assert_eq!(
        second.field("native_parent_id").unwrap().text().unwrap(),
        "small-parent"
    );
}
