use solidcraft_trivariate::{
    constraint_system::Ratio,
    gismo_export::{export_native_parent_representation, GismoParentRepresentation},
    incidence::Orientation,
    json::{object, parse, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn ratio(numerator: i128, denominator: i128) -> Ratio {
    Ratio::new(numerator, denominator).unwrap()
}

fn full_span_knots(degree: usize) -> Vec<Ratio> {
    [vec![ratio(0, 1); degree + 1], vec![ratio(1, 1); degree + 1]].concat()
}

fn asymmetric_parent(id: &str) -> NurbsVolume {
    let degrees = [1, 2, 3];
    let shape = [3, 4, 5];
    let knots = [
        vec![
            ratio(0, 1),
            ratio(0, 1),
            ratio(1, 3),
            ratio(1, 1),
            ratio(1, 1),
        ],
        vec![
            ratio(-1, 2),
            ratio(-1, 2),
            ratio(-1, 2),
            ratio(0, 1),
            ratio(1, 2),
            ratio(1, 2),
            ratio(1, 2),
        ],
        vec![
            ratio(2, 1),
            ratio(2, 1),
            ratio(2, 1),
            ratio(2, 1),
            ratio(12, 5),
            ratio(3, 1),
            ratio(3, 1),
            ratio(3, 1),
            ratio(3, 1),
        ],
    ];
    let mut controls = Vec::new();
    for u in 0..shape[0] {
        for v in 0..shape[1] {
            for w in 0..shape[2] {
                let weight = (1 + u * 7 + v * 3 + w * 2) as i64;
                let xyz = [
                    (2 + 19 * u + 5 * v + w) as i64,
                    (3 + u + 13 * v + 4 * w) as i64,
                    (7 + 2 * u + 3 * v + 17 * w) as i64,
                ];
                controls.push([xyz[0] * weight, xyz[1] * weight, xyz[2] * weight, weight]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees,
        knots,
        shape,
        controls,
    }
}

fn seeded_parent(seed: usize) -> NurbsVolume {
    let degrees = [1, 1, 1];
    let shape = [2, 2, 2];
    let knots = degrees.map(full_span_knots);
    let mut controls = Vec::new();
    for u in 0..2 {
        for v in 0..2 {
            for w in 0..2 {
                let index = (u * 4 + v * 2 + w) as i64;
                let weight = (1 + (seed * 17 + index as usize * 7) % 23) as i64;
                let xyz = [
                    (seed * 13 + 19 * u + 3 * v + w) as i64,
                    (seed * 7 + 4 * u + 17 * v + 5 * w) as i64,
                    (seed * 11 + 2 * u + 6 * v + 21 * w) as i64,
                ];
                controls.push([xyz[0] * weight, xyz[1] * weight, xyz[2] * weight, weight]);
            }
        }
    }
    NurbsVolume {
        id: format!("seed-{seed:02}"),
        degrees,
        knots,
        shape,
        controls,
    }
}

fn body(parents: Vec<NurbsVolume>) -> NurbsBody {
    let boundary_regions = parents
        .iter()
        .flat_map(|parent| {
            (0..3).flat_map(move |axis| {
                [false, true]
                    .into_iter()
                    .map(move |upper| DesignBoundaryRegion {
                        region: BoundaryRegion::whole(parent, axis, upper).unwrap(),
                        feature: format!("feature-{}-{axis}-{upper}", parent.id),
                        lineage: Json::Null,
                        metadata: object([]),
                    })
            })
        })
        .collect();
    NurbsBody {
        parents,
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn adjacent_pair_body() -> NurbsBody {
    let mut first = seeded_parent(2);
    first.id = "zeta-parent".into();
    let mut second = seeded_parent(5);
    second.id = "alpha-parent".into();
    for (parent, offset) in [(&mut first, 0), (&mut second, 10)] {
        for u in 0..2 {
            for v in 0..2 {
                for w in 0..2 {
                    let index = (u * 2 + v) * 2 + w;
                    parent.controls[index] = [
                        offset + (u * 10) as i64,
                        (v * 20) as i64,
                        (w * 30) as i64,
                        1,
                    ];
                }
            }
        }
    }
    let interface = VolumeInterface {
        first: BoundaryRegion::whole(&first, 0, true).unwrap(),
        second: BoundaryRegion::whole(&second, 0, false).unwrap(),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    let boundary_regions = [(&first, 0, true), (&second, 0, false)];
    let mut exterior = Vec::new();
    for parent in [&first, &second] {
        for axis in 0..3 {
            for upper in [false, true] {
                if boundary_regions
                    .iter()
                    .any(|(excluded, excluded_axis, excluded_upper)| {
                        parent.id == excluded.id
                            && axis == *excluded_axis
                            && upper == *excluded_upper
                    })
                {
                    continue;
                }
                exterior.push(DesignBoundaryRegion {
                    region: BoundaryRegion::whole(parent, axis, upper).unwrap(),
                    feature: format!("outer-{}-{axis}-{upper}", parent.id),
                    lineage: Json::Null,
                    metadata: object([]),
                });
            }
        }
    }
    NurbsBody {
        parents: vec![first, second],
        interfaces: vec![interface],
        boundary_regions: exterior,
        embedded_edges: Vec::new(),
    }
}

fn geometry_chunk<'a>(xml: &'a str, id: usize) -> &'a str {
    let start = xml
        .find(&format!("<Geometry type=\"TensorNurbs3\" id=\"{id}\">"))
        .unwrap();
    let end = start + xml[start..].find("</Geometry>").unwrap() + "</Geometry>".len();
    &xml[start..end]
}

fn element_contents<'a>(xml: &'a str, tag: &str) -> &'a str {
    let open = xml.find(&format!("<{tag}")).unwrap();
    let content_start = open + xml[open..].find('>').unwrap() + 1;
    let close = format!("</{tag}>");
    let content_end = content_start + xml[content_start..].find(&close).unwrap();
    &xml[content_start..content_end]
}

fn numeric_values(text: &str) -> Vec<f64> {
    text.split_whitespace()
        .map(|value| value.parse().unwrap())
        .collect()
}

fn assert_geometry_matches(body: &NurbsBody, exported: &GismoParentRepresentation) {
    let mut expected = body.clone();
    expected
        .parents
        .sort_by(|first, second| first.id.cmp(&second.id));
    let mapping_text = body.to_json().to_string();
    let parsed = parse(&mapping_text).unwrap();
    let roundtrip = NurbsBody::from_json(&parsed).unwrap();
    assert_eq!(roundtrip, *body);

    let geometry_map = &exported.geometry_map_json;
    assert_eq!(
        geometry_map.field("schema").unwrap().text().unwrap(),
        "gismo_geometry_map_v1"
    );
    assert_eq!(
        geometry_map.field("geometry_type").unwrap().text().unwrap(),
        "TensorNurbs3"
    );
    assert_eq!(
        geometry_map
            .field("native_control_order")
            .unwrap()
            .text()
            .unwrap(),
        "w_fast_then_v_then_u"
    );
    assert_eq!(
        geometry_map
            .field("gismo_control_order")
            .unwrap()
            .text()
            .unwrap(),
        "u_fast_then_v_then_w"
    );
    let geometry_entries = geometry_map.field("parents").unwrap().items().unwrap();
    assert_eq!(geometry_entries.len(), expected.parents.len());
    for (index, parent_map) in geometry_entries.iter().enumerate() {
        assert_eq!(
            parent_map
                .field("gismo_id")
                .unwrap()
                .number::<u32>()
                .unwrap(),
            index as u32
        );
        assert_eq!(
            parent_map
                .field("native_parent_id")
                .unwrap()
                .text()
                .unwrap(),
            expected.parents[index].id
        );
    }
    let boundary_map = &exported.boundary_map_json;
    assert_eq!(
        boundary_map.field("schema").unwrap().text().unwrap(),
        "gismo_boundary_map_v1"
    );
    let audit = &exported.export_audit_json;
    assert_eq!(
        audit.field("status").unwrap().text().unwrap(),
        "representation_exported"
    );
    for property in [
        "injectivity",
        "material_coverage",
        "geometric_validity",
        "analysis_admissibility",
    ] {
        assert_eq!(
            audit
                .field("qualification")
                .unwrap()
                .field(property)
                .unwrap()
                .text()
                .unwrap(),
            "not assessed by this exporter"
        );
    }

    assert_eq!(
        exported
            .geometry_xml
            .matches("<Geometry type=\"TensorNurbs3\"")
            .count(),
        expected.parents.len()
    );
    for (gismo_id, parent) in expected.parents.iter().enumerate() {
        let geometry = geometry_chunk(&exported.geometry_xml, gismo_id);
        assert!(geometry.contains("<Basis type=\"TensorNurbsBasis3\">"));
        assert!(geometry.contains("<Basis type=\"TensorBSplineBasis3\">"));
        assert!(!geometry.contains("native_parent_id"));

        let max_weight = parent
            .controls
            .iter()
            .map(|control| control[3])
            .max()
            .unwrap();
        let mut expected_weights = Vec::new();
        let mut expected_coordinates = Vec::new();
        for w in 0..parent.shape[2] {
            for v in 0..parent.shape[1] {
                for u in 0..parent.shape[0] {
                    let index = (u * parent.shape[1] + v) * parent.shape[2] + w;
                    let control = parent.controls[index];
                    expected_weights.push(control[3] as f64 / max_weight as f64);
                    for numerator in &control[..3] {
                        expected_coordinates.push(*numerator as f64 / control[3] as f64);
                    }
                }
            }
        }
        assert_eq!(
            numeric_values(element_contents(geometry, "weights")),
            expected_weights
        );
        assert_eq!(
            numeric_values(element_contents(geometry, "coefs")),
            expected_coordinates
        );
    }
}

#[test]
fn asymmetric_parent_preserves_knots_weights_and_axis_order() {
    let alpha = asymmetric_parent("alpha-native-parent");
    let zeta = seeded_parent(7);
    let source = body(vec![zeta, alpha]);
    let exported = export_native_parent_representation(&source).unwrap();

    assert!(exported.geometry_xml.starts_with("<?xml version=\"1.0\""));
    assert!(exported
        .geometry_xml
        .contains("<Basis type=\"BSplineBasis\" index=\"0\">"));
    assert!(exported
        .geometry_xml
        .contains("<Basis type=\"BSplineBasis\" index=\"1\">"));
    assert!(exported
        .geometry_xml
        .contains("<Basis type=\"BSplineBasis\" index=\"2\">"));
    let first = geometry_chunk(&exported.geometry_xml, 0);
    assert!(first.contains("<KnotVector degree=\"1\">"));
    assert!(first.contains("<KnotVector degree=\"2\">"));
    assert!(first.contains("<KnotVector degree=\"3\">"));
    assert_geometry_matches(&source, &exported);

    let active_domains = exported
        .geometry_map_json
        .field("parents")
        .unwrap()
        .items()
        .unwrap()[0]
        .field("active_domain")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(parse_ratio_interval(&active_domains[0]), [(0, 1), (1, 1)]);
    assert_eq!(parse_ratio_interval(&active_domains[1]), [(-1, 2), (1, 2)]);
    assert_eq!(parse_ratio_interval(&active_domains[2]), [(2, 1), (3, 1)]);

    let geometry_entries = exported
        .geometry_map_json
        .field("parents")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(
        geometry_entries[0]
            .field("native_parent_id")
            .unwrap()
            .text()
            .unwrap(),
        "alpha-native-parent"
    );
    assert_eq!(
        geometry_entries[1]
            .field("native_parent_id")
            .unwrap()
            .text()
            .unwrap(),
        "seed-07"
    );
}

fn parse_ratio_interval(value: &Json) -> [(i128, i128); 2] {
    let values = value.items().unwrap();
    assert_eq!(values.len(), 2);
    values
        .iter()
        .map(|pair| {
            let pair = pair.items().unwrap();
            (pair[0].number().unwrap(), pair[1].number().unwrap())
        })
        .collect::<Vec<_>>()
        .try_into()
        .unwrap()
}

#[test]
fn exact_whole_side_interface_is_mapped_for_a_gismo_multipatch_reader() {
    let source = adjacent_pair_body();
    let exported = export_native_parent_representation(&source).unwrap();
    assert_geometry_matches(&source, &exported);
    let boundary_map = &exported.boundary_map_json;
    let interfaces = boundary_map.field("interfaces").unwrap().items().unwrap();
    assert_eq!(interfaces.len(), 1);
    let link = &interfaces[0];
    assert_eq!(
        link.field("continuity").unwrap().text().unwrap(),
        "exact_rational_c0_trace"
    );
    assert_eq!(
        link.field("first")
            .unwrap()
            .field("gismo_id")
            .unwrap()
            .number::<u32>()
            .unwrap(),
        1
    );
    assert_eq!(
        link.field("first")
            .unwrap()
            .field("native_parent_id")
            .unwrap()
            .text()
            .unwrap(),
        "zeta-parent"
    );
    assert_eq!(
        link.field("second")
            .unwrap()
            .field("gismo_id")
            .unwrap()
            .number::<u32>()
            .unwrap(),
        0
    );
    assert_eq!(
        link.field("second")
            .unwrap()
            .field("native_parent_id")
            .unwrap()
            .text()
            .unwrap(),
        "alpha-parent"
    );
    assert_eq!(
        boundary_map
            .field("external_sides")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        10
    );
}

#[test]
fn partial_interface_refuses_without_changing_the_native_body() {
    let mut source = adjacent_pair_body();
    source.interfaces[0].first.domain[0] = [ratio(0, 1), ratio(1, 2)];
    source.interfaces[0].second.domain[0] = [ratio(0, 1), ratio(1, 2)];
    for (parent_id, axis, upper) in [("zeta-parent", 0, true), ("alpha-parent", 0, false)] {
        source.boundary_regions.push(DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: parent_id.into(),
                axis,
                upper,
                domain: [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
            },
            feature: format!("remaining-{parent_id}"),
            lineage: Json::Null,
            metadata: object([]),
        });
    }
    source.validate_structure().unwrap();
    let original = source.clone();
    assert_eq!(
        export_native_parent_representation(&source).unwrap_err(),
        "refused:gismo_partial_interface_not_supported_by_multipatch"
    );
    assert_eq!(source, original);
}

#[derive(Clone, Copy)]
enum Pose {
    Translate,
    AxisPermutation,
    UniformScale,
}

fn posed_body(source: &NurbsBody, pose: Pose, seed: usize) -> NurbsBody {
    let mut result = source.clone();
    for parent in &mut result.parents {
        for control in &mut parent.controls {
            let [x, y, z, weight] = *control;
            *control = match pose {
                Pose::Translate => [
                    x + (seed as i64 + 2) * weight,
                    y - (seed as i64 + 3) * weight,
                    z + (seed as i64 + 5) * weight,
                    weight,
                ],
                Pose::AxisPermutation => [y, z, x, weight],
                Pose::UniformScale => {
                    let scale = (seed % 5 + 2) as i64;
                    [scale * x, scale * y, scale * z, weight]
                }
            };
        }
    }
    result
}

#[test]
fn fifty_seeded_parents_pass_under_translation_rotation_and_scale() {
    for seed in 0..50 {
        let source = body(vec![seeded_parent(seed)]);
        for pose in [Pose::Translate, Pose::AxisPermutation, Pose::UniformScale] {
            let transformed = posed_body(&source, pose, seed);
            let exported = export_native_parent_representation(&transformed).unwrap();
            assert_geometry_matches(&transformed, &exported);
        }
    }
}

#[test]
fn malformed_parent_refusals_leave_the_input_unchanged() {
    let valid = body(vec![seeded_parent(11)]);
    let mut bad_weight = valid.clone();
    bad_weight.parents[0].controls[0][3] = 0;
    let original_bad_weight = bad_weight.clone();
    assert!(export_native_parent_representation(&bad_weight).is_err());
    assert_eq!(bad_weight, original_bad_weight);

    let mut bad_shape = valid.clone();
    bad_shape.parents[0].shape[0] += 1;
    let original_bad_shape = bad_shape.clone();
    assert!(export_native_parent_representation(&bad_shape).is_err());
    assert_eq!(bad_shape, original_bad_shape);
}

#[path = "references/gismo_elasticity/transfer.rs"]
mod transfer;
