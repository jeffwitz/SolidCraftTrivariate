use solidcraft_trivariate::{
    bracket::bracket_blocks,
    edge_treatment::{EdgeTreatment, RationalLength},
    edge_treatment_complex::{treat_complex_cell_edge, CellEdge},
};

#[test]
fn arbitrary_axis_affine_cell_edge_chamfer_is_exact_and_conforming() {
    let mut controls = Vec::new();
    for x in [0, 8] {
        for y in [0, 6] {
            for z in [0, 10] {
                controls.push([x, y, z, 1]);
            }
        }
    }
    let source = vec![solidcraft_trivariate::bracket::BracketBlock {
        id: "stock".into(),
        degrees: [1, 1, 1],
        controls,
    }];
    let extents = [8, 6, 10];
    for (varying_axis, &edge_length) in extents.iter().enumerate() {
        for mask in 0..4 {
            let mut fixed_sides = [None; 3];
            let transverse: Vec<_> = (0..3).filter(|&axis| axis != varying_axis).collect();
            fixed_sides[transverse[0]] = Some(mask & 1 != 0);
            fixed_sides[transverse[1]] = Some(mask & 2 != 0);
            let result = treat_complex_cell_edge(
                &source,
                "stock",
                CellEdge {
                    varying_axis,
                    fixed_sides,
                },
                EdgeTreatment::Chamfer {
                    setback_x: RationalLength {
                        numerator: 1,
                        denominator: 4,
                    },
                    setback_y: RationalLength {
                        numerator: 1,
                        denominator: 4,
                    },
                },
            )
            .unwrap();
            assert_eq!(result.blocks.len(), 2);
            assert_eq!(result.interfaces, 1);
            assert_eq!(result.exterior_sides, 10);
            assert_eq!(
                result.removed_volume_mm3.constant_numerator,
                i128::from(edge_length)
            );
            assert_eq!(result.removed_volume_mm3.constant_denominator, 32);
        }
    }
}

#[test]
fn bracket_partial_face_requires_propagation_and_is_rejected_atomically() {
    let source = bracket_blocks().unwrap();
    let result = treat_complex_cell_edge(
        &source,
        "arm_x_50_60_z0_10",
        CellEdge {
            varying_axis: 2,
            fixed_sides: [Some(true), Some(false), None],
        },
        EdgeTreatment::Chamfer {
            setback_x: RationalLength {
                numerator: 1,
                denominator: 4,
            },
            setback_y: RationalLength {
                numerator: 1,
                denominator: 4,
            },
        },
    );
    assert_eq!(source.len(), 36);
    assert_eq!(
        result.unwrap_err(),
        "selected edge treatment requires conforming propagation across neighboring block faces"
    );
}

use solidcraft_trivariate::RationalBezierMap;
fn gauss_legendre(order: usize) -> (Vec<f64>, Vec<f64>) {
    let mut result = Vec::with_capacity(order);
    for i in 0..order {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
        let mut derivative = 0.0;
        for _ in 0..32 {
            let (mut p0, mut p1) = (1.0, x);
            for degree in 2..=order {
                let p =
                    ((2 * degree - 1) as f64 * x * p1 - (degree - 1) as f64 * p0) / degree as f64;
                p0 = p1;
                p1 = p;
            }
            let pn = if order == 1 { x } else { p1 };
            let pnm1 = if order == 1 { 1.0 } else { p0 };
            derivative = order as f64 * (x * pn - pnm1) / (x * x - 1.0);
            let next = x - pn / derivative;
            if (next - x).abs() < 2e-16 {
                x = next;
                break;
            }
            x = next;
        }
        let weight = 2.0 / ((1.0 - x * x) * derivative * derivative);
        result.push((x, weight));
    }
    result.sort_by(|a, b| a.0.total_cmp(&b.0));
    let nodes = result.iter().map(|(x, _)| (x + 1.0) / 2.0).collect();
    let weights = result.iter().map(|(_, w)| w / 2.0).collect();
    (nodes, weights)
}

fn integrated_volume(blocks: &[solidcraft_trivariate::bracket::BracketBlock], order: usize) -> f64 {
    let (nodes, weights) = gauss_legendre(order);
    blocks
        .iter()
        .map(|block| {
            let map = RationalBezierMap::new(
                block.degrees,
                block.controls.iter().map(|p| p.map(|v| v as f64)).collect(),
            )
            .unwrap();
            let mut volume = 0.0;
            for (i, &u) in nodes.iter().enumerate() {
                for (j, &v) in nodes.iter().enumerate() {
                    for (k, &w) in nodes.iter().enumerate() {
                        let [a, b, c] = map.evaluate([u, v, w]).unwrap().jacobian_columns;
                        let det = a[0] * (b[1] * c[2] - b[2] * c[1])
                            - b[0] * (a[1] * c[2] - a[2] * c[1])
                            + c[0] * (a[1] * b[2] - a[2] * b[1]);
                        volume += weights[i] * weights[j] * weights[k] * det;
                    }
                }
            }
            volume
        })
        .sum()
}

#[test]
fn complete_parts_match_the_swept_removal() {
    use solidcraft_trivariate::edge_treatment_complex::treat_through_edge;
    let bracket = bracket_blocks().unwrap();
    let isolated = vec![bracket
        .iter()
        .find(|b| b.id == "arm_x_50_60_z0_10")
        .unwrap()
        .clone()];
    let size = RationalLength {
        numerator: 1,
        denominator: 4,
    };
    for (part, id, sides, length, count) in [
        (
            &bracket,
            "arm_x_50_60_z0_10",
            [Some(true), Some(false), None],
            40.,
            3,
        ),
        (
            &bracket,
            "arm_y_42_50_z0_10",
            [Some(false), Some(true), None],
            40.,
            3,
        ),
        (
            &isolated,
            "arm_x_50_60_z0_10",
            [Some(true), Some(false), None],
            10.,
            1,
        ),
    ] {
        for (op, area) in [
            (
                EdgeTreatment::Fillet { radius: size },
                (1. - std::f64::consts::PI / 4.) / 16.,
            ),
            (
                EdgeTreatment::Chamfer {
                    setback_x: size,
                    setback_y: size,
                },
                1. / 32.,
            ),
        ] {
            let result = treat_through_edge(
                part,
                id,
                CellEdge {
                    varying_axis: 2,
                    fixed_sides: sides,
                },
                op,
            )
            .unwrap();
            assert_eq!(result.volumes.len(), part.len());
            assert_eq!(
                result.volumes.iter().filter(|(_, s)| s.len() == 2).count(),
                count
            );
            let mut loss = 0.;
            for (b, (name, spans)) in part.iter().zip(result.volumes) {
                assert_eq!(&b.id, &name);
                if spans.len() == 1 {
                    assert_eq!(&spans[0], b)
                } else {
                    loss += integrated_volume(std::slice::from_ref(b), 16)
                        - integrated_volume(&spans, 16);
                }
            }
            assert!((loss - length * area).abs() < 1e-7, "{id}: {loss}");
        }
    }
}

#[test]
fn saved_bracket_point_selects_the_vertical_design_rail() {
    use solidcraft_trivariate::{
        edge_treatment_complex::treat_model_selection, edge_treatment_plan::EdgeSelection,
        json::parse,
    };
    let model = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    let result = treat_model_selection(
        &model,
        EdgeSelection::Point {
            homogeneous: [60, 0, 10, 1],
        },
        EdgeTreatment::Fillet {
            radius: RationalLength {
                numerator: 1,
                denominator: 4,
            },
        },
    )
    .unwrap();
    assert_eq!(result.volumes.len(), 36);
    assert_eq!(
        result.volumes.iter().filter(|(_, s)| s.len() == 2).count(),
        3
    );
}

#[test]
fn edited_bracket_fillet_and_chamfer_export_as_solid_boundaries() {
    use solidcraft_trivariate::{
        edge_treatment_complex::export_selected_treatment_step, json::parse,
    };
    let model = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    for operation in ["fillet", "chamfer"] {
        for selection in [
            r#""selection":{"kind":"point","homogeneous":[60,0,10,1]}"#,
            r#""selection":{"kind":"face","feature":"x60"}"#,
        ] {
            let request = parse(&format!(
                "{{{selection},\"size_mm\":[1,4],\"operation\":\"{operation}\"}}"
            ))
            .unwrap();
            let step = export_selected_treatment_step(&model, &request).unwrap();
            assert!(step.contains("MANIFOLD_SOLID_BREP"));
            assert!(step.contains("ADVANCED_FACE"));
        }
    }
}

#[test]
fn audited_native_operand_replays_two_independent_treatments() {
    use solidcraft_trivariate::{
        edge_treatment_complex::{
            apply_selected_edit, apply_selected_model, audited_operand_geometry,
        },
        edge_treatment_plan::EdgeSelection,
        json::{object, parse, Json},
    };
    fn cap_edges(model: &Json, inner: bool, upper: bool) -> EdgeSelection {
        let shell = solidcraft_trivariate::boundary_shell::boundary_shell(model).unwrap();
        let z = if upper { 40_i128 } else { 0_i128 };
        let mut items = Vec::new();
        for (index, edge) in shell.edges.iter().enumerate() {
            let lies_on = |axis: usize, coordinate: i128| {
                edge.controls
                    .iter()
                    .all(|p| i128::from(p[axis]) == coordinate * i128::from(p[3]))
            };
            if !lies_on(2, z) || (!inner && !lies_on(0, 0) && !lies_on(1, 0)) {
                continue;
            }
            let owner = shell
                .faces
                .iter()
                .filter(|face| !inner || face.feature == "inside_fillet")
                .find_map(|face| {
                    face.loop_edges
                        .iter()
                        .position(|use_| use_.0 == index)
                        .map(|loop_edge| (face, loop_edge))
                });
            let Some((face, loop_edge)) = owner else {
                continue;
            };
            items.push(EdgeSelection::Edge {
                block: face.block.clone(),
                side: face.side.clone(),
                loop_edge,
            });
        }
        assert_eq!(items.len(), if inner { 2 } else { 10 });
        EdgeSelection::Group(items)
    }
    fn encode_selection(selection: EdgeSelection) -> Json {
        match selection {
            EdgeSelection::Group(items) => object([
                ("kind", Json::String("group".into())),
                (
                    "items",
                    Json::Array(items.into_iter().map(encode_selection).collect()),
                ),
            ]),
            EdgeSelection::Edge {
                block,
                side,
                loop_edge,
            } => object([
                ("kind", Json::String("edge".into())),
                ("block", Json::String(block)),
                ("side", Json::String(side)),
                ("loop_edge", Json::Number(loop_edge.to_string())),
            ]),
            _ => unreachable!(),
        }
    }
    fn request(selection: EdgeSelection, operation: &str) -> Json {
        object([
            ("selection", encode_selection(selection)),
            ("size_mm", parse("[1,4]").unwrap()),
            ("operation", Json::String(operation.into())),
        ])
    }
    let source = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    let first = request(cap_edges(&source, false, true), "chamfer");
    let (edited_once, step_once) = apply_selected_edit(&source, &first).unwrap();
    assert!(step_once.contains("MANIFOLD_SOLID_BREP"));
    // Two arc spans are not the whole tangent return: offsetting them also
    // moves the two straight runs. Strict selection may not do that silently.
    let arcs = cap_edges(&edited_once, true, false);
    let before = edited_once.to_string();
    let mut second = request(arcs, "fillet");
    assert!(apply_selected_edit(&edited_once, &second).is_err());
    assert_eq!(edited_once.to_string(), before);
    let Json::Object(map) = &mut second else {
        unreachable!()
    };
    map.insert("tangent_chain".into(), Json::Bool(true));
    let (edited_twice, step_twice) = apply_selected_edit(&edited_once, &second).unwrap();
    assert!(step_twice.contains("MANIFOLD_SOLID_BREP"));
    let operations = edited_twice
        .field("solidcraft_operand")
        .unwrap()
        .field("operations")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(operations.len(), 2);
    assert!(operations[1]
        .field("tangent_chain")
        .unwrap()
        .bool()
        .unwrap());
    let replayed = audited_operand_geometry(&edited_twice).unwrap();
    let direct = apply_selected_model(&edited_once, &second).unwrap();
    let direct = audited_operand_geometry(&direct).unwrap();
    assert_eq!(replayed, direct);
    let replayed_step =
        solidcraft_trivariate::edge_treatment_complex::export_audited_operand_step(&edited_twice)
            .unwrap();
    fn data(step: &str) -> &str {
        &step[step.find("\nDATA;\n").unwrap()..]
    }
    assert_eq!(data(&replayed_step), data(&step_twice));
    let snapshot = edited_twice.clone();
    assert!(apply_selected_model(&edited_twice, &second).is_err());
    assert_eq!(edited_twice, snapshot);
}

#[test]
fn rejected_native_operand_edit_preserves_the_prior_payload() {
    use solidcraft_trivariate::{
        edge_treatment_complex::{apply_selected_model, audited_operand_geometry},
        json::{parse, Json},
    };
    let source = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    let accepted = parse(
        r#"{"selection":{"kind":"point","homogeneous":[60,0,10,1]},"size_mm":[1,4],"operation":"chamfer"}"#,
    ).unwrap();
    let edited = apply_selected_model(&source, &accepted).unwrap();
    let snapshot = edited.clone();
    let rejected = parse(
        r#"{"selection":{"kind":"face","feature":"missing"},"size_mm":[1,4],"operation":"fillet"}"#,
    )
    .unwrap();
    assert!(apply_selected_model(&edited, &rejected).is_err());
    assert_eq!(edited, snapshot);

    let mut tampered = edited.clone();
    if let Json::Object(fields) = &mut tampered {
        fields.insert("blocks".into(), Json::Array(vec![]));
    }
    assert!(audited_operand_geometry(&tampered).is_err());
}

#[test]
fn plate_with_a_square_through_hole_accepts_both_modifiers() {
    use solidcraft_trivariate::{
        bracket::BracketBlock, edge_treatment_complex::treat_through_edge,
    };
    let mut plate = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            if (i, j) == (1, 1) {
                continue;
            }
            let mut controls = Vec::new();
            for x in [10 * i, 10 * (i + 1)] {
                for y in [10 * j, 10 * (j + 1)] {
                    for z in [0, 4] {
                        controls.push([x, y, z, 1]);
                    }
                }
            }
            plate.push(BracketBlock {
                id: format!("{i}-{j}"),
                degrees: [1; 3],
                controls,
            });
        }
    }
    let size = RationalLength {
        numerator: 1,
        denominator: 2,
    };
    for (op, area) in [
        (
            EdgeTreatment::Fillet { radius: size },
            0.25 * (1. - std::f64::consts::PI / 4.),
        ),
        (
            EdgeTreatment::Chamfer {
                setback_x: size,
                setback_y: size,
            },
            0.125,
        ),
    ] {
        let result = treat_through_edge(
            &plate,
            "2-1",
            CellEdge {
                varying_axis: 1,
                fixed_sides: [Some(true), None, Some(true)],
            },
            op,
        )
        .unwrap();
        let spans: Vec<_> = result.volumes.into_iter().flat_map(|(_, s)| s).collect();
        assert_eq!(spans.len(), 11);
        assert!((integrated_volume(&spans, 16) - (3200. - 30. * area)).abs() < 1e-7);
    }
}

#[test]
fn bracket_end_face_corner_overlap_is_counted_once() {
    use solidcraft_trivariate::{
        edge_treatment_complex::treat_model_selection, edge_treatment_plan::EdgeSelection,
        json::parse,
    };
    let model = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    let bracket = bracket_blocks().unwrap();
    let size = RationalLength {
        numerator: 1,
        denominator: 4,
    };
    let r = 0.25_f64;
    for (op, i1, i2) in [
        (
            EdgeTreatment::Fillet { radius: size },
            r * r * (1. - std::f64::consts::PI / 4.),
            r.powi(3) * (5. / 3. - std::f64::consts::PI / 2.),
        ),
        (
            EdgeTreatment::Chamfer {
                setback_x: size,
                setback_y: size,
            },
            r * r / 2.,
            r.powi(3) / 3.,
        ),
    ] {
        let result = treat_model_selection(
            &model,
            EdgeSelection::Face {
                feature: "x60".into(),
            },
            op,
        )
        .unwrap();
        let mut loss = 0.;
        assert_eq!(result.volumes.len(), 36);
        assert_eq!(result.nurbs.len(), 3);
        for (src, (_, s)) in bracket.iter().zip(result.volumes) {
            if s.len() == 2 {
                loss +=
                    integrated_volume(std::slice::from_ref(src), 16) - integrated_volume(&s, 16);
            }
        }
        assert!((loss - (2. * 48. * i1 - 4. * i2)).abs() < 1e-7, "{loss}");
    }
}

/// Replays the matched bracket geometry through the native selection path.
/// A 90-degree miter subtracts the overlap of two strips on the convex corner.
/// At the concave round return, the extra quarter-annular area has opposite sign.
#[test]
fn matched_bracket_cap_rails_keep_the_holes_and_remove_the_analytic_volume() {
    use solidcraft_trivariate::{
        boundary_shell::boundary_shell, edge_treatment_complex::treat_model_selection,
        edge_treatment_plan::EdgeSelection, json::parse,
    };
    let model = parse(include_str!("references/filleted-bracket.model.json")).unwrap();
    let source = bracket_blocks().unwrap();
    let shell = boundary_shell(&model).unwrap();
    for (inner, top) in [(false, true), (true, true), (true, false)] {
        let z = if top { 40 } else { 0 };
        let mut items = Vec::new();
        for (index, edge) in shell.edges.iter().enumerate() {
            let lies_on = |axis: usize, coordinate: i128| {
                edge.controls
                    .iter()
                    .all(|p| i128::from(p[axis]) == coordinate * i128::from(p[3]))
            };
            if !lies_on(2, z) {
                continue;
            }
            let owner = shell
                .faces
                .iter()
                .filter(|f| !inner || f.feature == "inside_fillet")
                .find_map(|f| {
                    f.loop_edges
                        .iter()
                        .position(|e| e.0 == index)
                        .map(|slot| (f, slot))
                });
            let Some((face, loop_edge)) = owner else {
                continue;
            };
            if !inner && !lies_on(0, 0) && !lies_on(1, 0) {
                continue;
            }
            items.push(EdgeSelection::Edge {
                block: face.block.clone(),
                side: face.side.clone(),
                loop_edge,
            });
        }
        assert_eq!(items.len(), if inner { 2 } else { 10 });
        let target = if inner {
            items.remove(0)
        } else {
            EdgeSelection::Group(items)
        };
        let size = RationalLength {
            numerator: 250000,
            denominator: 1000000,
        };
        let r: f64 = 0.25;
        let pi = std::f64::consts::PI;
        for (op, i1, i2) in [
            (
                EdgeTreatment::Fillet { radius: size },
                r * r * (1. - pi / 4.),
                r.powi(3) * (5. / 3. - pi / 2.),
            ),
            (
                EdgeTreatment::Chamfer {
                    setback_x: size,
                    setback_y: size,
                },
                r * r / 2.,
                r.powi(3) / 3.,
            ),
        ] {
            let edited = treat_model_selection(&model, target.clone(), op).unwrap();
            assert_eq!(edited.volumes.len(), source.len());
            let mut loss = 0.;
            for (old, (id, new)) in source.iter().zip(&edited.volumes) {
                assert_eq!(&old.id, id);
                if old.id.starts_with("hole_") {
                    assert_eq!(new.as_slice(), std::slice::from_ref(old));
                }
                if new.as_slice() != std::slice::from_ref(old) {
                    loss +=
                        integrated_volume(std::slice::from_ref(old), 8) - integrated_volume(new, 8);
                }
            }
            let expected = if inner {
                (82. + 3. * pi) * i1 + pi * i2 / 4.
            } else {
                110. * i1 - i2
            };
            assert!(
                (loss - expected).abs() < 2e-5,
                "{inner}/{top}: {loss} vs {expected}"
            );
        }
    }
}

#[test]
fn unequal_chamfer_volume_matches_removed_triangular_prism() {
    use solidcraft_trivariate::edge_treatment::treat_orthogonal_prism_corner;
    let edit = treat_orthogonal_prism_corner(
        [[-4, 17], [3, 28], [-1, 8]],
        EdgeTreatment::Chamfer {
            setback_x: RationalLength {
                numerator: 3,
                denominator: 2,
            },
            setback_y: RationalLength {
                numerator: 5,
                denominator: 3,
            },
        },
    )
    .unwrap();
    let stock = 21.0 * 25.0 * 9.0;
    let expected = stock - 0.5 * (3.0 / 2.0) * (5.0 / 3.0) * 9.0;
    // Historical q12 error was 1.83e-9 relative to stock.
    assert!((integrated_volume(&edit.blocks, 16) - expected).abs() / stock < 2e-11);
}

#[test]
fn tangent_contact_requires_a_certified_prism_corner() {
    use solidcraft_trivariate::{
        edge_treatment::treat_orthogonal_prism_corner,
        spatial_certificate::{certify_spatial, CertificateStatus},
    };
    match treat_orthogonal_prism_corner(
        [[0, 100], [0, 50], [0, 12]],
        EdgeTreatment::Fillet {
            radius: RationalLength {
                numerator: 7,
                denominator: 1,
            },
        },
    ) {
        Err(reason) => assert_eq!(
            reason,
            "edge treatment chart Jacobian certificate is indeterminate"
        ),
        Ok(edit) => {
            assert!(!edit.blocks.is_empty());
            for block in &edit.blocks {
                assert_eq!(
                    certify_spatial(block.degrees, &block.controls, Default::default()).status,
                    CertificateStatus::Valid
                );
            }
        }
    }
}
