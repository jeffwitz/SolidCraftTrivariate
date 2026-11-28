use solidcraft_trivariate::{
    bracket::bracket_blocks,
    edge_treatment::RationalLength,
    edge_treatment_complex::{export_selected_treatment_step, treat_model_selection},
    edge_treatment_plan::EdgeSelection,
    interchange,
    json::{parse, Json},
};

fn source_model() -> Json {
    parse(include_str!("references/filleted-bracket.model.json")).unwrap()
}

fn cap_edges(model: &Json, inner: bool, upper: bool) -> EdgeSelection {
    use solidcraft_trivariate::boundary_shell::boundary_shell;
    let shell = boundary_shell(model).unwrap();
    let z = if upper { 40_i128 } else { 0_i128 };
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
    if inner {
        assert_eq!(items.len(), 2);
        EdgeSelection::Group(items)
    } else {
        assert_eq!(items.len(), 10);
        EdgeSelection::Group(items)
    }
}

fn request(selection: EdgeSelection, operation: &str, size: [i64; 2]) -> Json {
    use solidcraft_trivariate::json::{object, Json};
    fn selection_json(selection: EdgeSelection) -> Json {
        match selection {
            EdgeSelection::Group(items) => object([
                ("kind", Json::String("group".into())),
                (
                    "items",
                    Json::Array(items.into_iter().map(selection_json).collect()),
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
            _ => unreachable!("fixture uses explicit edge chains"),
        }
    }
    object([
        ("selection", selection_json(selection)),
        ("operation", Json::String(operation.into())),
        (
            "size_mm",
            Json::Array(
                size.into_iter()
                    .map(|v| Json::Number(v.to_string()))
                    .collect(),
            ),
        ),
    ])
}

#[test]
fn small_concave_return_and_large_outer_rails_remain_exact_and_collision_free() {
    let model = source_model();
    interchange::audit(&model).unwrap();
    assert_eq!(bracket_blocks().unwrap().len(), 36);
    let cases = [
        ("outer-top", false, true, [7, 1]),
        ("inner-top", true, true, [1, 10]),
    ];
    let step_dir = std::env::var_os("SCT_EDGE_TREATMENT_STEP_DIR").map(std::path::PathBuf::from);
    if let Some(directory) = &step_dir {
        std::fs::create_dir_all(directory).unwrap();
        let original = solidcraft_trivariate::step_boundary::export_step(&model).unwrap();
        std::fs::write(directory.join("sharp.step"), original).unwrap();
    }
    for (rail, inner, upper, size) in cases {
        for operation in ["chamfer", "fillet"] {
            let selection = cap_edges(&model, inner, upper);
            let req = request(selection.clone(), operation, size);
            let treatment = if operation == "fillet" {
                solidcraft_trivariate::edge_treatment::EdgeTreatment::Fillet {
                    radius: RationalLength {
                        numerator: size[0],
                        denominator: size[1],
                    },
                }
            } else {
                solidcraft_trivariate::edge_treatment::EdgeTreatment::Chamfer {
                    setback_x: RationalLength {
                        numerator: size[0],
                        denominator: size[1],
                    },
                    setback_y: RationalLength {
                        numerator: size[0],
                        denominator: size[1],
                    },
                }
            };
            let candidate = treat_model_selection(&model, selection, treatment)
                .unwrap_or_else(|error| panic!("{rail} {operation}: {error}"));
            assert_eq!(candidate.volumes.len(), 36);
            assert!(!candidate.nurbs.is_empty());
            assert!(candidate
                .nurbs
                .values()
                .all(|map| map.controls.iter().all(|h| h[3] > 0)));
            let step = export_selected_treatment_step(&model, &req)
                .unwrap_or_else(|error| panic!("{rail} {operation} STEP: {error}"));
            assert!(step.contains("MANIFOLD_SOLID_BREP"));
            assert!(step.contains("CLOSED_SHELL"));
            if let Some(directory) = &step_dir {
                std::fs::write(directory.join(format!("{rail}-{operation}.step")), &step).unwrap();
            }
        }
    }

    // Optional artifact handoff for the independent FreeCAD STEP oracle.
    // Set SCT_EDGE_TREATMENT_STEP_DIR to a fresh directory when reproducing.
    for operation in ["chamfer", "fillet"] {
        for (inner, size) in [
            (false, [10, 1]),
            (false, [11, 1]),
            (true, [10, 1]),
            (true, [11, 1]),
        ] {
            let error = treat_model_selection(
                &model,
                cap_edges(&model, inner, true),
                if operation == "fillet" {
                    solidcraft_trivariate::edge_treatment::EdgeTreatment::Fillet {
                        radius: RationalLength {
                            numerator: size[0],
                            denominator: size[1],
                        },
                    }
                } else {
                    solidcraft_trivariate::edge_treatment::EdgeTreatment::Chamfer {
                        setback_x: RationalLength {
                            numerator: size[0],
                            denominator: size[1],
                        },
                        setback_y: RationalLength {
                            numerator: size[0],
                            denominator: size[1],
                        },
                    }
                },
            )
            .unwrap_err();
            assert_eq!(
                error,
                "cap sweep depth must fit strictly inside the top layer"
            );
            interchange::audit(&model).unwrap();
        }
    }
}
