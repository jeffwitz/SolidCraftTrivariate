use solidcraft_trivariate::{
    bracket::BracketBlock,
    edge_treatment::{EdgeTreatment, RationalLength},
    edge_treatment_complex::{column_nurbs, CellEdge},
    nurbs_edge_treatment::treat_nurbs_sweep_edge,
    RationalBezierMap,
};

fn circular_sweep() -> BracketBlock {
    // Exact rational quadratic quarter circle of radius 8, with a 4 mm
    // radial frame and a 6 mm axial frame. The contact edge is j=1, k=0.
    let curve = [[8, 0, 0, 1], [8, 8, 0, 1], [0, 16, 0, 2]];
    let mut controls = Vec::new();
    for c in curve {
        let inward = [c[0] / 2, c[1] / 2, 0, 0];
        let axial = [0, 0, -6 * c[3], 0];
        let opposite_x = std::array::from_fn(|q| c[q] - inward[q]);
        let opposite_y = std::array::from_fn(|q| c[q] - axial[q]);
        let opposite_xy = std::array::from_fn(|q| c[q] - inward[q] - axial[q]);
        controls.extend([opposite_x, opposite_xy, c, opposite_y]);
    }
    BracketBlock {
        id: "quadratic_circular_sweep".into(),
        degrees: [2, 1, 1],
        controls,
    }
}

fn size(numerator: i64, denominator: i64) -> RationalLength {
    RationalLength {
        numerator,
        denominator,
    }
}

fn evaluate(block: &BracketBlock, uvw: [f64; 3]) -> [f64; 3] {
    RationalBezierMap::new(
        block.degrees,
        block.controls.iter().map(|h| h.map(|v| v as f64)).collect(),
    )
    .unwrap()
    .evaluate(uvw)
    .unwrap()
    .position
}

#[test]
fn rational_degree_two_edge_accepts_fillet_and_chamfer_without_new_parent() {
    let source = circular_sweep();
    let edge = CellEdge {
        varying_axis: 0,
        fixed_sides: [None, Some(true), Some(false)],
    };
    for treatment in [
        EdgeTreatment::Fillet { radius: size(1, 4) },
        EdgeTreatment::Chamfer {
            setback_x: size(1, 4),
            setback_y: size(1, 4),
        },
    ] {
        let result = treat_nurbs_sweep_edge(&source, edge, treatment).unwrap();
        assert_eq!(result.spans.len(), 2);
        assert_eq!(result.join_axis, 1);
        assert!(result.max_frame_length_error_mm <= 5.0e-4);
        assert!(result.max_frame_angle_error <= 1.0e-8);
        let patch = column_nurbs(&result.spans, result.join_axis).unwrap();
        assert_eq!(patch.degrees, [2, 2, 1]);
        assert_eq!(patch.knots[1], vec![0, 0, 0, 1, 1, 2, 2, 2]);
        assert!(patch.controls.iter().all(|h| h[3] > 0));

        // The remote section corner is untouched, even though the source
        // boundary edge is a rational quadratic curve.
        for i in 0..=24 {
            let t = i as f64 / 24.0;
            let original = evaluate(&source, [t, 0.0, 1.0]);
            let preserved = evaluate(&result.spans[1], [t, 1.0, 0.0]);
            for axis in 0..3 {
                assert!((original[axis] - preserved[axis]).abs() < 2.0e-10);
            }
        }
    }
}

#[test]
fn nonorthogonal_sweep_frame_is_refused_before_any_candidate_is_returned() {
    let mut source = circular_sweep();
    // Introduce a transverse component in the nominal axial frame.
    for i in 0..=2 {
        for j in 0..=1 {
            for k in 0..=1 {
                let index = (i * 2 + j) * 2 + k;
                if k == 0 {
                    source.controls[index][0] += i as i64;
                }
            }
        }
    }
    let result = treat_nurbs_sweep_edge(
        &source,
        CellEdge {
            varying_axis: 0,
            fixed_sides: [None, Some(true), Some(false)],
        },
        EdgeTreatment::Fillet { radius: size(1, 4) },
    );
    assert!(result.is_err());
}

#[test]
fn published_bracket_circular_nurbs_edge_accepts_fillet_and_chamfer() {
    use solidcraft_trivariate::bracket::bracket_blocks;
    let source = bracket_blocks()
        .unwrap()
        .into_iter()
        .find(|b| b.id == "elbow_east_z30_40")
        .unwrap();
    let center = [14.0, 14.0];
    let radius = 6.0;
    let setback = 0.25;
    for z_side in [false, true] {
        let edge = CellEdge {
            varying_axis: 0,
            fixed_sides: [None, Some(true), Some(z_side)],
        };
        for treatment in [
            EdgeTreatment::Fillet { radius: size(1, 4) },
            EdgeTreatment::Chamfer {
                setback_x: size(1, 4),
                setback_y: size(1, 4),
            },
        ] {
            let result = treat_nurbs_sweep_edge(&source, edge, treatment).unwrap();
            assert_eq!(result.spans.len(), 2);
            assert_eq!(result.join_axis, 1);
            assert!(result.control_quantization_bound_mm <= 1.0e-3);
            assert!(result
                .spans
                .iter()
                .flat_map(|b| &b.controls)
                .all(|h| h[3] > 0));
            let merged = column_nurbs(&result.spans, result.join_axis).unwrap();
            assert!(merged.controls.iter().all(|h| h[3] > 0));
            assert_eq!(merged.knots[result.join_axis].len(), 8);

            // The remote cross-section rail is unchanged by the local edit.
            let opposite_z = usize::from(!z_side) as f64;
            let mut max_remote_error: f64 = 0.0;
            for i in 0..=32 {
                let t = i as f64 / 32.0;
                let old = evaluate(&source, [t, 0.0, opposite_z]);
                let new = evaluate(&result.spans[1], [t, 1.0, 0.0]);
                max_remote_error = max_remote_error.max(
                    old.iter()
                        .zip(new)
                        .map(|(a, b)| (a - b).abs())
                        .fold(0.0, f64::max),
                );
            }
            assert!(max_remote_error <= result.control_quantization_bound_mm + 1.0e-6);

            // Independently verify the generated fillet torus or chamfer
            // surface from the implicit cross-section equation.
            let implicit_error = treatment_face_error(&result.spans, |p| {
                let rho = ((p[0] - center[0]).powi(2) + (p[1] - center[1]).powi(2)).sqrt();
                let radial_inset = radius - rho;
                let edge_z = if z_side { 40.0 } else { 30.0 };
                let axial_inset = (p[2] - edge_z).abs();
                match treatment {
                    EdgeTreatment::Fillet { .. } => (((radial_inset + setback).powi(2)
                        + (axial_inset - setback).powi(2))
                    .sqrt()
                        - setback)
                        .abs(),
                    EdgeTreatment::Chamfer { .. } => (radial_inset - axial_inset + setback).abs(),
                }
            });
            assert!(
                implicit_error < 1.0e-3,
                "implicit surface error {implicit_error}; reported bound {}",
                result.control_quantization_bound_mm
            );

            // The contact rail can have zero Jacobian. Away from that rail,
            // the sampled volume maps must remain finite and keep the source
            // orientation; zero Jacobian at tangency is not itself a failure.
            let mut output_orientation = None;
            for span in &result.spans {
                let mut orientation = 0.0_f64;
                for i in 1..=5 {
                    for j in 1..=5 {
                        for k in 1..=5 {
                            let point = [i as f64 / 6.0, j as f64 / 6.0, k as f64 / 6.0];
                            let evaluation = evaluate_map(span, point);
                            let jacobian_det = determinant(evaluation.jacobian_columns);
                            assert!(evaluation.position.iter().all(|x| x.is_finite()));
                            assert!(jacobian_det.is_finite() && jacobian_det.abs() > 1.0e-8);
                            if orientation == 0.0 {
                                orientation = jacobian_det.signum();
                            }
                            assert_eq!(jacobian_det.signum(), orientation);
                        }
                    }
                }
                if let Some(expected) = output_orientation {
                    assert_eq!(orientation, expected);
                } else {
                    output_orientation = Some(orientation);
                }
            }
        }
    }
}

#[test]
fn selected_bracket_nurbs_edge_is_refused_until_neighbor_traces_are_propagated() {
    use solidcraft_trivariate::{
        boundary_shell::boundary_shell, bracket::bracket_blocks,
        edge_treatment_complex::treat_model_selection, edge_treatment_plan::EdgeSelection,
        json::parse,
    };

    let model = parse(include_str!(
        "../docs/site/data/models/filleted-bracket.model.json"
    ))
    .unwrap();
    let blocks = bracket_blocks().unwrap();
    let source = blocks
        .iter()
        .find(|block| block.id == "elbow_east_z30_40")
        .unwrap();
    let cell_edge = CellEdge {
        varying_axis: 0,
        fixed_sides: [None, Some(true), Some(true)],
    };
    let rail = tensor_edge_controls(source, cell_edge);
    let shell = boundary_shell(&model).unwrap();
    let (face, loop_edge) = shell
        .faces
        .iter()
        .find_map(|face| {
            if face.block != source.id {
                return None;
            }
            face.loop_edges
                .iter()
                .enumerate()
                .find(|(_, (edge, _))| same_projective_curve(&rail, &shell.edges[*edge].controls))
                .map(|(slot, _)| (face, slot))
        })
        .expect("the selected rational sweep edge must be on the audited shell");

    for treatment in [
        EdgeTreatment::Fillet { radius: size(1, 4) },
        EdgeTreatment::Chamfer {
            setback_x: size(1, 4),
            setback_y: size(1, 4),
        },
    ] {
        let error = treat_model_selection(
            &model,
            EdgeSelection::Edge {
                block: face.block.clone(),
                side: face.side.clone(),
                loop_edge,
            },
            treatment,
        )
        .unwrap_err();
        assert_eq!(
            error,
            "parametric edge-treatment output requires exact propagation across neighboring block faces"
        );
    }
}

fn tensor_edge_controls(block: &BracketBlock, edge: CellEdge) -> Vec<[i64; 4]> {
    (0..=block.degrees[edge.varying_axis])
        .map(|t| {
            let mut q = [0; 3];
            q[edge.varying_axis] = t;
            for (axis, side) in edge.fixed_sides.iter().enumerate() {
                if let Some(side) = side {
                    q[axis] = usize::from(*side);
                }
            }
            let index = (q[0] * (block.degrees[1] + 1) + q[1]) * (block.degrees[2] + 1) + q[2];
            block.controls[index]
        })
        .collect()
}

fn same_projective_curve(a: &[[i64; 4]], b: &[[i64; 4]]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    [false, true].into_iter().any(|reverse| {
        let b_reference = if reverse { b.len() - 1 } else { 0 };
        (0..a.len()).all(|i| {
            let j = if reverse { b.len() - 1 - i } else { i };
            (0..4).all(|axis| {
                i128::from(a[i][axis]) * i128::from(b[b_reference][3])
                    == i128::from(b[j][axis]) * i128::from(a[0][3])
            })
        })
    })
}

fn evaluate_map(block: &BracketBlock, uvw: [f64; 3]) -> solidcraft_trivariate::bezier::Evaluation {
    RationalBezierMap::new(
        block.degrees,
        block.controls.iter().map(|h| h.map(|v| v as f64)).collect(),
    )
    .unwrap()
    .evaluate(uvw)
    .unwrap()
}

fn determinant(columns: [[f64; 3]; 3]) -> f64 {
    let cross = [
        columns[1][1] * columns[2][2] - columns[1][2] * columns[2][1],
        columns[1][2] * columns[2][0] - columns[1][0] * columns[2][2],
        columns[1][0] * columns[2][1] - columns[1][1] * columns[2][0],
    ];
    columns[0][0] * cross[0] + columns[0][1] * cross[1] + columns[0][2] * cross[2]
}

fn treatment_face_error(blocks: &[BracketBlock], residual: impl Fn([f64; 3]) -> f64) -> f64 {
    let mut maximum = 0.0_f64;
    for block in blocks {
        let map = RationalBezierMap::new(
            block.degrees,
            block.controls.iter().map(|h| h.map(|x| x as f64)).collect(),
        )
        .unwrap();
        let free: Vec<_> = (0..3).filter(|&axis| axis != 2).collect();
        for i in 0..=32 {
            for j in 0..=32 {
                let mut q = [0.0; 3];
                q[2] = 1.0;
                q[free[0]] = i as f64 / 32.0;
                q[free[1]] = j as f64 / 32.0;
                let point = map.evaluate(q).unwrap().position;
                maximum = maximum.max(residual(point));
            }
        }
    }
    maximum
}
