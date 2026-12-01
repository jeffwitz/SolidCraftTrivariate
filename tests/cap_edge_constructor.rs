use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::audit_complex,
    edge_ops::{
        local_edge_span::cap_edge::{construct_affine_cap_edge, CapEdgeRefusal},
        EdgeOperation, RationalMeasure,
    },
    incidence::BlockSide,
    RationalBezierMap,
};

fn prism() -> BracketBlock {
    let mut controls = Vec::new();
    for (i, j, k) in [
        (0, 0, 0),
        (0, 0, 1),
        (0, 1, 0),
        (0, 1, 1),
        (1, 0, 0),
        (1, 0, 1),
        (1, 1, 0),
        (1, 1, 1),
    ] {
        let u = [6 * i as i64, 8 * i as i64, 0];
        let v = [-8 * j as i64, 6 * j as i64, 0];
        controls.push([u[0] + v[0], u[1] + v[1], 20 * k as i64, 1]);
    }
    BracketBlock {
        id: "rotated-prism".into(),
        degrees: [1, 1, 1],
        controls,
    }
}

fn diagonal_prism() -> BracketBlock {
    let mut controls = Vec::new();
    for (i, j, k) in [
        (0, 0, 0),
        (0, 0, 1),
        (0, 1, 0),
        (0, 1, 1),
        (1, 0, 0),
        (1, 0, 1),
        (1, 1, 0),
        (1, 1, 1),
    ] {
        let wall = [10 * i as i64, 10 * i as i64, 0];
        let edge = [-10 * j as i64, 10 * j as i64, 0];
        controls.push([wall[0] + edge[0], wall[1] + edge[1], 20 * k as i64, 1]);
    }
    BracketBlock {
        id: "diagonal-prism".into(),
        degrees: [1, 1, 1],
        controls,
    }
}

fn source_faces(block: &BracketBlock) -> Vec<(BlockSide, String)> {
    (0..3)
        .flat_map(|axis| {
            [false, true].map(move |upper| {
                (
                    BlockSide {
                        block: block.id.clone(),
                        axis,
                        upper,
                    },
                    format!("source-face-{axis}-{upper}"),
                )
            })
        })
        .collect()
}

fn gauss_legendre(order: usize) -> (Vec<f64>, Vec<f64>) {
    let mut points = Vec::with_capacity(order);
    for i in 0..order {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
        let mut derivative = 0.0;
        for _ in 0..40 {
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
        points.push((
            (x + 1.0) / 2.0,
            1.0 / ((1.0 - x * x) * derivative * derivative),
        ));
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    (
        points.iter().map(|p| p.0).collect(),
        points.iter().map(|p| p.1).collect(),
    )
}

fn integrated_volume(blocks: &[BracketBlock]) -> f64 {
    let (nodes, weights) = gauss_legendre(32);
    blocks
        .iter()
        .map(|block| {
            let map = RationalBezierMap::new(
                block.degrees,
                block
                    .controls
                    .iter()
                    .map(|control| control.map(|value| value as f64))
                    .collect(),
            )
            .unwrap();
            let mut volume = 0.0;
            for (i, u) in nodes.iter().copied().enumerate() {
                for (j, v) in nodes.iter().copied().enumerate() {
                    for (k, w) in nodes.iter().copied().enumerate() {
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
fn exact_cap_fillet_and_chamfer_replace_the_corner_and_audit() {
    let source = prism();
    let faces = source_faces(&source);
    let span = solidcraft_trivariate::edge_ops::local_edge_span::selection::BlockEdgeSpan {
        block: source.id.clone(),
        parameter_axis: 0,
        fixed_sides: [
            BlockSide {
                block: source.id.clone(),
                axis: 1,
                upper: false,
            },
            BlockSide {
                block: source.id.clone(),
                axis: 2,
                upper: true,
            },
        ],
        increasing_follows_chain: true,
    };

    for (operation, expected_removed) in [
        (
            EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
            },
            10.0 * 4.0 * (1.0 - std::f64::consts::PI / 4.0),
        ),
        (
            EdgeOperation::Chamfer {
                setback_first_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
                setback_second_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
            },
            10.0 * 2.0 * 2.0 / 2.0,
        ),
    ] {
        let candidate =
            construct_affine_cap_edge(&source, &faces, &span, &operation, "treatment-op").unwrap();
        let audit = audit_complex(&candidate.blocks, &candidate.inherited_faces).unwrap();
        assert_eq!(audit.boundary_components, 1);
        assert_eq!(candidate.cut_count, 2);
        assert_eq!(candidate.blocks.len(), 4);
        let removed = 2000.0 - integrated_volume(&candidate.blocks);
        assert!(
            (removed - expected_removed).abs() < 2e-8,
            "removed={removed}, expected={expected_removed}"
        );
    }

    let invalid_span = solidcraft_trivariate::edge_ops::local_edge_span::selection::BlockEdgeSpan {
        block: source.id.clone(),
        parameter_axis: 0,
        fixed_sides: [
            BlockSide {
                block: source.id.clone(),
                axis: 1,
                upper: false,
            },
            BlockSide {
                block: source.id.clone(),
                axis: 2,
                upper: true,
            },
        ],
        increasing_follows_chain: false,
    };
    let too_large = EdgeOperation::Chamfer {
        setback_first_mm: RationalMeasure {
            numerator: 11,
            denominator: 1,
        },
        setback_second_mm: RationalMeasure {
            numerator: 11,
            denominator: 1,
        },
    };
    assert_eq!(
        construct_affine_cap_edge(&source, &faces, &invalid_span, &too_large, "refused"),
        Err(CapEdgeRefusal::SizeExceedsLocalLimit)
    );
}

#[test]
fn irrational_wall_frame_uses_certified_dyadic_contacts_and_volume_interval() {
    let source = diagonal_prism();
    let faces = source_faces(&source);
    let span = solidcraft_trivariate::edge_ops::local_edge_span::selection::BlockEdgeSpan {
        block: source.id.clone(),
        parameter_axis: 1,
        fixed_sides: [
            BlockSide {
                block: source.id.clone(),
                axis: 0,
                upper: false,
            },
            BlockSide {
                block: source.id.clone(),
                axis: 2,
                upper: true,
            },
        ],
        increasing_follows_chain: true,
    };
    let source_volume = integrated_volume(std::slice::from_ref(&source));
    let edge_length = 10.0 * 2.0_f64.sqrt();

    for (operation, section_area) in [
        (
            EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
            },
            4.0 * (1.0 - std::f64::consts::PI / 4.0),
        ),
        (
            EdgeOperation::Chamfer {
                setback_first_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
                setback_second_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
            },
            2.0,
        ),
    ] {
        let candidate =
            construct_affine_cap_edge(&source, &faces, &span, &operation, "diagonal-treatment")
                .unwrap();
        let audit = audit_complex(&candidate.blocks, &candidate.inherited_faces).unwrap();
        assert_eq!(audit.boundary_components, 1);
        assert!(candidate.approximation_bound_mm.is_some());

        let removed = source_volume - integrated_volume(&candidate.blocks);
        let ideal_removed = edge_length * section_area;
        let to_f64 =
            |measure: RationalMeasure| measure.numerator as f64 / measure.denominator as f64;
        let length_center = to_f64(candidate.edge_length_mm);
        let length_error = to_f64(candidate.edge_length_error_mm);
        let scale_lower = to_f64(candidate.cross_section_scale_lower);
        let scale_upper = to_f64(candidate.cross_section_scale_upper);
        let volume_lower = (length_center - length_error) * section_area * scale_lower;
        let volume_upper = (length_center + length_error) * section_area * scale_upper;
        assert!(
            removed >= volume_lower - 2e-8 && removed <= volume_upper + 2e-8,
            "removed={removed}, certified interval=[{volume_lower}, {volume_upper}]"
        );
        let ideal_deviation_bound = (ideal_removed - volume_lower)
            .abs()
            .max((volume_upper - ideal_removed).abs());
        assert!(
            (removed - ideal_removed).abs() <= ideal_deviation_bound + 2e-8,
            "removed={removed}, ideal={ideal_removed}, deviation bound={ideal_deviation_bound}"
        );
    }
}
