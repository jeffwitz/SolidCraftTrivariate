use solidcraft_trivariate::extracted_space::{
    assemble_sampled_weighted,
    quadrature::{cell_points, Rail, WeightedPoint},
    ElementBasisSample, ElementGeometrySample, NativeAssembly,
};

fn assemble(
    cells: usize,
    rule: impl FnMut(usize, &[(f64, f64)]) -> Result<Vec<WeightedPoint>, &'static str>,
) -> Result<NativeAssembly, &'static str> {
    // Translation of two 2x3x7 boxes, with a trial function equal to local u.
    assemble_sampled_weighted(
        1,
        cells,
        1.,
        1.,
        4,
        rule,
        |cell, [u, v, w]| {
            Ok((
                ElementGeometrySample {
                    position: [2. * (cell as f64 + u), 3. * v, 7. * w],
                    jacobian_columns: [[2., 0., 0.], [0., 3., 0.], [0., 0., 7.]],
                    determinant: 42.,
                },
                ElementBasisSample {
                    dofs: vec![0],
                    values: vec![u],
                    physical_gradients: vec![[0.5, 0., 0.]],
                },
            ))
        },
        |_| [1., 2., 3.],
    )
}

#[test]
fn different_rules_on_adjacent_cells_apply_the_physical_jacobian_once() {
    let a = assemble(2, |cell, q| {
        let rail: Rail = [(0, true), (2, false)];
        cell_points(
            q,
            if cell == 0 {
                std::slice::from_ref(&rail)
            } else {
                &[]
            },
        )
    })
    .unwrap();
    assert_eq!(a.quadrature_points, 3 * 4usize.pow(3));
    assert!((a.stiffness.integrated_volume - 84.).abs() < 1e-12);
    for (i, &force) in a.force.iter().enumerate() {
        assert!((force - 42. * (i + 1) as f64).abs() < 2e-12);
    }
    let block = a.stiffness.values[0];
    for i in 0..3 {
        for j in 0..3 {
            let expected = if i != j {
                0.
            } else if i == 0 {
                63.
            } else {
                21.
            };
            assert!((block[i][j] - expected).abs() < 1e-12);
        }
    }
}

#[test]
fn signatures_distinguish_weights_on_identical_points() {
    let a = assemble(1, |_, _| Ok(vec![([0.25; 3], 0.25), ([0.75; 3], 0.75)])).unwrap();
    let b = assemble(1, |_, _| Ok(vec![([0.25; 3], 0.75), ([0.75; 3], 0.25)])).unwrap();
    assert_ne!(a.quadrature_signature, b.quadrature_signature);
    assert_ne!(a.force, b.force);
}

#[test]
fn invalid_local_rule_fails_even_with_a_regular_map() {
    for points in [
        vec![],
        vec![([0.5; 3], 0.)],
        vec![([0.5; 3], -1.)],
        vec![([1.5; 3], 1.)],
        vec![([f64::NAN; 3], 1.)],
        vec![([0.5; 3], f64::INFINITY)],
    ] {
        assert!(assemble(1, |_, _| Ok(points.clone())).is_err());
    }
}
