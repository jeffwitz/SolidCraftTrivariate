//! Exact axial body load and independent surface integrals on stepped blocks.
use super::{
    parents::{solve_study, Load, Study},
    tests::stepped,
    *,
};

fn study() -> Study {
    Study {
        fixed: vec![BTreeSet::from([0]), BTreeSet::from([1])],
        loads: vec![],
        body_force: [2., 0., 0.],
        young: 60000.,
        poisson: 0.,
        spacing: 40.,
        depth: 0,
        order: 8,
    }
}

fn bar() -> WideNurbsBody {
    let mut b = stepped([5, 6, 2], false, 0);
    b.parents.truncate(1);
    b.interfaces.clear();
    b.boundary_regions.truncate(6);
    b.boundary_regions[1].region.domain = b.boundary_regions[0].region.domain;
    b
}

#[test]
fn restrained_bar_under_body_force() -> Result<()> {
    let b = bar();
    let mut p = study();
    let f = solve_study(&b, &p)?;
    // With nu = 0, u = b x (L-x)/(2 E), so each end carries -b V/2.
    for r in &f.reactions {
        assert!((r[0] + 120.).abs() < 1e-9);
        assert!(r[1].abs() + r[2].abs() < 1e-9);
    }
    let sample = f.sample(0, [0.2, 0.33, 0.81])?;
    assert!((sample.displacement[0] * p.young - 4.).abs() < 1e-10);
    assert!((sample.stress[0][0] - 3.).abs() < 1e-10);
    // Opposite pressures can have a zero resultant but nonzero work.
    p.body_force = [0.; 3];
    p.loads.push((BTreeSet::from([2, 3]), Load::Pressure(1.)));
    let couple = solve_study(&b, &p)?;
    assert!(couple.energy > 0.);
    assert!(couple.applied.iter().all(|v| v.abs() < 1e-10));
    Ok(())
}

fn check(d: [i128; 3], turn: bool, offset: i128) -> Result<()> {
    let b = stepped(d, turn, offset);
    let mut p = study();
    let [a, w, c] = d.map(|x| x as f64);
    let rotate = |[x, y, z]: [f64; 3]| if turn { [-y, x, z] } else { [x, y, z] };
    let force = rotate([11., -7., 13.]);
    p.fixed = vec![BTreeSet::from([0]), BTreeSet::from([2, 8])];
    p.body_force = rotate([0., 0., -0.5]);
    p.loads = vec![
        (BTreeSet::from([1]), Load::Pressure(2.)),
        (BTreeSet::from([7]), Load::Pressure(3.)),
        (BTreeSet::from([1, 3]), Load::Force(force)),
        (BTreeSet::from([7]), Load::Traction(rotate([1., 0., 0.]))),
    ];
    let f = solve_study(&b, &p)?;
    let v = 3. * a * w * c;
    let expected = rotate([11. - 2. * w * c + a * c, -7. - 3. * a * c, 13. - v / 2.]);
    let close = |x: f64, y: f64| assert!((x - y).abs() < 1e-8, "{x} vs {y}");
    close(f.volume, v);
    assert_eq!(f.reactions.len(), 2);
    assert_eq!(f.resultants.len(), 4);
    // Force on the upper riser and the tall back wall. Check its line of
    // action too, since an equal share per face would preserve the total.
    let center = rotate([
        a * (w + a) / (w + 2. * a),
        w * (w / 2. + 2. * a) / (w + 2. * a),
        c * (1.5 * w + 2. * a) / (w + 2. * a),
    ]);
    let t = offset as f64;
    let [x, y, z] = [center[0] + t, center[1] - t, center[2] + t];
    let [u, v, w] = force;
    let moment = [y * w - z * v, z * u - x * w, x * v - y * u];
    for i in 0..3 {
        close(f.applied[i], expected[i]);
        close(f.reaction[i], -expected[i]);
        close(f.reactions[0][i] + f.reactions[1][i], f.reaction[i]);
        close(f.resultants[2].force[i], force[i]);
        close(f.resultants[2].moment[i], moment[i]);
    }
    Ok(())
}

fn dimensions(seed: &mut u32) -> [i128; 3] {
    std::array::from_fn(|_| {
        *seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i128::from(*seed % 9 + 2)
    })
}

#[test]
fn partial_faces_and_adjacent_clamps() -> Result<()> {
    let mut seed = 20261228;
    let d = dimensions(&mut seed);
    check(d, false, 0)?;
    check(d.map(|x| 3 * x), true, -17)
}

#[test]
fn generated_load_sets() -> Result<()> {
    let mut seed = 20261228;
    for _ in 0..50 {
        let d = dimensions(&mut seed);
        check(d, false, 0)?;
        check(d.map(|x| 3 * x), true, -17)?;
    }
    Ok(())
}

#[test]
fn reject_invalid_load_sets_without_editing() {
    let b = bar();
    let before = b.to_json();
    let invalid = |p: Study| assert!(solve_study(&b, &p).is_err());
    for id in [0, 6] {
        let mut p = study();
        p.loads.push((BTreeSet::from([id]), Load::Force([1.; 3])));
        invalid(p);
    }
    for load in [
        Load::Pressure(f64::NAN),
        Load::Force([0.; 3]),
        Load::Traction([f64::INFINITY; 3]),
    ] {
        let mut p = study();
        p.loads.push((BTreeSet::from([3]), load));
        invalid(p);
    }
    let mut p = study();
    p.fixed.push(BTreeSet::from([0]));
    invalid(p);
    let mut p = study();
    p.loads.push((BTreeSet::new(), Load::Pressure(2.)));
    invalid(p);
    invalid(Study {
        body_force: [f64::NAN; 3],
        ..study()
    });
    invalid(Study {
        body_force: [0.; 3],
        ..study()
    });
    assert_eq!(before, b.to_json());
}

#[test]
fn boundary_control_weights_follow_knots_and_world_normals() -> Result<()> {
    for (s, turn, offset) in [(1, false, 0), (3, true, -17)] {
        let mut b = stepped([4 * s, 4 * s, 2 * s], turn, offset);
        b.parents.truncate(1);
        b.interfaces.clear();
        b.boundary_regions.truncate(6);
        b.boundary_regions[1].region.domain = b.boundary_regions[0].region.domain;
        let mut p = study();
        p.fixed.truncate(1);
        p.body_force = [0.; 3];
        p.loads = vec![
            (BTreeSet::from([1]), Load::Pressure(2.)),
            (BTreeSet::from([1]), Load::Force([1., 2., 3.])),
        ];
        let length = (4 * s) as f64;
        let coarse = solve_study(&b, &p)?;
        assert_eq!(coarse.boundary.traces[&1].controls.len(), 16);
        p.spacing = length / 2.;
        let f = solve_study(&b, &p)?;
        let m = &f.boundary;
        assert_eq!(m.traces.len(), 2);
        assert!(m.reduction(0, 62).is_none());
        let fixed = &m.traces[&0];
        assert_eq!(fixed.controls.len(), 25);
        assert_eq!(fixed.spans.len(), 4);
        for &c in &fixed.controls {
            assert_eq!(m.reduction(0, c), Some([(0, 1.)].as_slice()));
        }
        let loaded = &m.traces[&1];
        assert_eq!(loaded.spans, [[1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]]);
        // The integral of an open cubic B-spline equals its support length
        // divided by four. A uniform split over the controls would fail.
        let w = [1., 2., 2., 2., 1.];
        for i in 0..5 {
            for j in 0..5 {
                let c = 100 + 5 * i + j;
                let (area, normal) = loaded.integrals[&c];
                let expected = length * length * w[i] * w[j] / 64.;
                assert!((area - expected).abs() < 1e-10);
                assert!((normal[usize::from(turn)] - expected).abs() < 1e-10);
                let terms = m.reduction(0, c).unwrap();
                assert_eq!(terms.len(), 1);
                assert!(terms[0].0 >= m.prescribed);
            }
        }
        assert_eq!(coarse.boundary.traces[&1].controls.len(), 16);
    }
    Ok(())
}

#[test]
fn clipped_surface_load_keeps_its_fraction_of_one_span() -> Result<()> {
    use solidcraft_trivariate::constraint_system::Ratio;
    let mut b = bar();
    let mut other = b.boundary_regions[1].clone();
    let cut = Ratio::new(1, 3)?;
    b.boundary_regions[1].region.domain[0][1] = cut;
    other.region.domain[0][0] = cut;
    b.boundary_regions.push(other);
    let mut p = study();
    p.fixed.truncate(1);
    p.body_force = [0.; 3];
    p.loads = vec![
        (BTreeSet::from([1]), Load::Pressure(2.)),
        (BTreeSet::from([6]), Load::Pressure(1.)),
    ];
    let f = solve_study(&b, &p)?;
    let left = &f.boundary.traces[&1];
    let right = &f.boundary.traces[&6];
    assert_eq!(left.spans, right.spans);
    assert_eq!(left.controls, right.controls);
    assert_ne!(left.region.domain, right.region.domain);
    for (t, area) in [(left, 8.), (right, 16.)] {
        assert!((t.integrals.values().map(|x| x.0).sum::<f64>() - area).abs() < 1e-10);
    }
    assert!((f.applied[0] + 32.).abs() < 1e-10);
    assert!((f.resultants[0].moment[2] - 16.).abs() < 1e-10);
    assert!((f.resultants[1].moment[2] - 64.).abs() < 1e-10);
    Ok(())
}

// Parallel guide planes suppress only their normal motion. Axial extension
// with Poisson contraction is affine even on the nonmatching step, when
// both parts of the loaded end are driven by consistent axial values.
#[test]
fn prescribed_components_on_partial_joins() -> Result<()> {
    use parents::solve_prescribed;
    let mut seed = 413_u32;
    for _ in 0..50 {
        let size: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (scale, turn, offset) in [(1, false, 0), (2, true, -7)] {
            let dims = size.map(|x| x * scale);
            let b = stepped(dims, turn, offset);
            let mut p = study();
            p.body_force = [0.; 3];
            p.poisson = 0.25;
            p.fixed = vec![
                [0].into(),
                [1].into(),
                [6].into(),
                [2, 8].into(),
                [4, 9].into(),
            ];
            let axis = usize::from(turn);
            let one = |d, v| std::array::from_fn(|i| (i == d).then_some(v));
            let strain = 0.001;
            let u = strain * dims[0] as f64;
            let bc = [
                one(axis, 0.),
                one(axis, u),
                one(axis, 2. * u),
                one(1 - axis, 0.),
                one(2, 0.),
            ];
            let f = solve_prescribed(&b, &p, &bc)?;
            let expected = 0.5 * p.young * strain * strain * f.volume;
            assert!((f.energy / expected - 1.).abs() < 1e-8);
            for (id, point) in [(0, [0.36, 0.43, 0.71]), (1, [0.79, 0.83, 0.4])] {
                let t = f.sample(id, point)?;
                assert!((t.stress[axis][axis] - p.young * strain).abs() < 1e-7);
                assert!(t.stress[1 - axis][1 - axis].abs() < 1e-7);
            }
            assert!(f.reactions[3][axis].abs() < 1e-9);
        }
    }
    Ok(())
}

#[test]
fn partial_supports_require_rigid_rank_and_compatible_shared_values() -> Result<()> {
    use parents::solve_prescribed;
    let b = bar();
    let before = b.to_json();
    let mut p = study();
    let x = [Some(0.), None, None];
    let full = [Some(0.); 3];
    assert!(solve_prescribed(&b, &p, &[x, x]).is_err());
    p.fixed[1] = [2].into();
    for bad in [
        [Some(0.1), None, None],
        [None; 3],
        [None, Some(f64::NAN), None],
    ] {
        assert!(solve_prescribed(&b, &p, &[full, bad]).is_err());
    }
    assert!(solve_prescribed(&b, &p, &[full]).is_err());
    p.loads.push(([2].into(), Load::Traction([0., 0., 1.])));
    let f = solve_prescribed(&b, &p, &[full, x])?;
    assert!((f.applied[2] - 20.).abs() < 1e-8);
    assert_eq!(f.reactions[1][2], 0.);
    assert_eq!(before, b.to_json());
    Ok(())
}
