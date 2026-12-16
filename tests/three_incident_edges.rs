//! Both the vertical profile and the original neighbouring rails keep
//! their own dimensions. All picks name original section entities.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    section_patches::{section_recipe_from_spans, NativeFeature, TreatmentStep},
};
const CONTOUR: &str = "support-outline";
fn op(size: i128, round: bool) -> EdgeOperation {
    let m = RationalMeasure {
        numerator: size,
        denominator: 4,
    };
    if round {
        EdgeOperation::Fillet { radius_mm: m }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: m,
            setback_second_mm: m,
        }
    }
}
fn upright(operation: EdgeOperation) -> TreatmentStep {
    TreatmentStep {
        contour: CONTOUR.into(),
        first: "a".into(),
        second: "b".into(),
        operation,
    }
}
fn base(x: i64, y: i64, turn: usize, s: i64) -> NativeFeature {
    trapezoid(x, y, turn, s, 0, 20)
}
fn trapezoid(x: i64, y: i64, turn: usize, s: i64, dx: i64, height: i64) -> NativeFeature {
    let v = [[0, 0], [32, 0], [32 + dx, height], [0, height]].map(|[a, b]| {
        let [a, b] = [[a, b], [-b, a], [-a, -b], [b, -a]][turn % 4];
        [(x + s * a) as f64, (y + s * b) as f64, 1.]
    });
    let spans = (0..4)
        .map(|i| vec![v[i], v[(i + 1) % 4]])
        .collect::<Vec<_>>();
    NativeFeature::new(
        "base".into(),
        section_recipe_from_spans(
            &spans,
            &["a", "b", "c", "d"].map(str::to_string),
            10. * s as f64,
            "support",
        )
        .unwrap(),
    )
    .unwrap()
}
fn add(f: &mut NativeFeature, i: usize, ops: [EdgeOperation; 3], upper: bool) {
    if i == 0 {
        f.push_step(upright(ops[0])).unwrap()
    } else {
        f.continue_cap(CONTOUR, upper, ops[i], vec![["a", "b"][i - 1].into()])
            .unwrap();
    }
}
fn check(f: &NativeFeature) {
    f.body().validate_interface_orientation().unwrap();
    let saved = f.to_json();
    let g = NativeFeature::from_json(&saved).unwrap();
    assert_eq!(&g.definition_body().unwrap(), f.body());
    f.body().export_step_split_edges().unwrap();
}
#[test]
fn three_incident_profiles_preserve_individual_lengths() {
    let mut seed = 0x8c4a_e873_99e7u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64
    };
    for k in 0..52 {
        let scale = 1 + next() % 3;
        let s = i128::from(scale);
        let origin = [next() % 57 - 28, next() % 61 - 30];
        let mut f = base(origin[0], origin[1], k, scale);
        let mut other = f.clone();
        let upper = k % 3 != 1;
        let ops = [
            op(4 * s, k % 2 == 1),
            op(2 * s, k % 4 >= 2),
            op(3 * s, k % 5 == 2 && k % 4 >= 2),
        ];
        let order = [
            [0, 1, 2],
            [1, 0, 2],
            [1, 2, 0],
            [0, 2, 1],
            [2, 1, 0],
            [2, 0, 1],
        ][k % 6];

        for i in order {
            add(&mut f, i, ops, upper)
        }
        check(&f);
        check_profile(&f, origin, k, s, upper, k % 2 == 1);
        for i in [0, 1, 2] {
            add(&mut other, i, ops, upper)
        }
        assert_eq!(f.body(), other.body());
    }
}

// Independent geometrical check. On each end plane the original
// vertical section must meet the two inset lines at the requested
// setbacks, including intermediate points on a rational arc.
fn check_profile(
    f: &NativeFeature,
    origin: [i64; 2],
    turn: usize,
    scale: i128,
    upper: bool,
    round: bool,
) {
    use solidcraft_trivariate::constraint_system::Ratio;
    use solidcraft_trivariate::exact::bezier::Q;
    let q = |x: i128| Q::from_integer(x.into());
    let mut samples = 0;
    for face in &f.body().boundary_regions {
        let line = &face.lineage;
        let Ok(id) = line.field("sketch_entity_id").and_then(|v| v.text()) else {
            continue;
        };
        if ["a", "b", "c", "d"].contains(&id) {
            continue;
        }
        let r = &face.region;
        let parent = f.body().parent(&r.parent_id).unwrap();
        let [a, b] = r.domain[0].clone();
        let mid = Ratio::new(
            a.numerator() * b.denominator() + b.numerator() * a.denominator(),
            2 * a.denominator() * b.denominator(),
        )
        .unwrap();
        for top in [false, true] {
            let at = |v| if v { Ratio::one() } else { Ratio::zero() };
            for t in [a.clone(), mid.clone(), b.clone()] {
                let mut uvw = [t.clone(), t, at(top)];
                uvw[r.axis] = at(r.upper);
                let [x, y, z] = parent.evaluate(uvw).unwrap().point;
                assert_eq!(z, if top { q(10 * scale) } else { q(0) });
                let (x, y) = (x - q(origin[0].into()), y - q(origin[1].into()));
                let (x, y) = match turn % 4 {
                    0 => (x, y),
                    1 => (y, -x),
                    2 => (-x, -y),
                    _ => (-y, x),
                };
                let shift = if top == upper { q(scale) / q(4) } else { q(0) };
                let u = q(32 * scale) - x - q(3) * &shift;
                let v = y - q(2) * shift;
                let r = q(scale);
                assert!(u >= q(0) && v >= q(0) && u <= r && v <= r);
                if round {
                    let (a, b) = (&r - u, &r - v);
                    assert_eq!(&a * &a + &b * &b, &r * &r);
                } else {
                    assert_eq!(u + v, r);
                }
                samples += 1;
            }
        }
    }
    assert!(samples >= 6);
}

#[test]
fn acute_and_obtuse_corners_follow_the_two_physical_setbacks() {
    use solidcraft_trivariate::constraint_system::Ratio;
    use solidcraft_trivariate::exact::bezier::Q;
    let q = |x: i64| Q::from_integer(x.into());
    for (offset, hyp) in [(5, 13), (9, 15), (16, 20)] {
        for dx in [-offset, offset] {
            for (z, a, b) in [
                (true, true, true),
                (false, true, false),
                (true, false, true),
                (false, false, false),
            ] {
                let mut f = trapezoid(0, 0, 0, 1, dx, 12);
                for i in [0, 1, 2] {
                    add(&mut f, i, [op(4, z), op(2, a), op(3, b)], true);
                }
                check(&f);
                let mut samples = 0;
                for face in &f.body().boundary_regions {
                    let Ok(id) = face
                        .lineage
                        .field("sketch_entity_id")
                        .and_then(|v| v.text())
                    else {
                        continue;
                    };
                    if ["a", "b", "c", "d"].contains(&id) {
                        continue;
                    }
                    let r = &face.region;
                    let parent = f.body().parent(&r.parent_id).unwrap();
                    for t in r.domain[0].clone() {
                        let at = |v| if v { Ratio::one() } else { Ratio::zero() };
                        let point = |top| {
                            let mut uvw = [t.clone(), t.clone(), at(top)];
                            uvw[r.axis] = at(r.upper);
                            parent.evaluate(uvw).unwrap().point
                        };
                        let [x, y, _] = point(false);
                        let [u, v, _] = point(true);
                        // Project the net translation onto both inward normals.
                        let dy = v - y;
                        assert_eq!(q(2) * &dy, q(1));
                        assert_eq!(q(4) * (q(dx) * dy - q(12) * (u - x)), q(3 * hyp));
                        samples += 1;
                    }
                }
                assert!(samples >= 2);
            }
        }
    }
}

#[test]
fn short_bevel_ends_partway_along_the_adjacent_round() {
    let ops = [op(4, true), op(2, false), op(3, true)];
    for order in [[0, 1, 2], [0, 2, 1]] {
        let mut f = base(0, 0, 0, 1);
        for i in order {
            add(&mut f, i, ops, true);
        }
        check(&f);
        check_profile(&f, [0, 0], 0, 1, true, true);
    }
}

#[test]
fn three_at_once_then_resize_one_rail() {
    let mut f = base(0, 0, 0, 1);
    f.incident_edges(upright(op(2, true)), true, vec!["a".into(), "b".into()])
        .unwrap();
    let rows = f.design_rows().unwrap();
    assert_eq!(rows.len(), 4);
    let i = rows
        .iter()
        .position(|r| r.edge_label() == Some("+a"))
        .unwrap();
    let bigger = f.with_design_lengths(i, &[750000]).unwrap();
    let rows = bigger.design_rows().unwrap();
    let length = |s| {
        rows.iter()
            .find(|r| r.edge_label() == Some(s))
            .unwrap()
            .ticks[0]
    };
    assert_eq!(
        (length("Z"), length("+a"), length("+b")),
        (500000, 750000, 500000)
    );
    check(&bigger);
    let mut original = base(0, 0, 0, 1);
    let saved = original.revision();
    for picks in [vec![], vec!["b".into(), "c".into()]] {
        assert!(original
            .incident_edges(upright(op(2, true)), true, picks)
            .is_err());
        assert_eq!(saved, original.revision());
    }
    assert!(original
        .incident_edges(upright(op(60, true)), true, vec!["a".into()])
        .is_err());
    assert_eq!(saved, original.revision());
    assert!(f.with_design_lengths(i, &[30_000_000]).is_err());
    check(&f);
}

// From a SolidCraft sketch with a tangent exterior arc, circular hole
// and cubic through contour. Only the original section is needed.
fn treated_plate() -> NativeFeature {
    let source = solidcraft_trivariate::json::parse(include_str!(
        "regressions/three_edge_replay/plate.json"
    ))
    .unwrap();
    let mut before = NativeFeature::new("plate".into(), source).unwrap();
    let contour = "sketch1-outline";
    before
        .continue_cap(
            contour,
            true,
            op(2, true),
            ["a1", "l2", "l3"].map(String::from).to_vec(),
        )
        .unwrap();
    before
        .cap_edit("sketch1-hole1", true, op(2, false))
        .unwrap();
    before.cap_edit("sketch1-hole2", true, op(2, true)).unwrap();
    before
}

#[test]
fn longitudinal_edit_replays_prior_fitted_hole_overflow() {
    let contour = "sketch1-outline";
    let mut before = treated_plate();
    // Both quarter-size operations also need the common node retry.
    // A dyadic denominator alone can overflow the protected trace.
    for operation in [op(2, true), op(1, true), op(1, false)] {
        let mut after = before.clone();
        after
            .push_step(TreatmentStep {
                contour: contour.into(),
                first: "l4".into(),
                second: "l1".into(),
                operation,
            })
            .unwrap();
        assert_eq!(before.edits().len(), after.edits().len());
        for (a, b) in before.edits().iter().zip(after.edits()) {
            assert_eq!(a.operation, b.operation);
        }
        check(&after);
        let unchanged = after.revision();
        assert!(after
            .continue_cap(contour, true, op(500, true), vec!["l4".into()])
            .is_err());
        assert_eq!(after.revision(), unchanged);
    }
    // At the other corner the excessive denominator occurs on a shared
    // normal of the cubic contour. A smaller common gauge must allow the
    // actual Jacobian gate to run. Never accept a failed gate.
    let revision = before.revision();
    match before.push_step(TreatmentStep {
        contour: contour.into(),
        first: "l1".into(),
        second: "l2".into(),
        operation: op(2, false),
    }) {
        Ok(_) => check(&before),
        Err("native_cap_cell_inconclusive") => assert_eq!(before.revision(), revision),
        Err(e) => panic!("unexpected failure on the fitted contour: {e}"),
    }
}

// Preserve the assignments on both holes when adding an adjoining end
// round with a different radius. The selection identifies one original
// sketch edge even when SolidCraft presents several smaller fragments.
#[test]
fn unequal_end_rounds_keep_both_treated_openings() {
    let before = treated_plate();
    let contour = "sketch1-outline";
    let original = before.to_json();
    for size in [1, 4] {
        let mut f = before.clone();
        let picks = f.cap_chain(contour, true, &["l1".into()], true).unwrap();
        assert_eq!(picks, ["l1"]);
        f.continue_cap(contour, true, op(size, true), picks)
            .unwrap();
        assert_eq!(f.edits().len(), before.edits().len() + 1);
        for old in before.edits() {
            assert!(f.edits().iter().any(|e| e.operation == old.operation));
        }
        check(&f);
        let saved = f.to_json();
        // Editing in the tree can move a profile across its neighbour.
        // Locate it by lineage again after the order changes.
        let front = |g: &NativeFeature| {
            g.design_rows()
                .unwrap()
                .iter()
                .position(|row| row.target.ends_with("+ l1"))
                .unwrap()
        };
        let other = if size == 1 { 4 } else { 1 };
        let resized = f
            .with_design_lengths(front(&f), &[other * 250_000])
            .unwrap();
        let mut direct = before.clone();
        direct
            .continue_cap(contour, true, op(other, true), vec!["l1".into()])
            .unwrap();
        assert_eq!(resized.body(), direct.body());
        assert_eq!(resized.edits().len(), f.edits().len());
        assert!(f.with_design_lengths(front(&f), &[25_000_000]).is_err());
        assert_eq!(f.to_json(), saved);
        assert!(f
            .continue_cap(contour, true, op(100, true), vec!["l1".into()])
            .is_err());
        assert_eq!(f.to_json(), saved);
    }
    assert_eq!(before.to_json(), original);
}

// A shared axial profile alone is insufficient here. The fitted opening
// and the outer strip must also admit one gauge for the stored net.
#[test]
fn adjacent_rounds_replay_spline_directions_in_the_same_gauge() {
    let before = treated_plate();
    for numerator in [30, 40, 60, 125] {
        let mut f = before.clone();
        let operation = EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator,
                denominator: 100,
            },
        };
        f.continue_cap("sketch1-outline", true, operation, vec!["l1".into()])
            .unwrap();
        assert_eq!(f.edits().len(), before.edits().len() + 1);
        assert!(f
            .design_rows()
            .unwrap()
            .iter()
            .any(|r| r.target.ends_with("+ l1") && r.ticks == [numerator * 10_000]));
        check(&f);
    }
}
