use super::*;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    json::Json,
    nurbs_body::{layered_section, DesignBoundaryRegion},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::WideNurbsVolume,
};
fn ratio(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
pub(super) fn stepped(size: [i128; 3], turn: bool, offset: i128) -> WideNurbsBody {
    let [a, b, c] = size;
    let unit = [ratio(0, 1), ratio(1, 1)];
    let mut parents = vec![];
    let mut boundary_regions = vec![];
    let face = |i: usize, axis, upper| BoundaryRegion {
        parent_id: i.to_string(),
        axis,
        upper,
        domain: [unit, unit],
    };
    let half = ratio(1, 2);
    for i in 0..2 {
        // Reverse both planar axes on the shorter column.
        let mut controls = vec![];
        for u in 0..2 {
            for v in 0..2 {
                for w in 0..2 {
                    let (x, y, z) = if i == 0 {
                        (u * a, v * b, 2 * c * w)
                    } else {
                        ((2 - u) * a, (1 - v) * b, c * w)
                    };
                    let (x, y) = if turn { (-y, x) } else { (x, y) };
                    let g = 1_i128 << 70;
                    controls.push([(x + offset) * g, (y - offset) * g, (z + offset) * g, g]);
                }
            }
        }
        parents.push(WideNurbsVolume {
            id: i.to_string(),
            degrees: [1; 3],
            shape: [2; 3],
            knots: std::array::from_fn(|_| vec![unit[0], unit[0], unit[1], unit[1]]),
            controls,
        });
        for axis in 0..3 {
            for upper in [false, true] {
                let mut region = face(i, axis, upper);
                if axis == 0 && upper {
                    if i == 1 {
                        continue;
                    }
                    region.domain[1][0] = half;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region,
                    feature: "boundary".into(),
                    lineage: Json::Object(Default::default()),
                    metadata: Json::Object(Default::default()),
                })
            }
        }
    }
    let mut first = face(0, 0, true);
    first.domain[1][1] = half;
    let link = VolumeInterface {
        first,
        second: face(1, 0, true),
        orientation: Orientation {
            swap: false,
            flip_first: true,
            flip_second: false,
        },
    };
    WideNurbsBody {
        parents,
        boundary_regions,
        interfaces: vec![link],
        embedded_edges: vec![],
    }
}

fn interval_point(domain: &[Ratio; 2], numerator: usize, denominator: usize) -> Ratio {
    let a = q(domain[0].clone());
    let b = q(domain[1].clone());
    let t = Q::new(numerator.into(), denominator.into());
    let value = &a + (&b - &a) * t;
    Ratio::new(
        num_traits::ToPrimitive::to_i128(value.numer()).unwrap(),
        num_traits::ToPrimitive::to_i128(value.denom()).unwrap(),
    )
    .unwrap()
}

fn split_vertical_interfaces(mut body: WideNurbsBody, parts: usize) -> WideNurbsBody {
    assert!(parts > 1);
    let mut split = Vec::new();
    for link in body.interfaces {
        assert!(link.first.axis < 2 && link.second.axis < 2);
        assert!(!link.orientation.swap && !link.orientation.flip_second);
        for i in 0..parts {
            let mut piece = link.clone();
            for region in [&mut piece.first, &mut piece.second] {
                let whole = region.domain[1].clone();
                region.domain[1] = [
                    interval_point(&whole, i, parts),
                    interval_point(&whole, i + 1, parts),
                ];
            }
            split.push(piece);
        }
    }
    body.interfaces = split;
    body
}

fn scale_translate_column_body(
    body: &mut WideNurbsBody,
    numerator: i128,
    denominator: i128,
    shift: [i128; 3],
) {
    assert!(numerator > 0 && denominator > 0);
    for parent in &mut body.parents {
        for control in &mut parent.controls {
            let weight = control[3];
            for axis in 0..3 {
                control[axis] = control[axis] * numerator
                    + weight * denominator * shift[axis];
            }
            control[3] = weight * denominator;
        }
    }
}

fn rotate_column_body_quarter_turn(body: &mut WideNurbsBody) {
    for parent in &mut body.parents {
        for control in &mut parent.controls {
            let [x, y] = [control[0], control[1]];
            control[0] = -y;
            control[1] = x;
        }
    }
}

fn public_layered_body(name: &str) -> WideNurbsBody {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/rounded_planar_layered_body");
    let blocks = solidcraft_trivariate::json::parse(
        &std::fs::read_to_string(root.join(format!("{name}.blocks.json"))).unwrap(),
    )
    .unwrap();
    let layers = solidcraft_trivariate::json::parse(
        &std::fs::read_to_string(root.join(format!("{name}.layers.json"))).unwrap(),
    )
    .unwrap();
    let input = layered_section::LayeredSectionInput::from_documents(&blocks, &layers).unwrap();
    let body = layered_section::build(&input).unwrap().body;
    WideNurbsBody::from_json(&body.to_json()).unwrap()
}

#[test]
fn exact_partial_height_trace_tiles_are_strongly_assembled() -> Result<()> {
    let mut seed = 89431_u32;
    for case in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let parts = usize::try_from(seed % 5 + 2).unwrap();
        let large = case % 3 == 0;
        let tiny = case % 3 == 1;
        let (scale, denominator, turn, offset) = match (large, tiny) {
            (true, _) => (1_000_000, 1, case % 2 != 0, -17),
            (_, true) => (1, 1_000_000, case % 2 != 0, 23),
            _ => (3, 1, case % 2 != 0, -7),
        };
        let mut body = stepped(dims, turn, 0);
        scale_translate_column_body(&mut body, scale, denominator, [offset; 3]);
        let body = split_vertical_interfaces(body, parts);
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        let cells = plan(&body, 3, f64::MAX)?;
        let traces = traces::Traces::build(&body, &cells, 3)?;
        assert_eq!(traces.shared, 1, "generated case {case}");
    }

    for name in ["rod_tangent", "lever_tangent_top"] {
        let body = public_layered_body(name);
        body.validate_structure()?;
        let solution = solve::run(&body, 20.)?;
        assert!(solution.residual < 1e-8, "{name}: residual={}", solution.residual);
        assert!(solution.audit.jump < 1e-8, "{name}: jump={}", solution.audit.jump);
        let cells = plan(&body, 3, 20.)?;
        let base = traces::Traces::build(&body, &cells, 3)?;
        for (numerator, denominator, shift) in [
            (1, 1, [0, 0, 0]),
            (1_000_000, 1, [17, -23, 31]),
            (1, 1_000_000, [-11, 19, -29]),
        ] {
            let mut placed = body.clone();
            scale_translate_column_body(&mut placed, numerator, denominator, shift);
            if numerator != 1 || denominator != 1 {
                rotate_column_body_quarter_turn(&mut placed);
            }
            placed.validate_structure()?;
            let spacing = 20. * numerator as f64 / denominator as f64;
            let cells = plan(&placed, 3, spacing)?;
            let traces = traces::Traces::build(&placed, &cells, 3)?;
            assert_eq!(traces.shared, base.shared, "{name}: scale={numerator}/{denominator}");
        }
    }
    Ok(())
}

#[test]
fn partial_height_trace_gap_or_duplicate_is_refused() -> Result<()> {
    let mut missing = split_vertical_interfaces(stepped([2, 4, 3], false, 0), 3);
    missing.interfaces.remove(1);
    let cells = plan(&missing, 3, f64::MAX)?;
    assert!(traces::Traces::build(&missing, &cells, 3).is_err());

    let mut duplicated = split_vertical_interfaces(stepped([2, 4, 3], false, 0), 3);
    duplicated.interfaces.push(duplicated.interfaces[0].clone());
    let cells = plan(&duplicated, 3, f64::MAX)?;
    assert!(traces::Traces::build(&duplicated, &cells, 3).is_err());
    Ok(())
}

#[test]
fn seeded_steps_in_two_frames() -> Result<()> {
    let mut seed = 101_u32;
    for _ in 0..50 {
        let size = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (scale, turn, offset) in [(1, false, 0), (3, true, -7)] {
            let dims = size.map(|l| l * scale);
            let body = stepped(dims, turn, offset);
            let data = body.to_json();
            let read = WideNurbsBody::from_json(&data)?;
            let solution = solve::run(&read, 16. * scale as f64)?;
            assert_eq!(solution.shared, 1);
            // Two layers on the taller column, one on the shorter.
            assert_eq!(solution.displacement.len(), 3 * (9 * 5 + 6 * 3));
            assert!(
                (solution.volume / (3 * dims.iter().product::<i128>()) as f64 - 1.).abs() < 1e-12
            );
            assert!(solution.audit.jump < 1e-12 && solution.audit.affine < 1e-11);
            assert_eq!(read.to_json(), data);
        }
    }
    Ok(())
}
#[test]
fn reject_tilted_columns_and_unmatched_heights() {
    let mut b = stepped([2, 4, 3], false, 0);
    for h in [0., -1., f64::NAN, f64::INFINITY, 1e-12] {
        assert!(solve::run(&b, h).is_err())
    }
    b.parents[0].controls[1][0] += 1;
    let before = b.to_json();
    assert!(solve::run(&b, 3.).is_err());
    assert_eq!(b.to_json(), before);
    b.parents[0].controls[1][0] -= 1;
    b.interfaces[0].first.domain[1][1] = ratio(1, 3);
    assert!(solve::run(&b, 3.).is_err());
    assert!(WideNurbsBody::from_json(&b.to_json()).is_err())
}

#[test]
fn cubic_seeded_partial_heights() -> Result<()> {
    let mut seed = 971u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let body = stepped(size, rot, o);
            let old = body.to_json();
            let r = solve::smooth(&body, 16. * s as f64)?;
            assert_eq!(r.shared, 1);
            // One cubic cell per direction per occupied level.
            assert_eq!(r.displacement.len(), 3 * (16 * 7 + 12 * 4));
            assert!((r.volume / (3 * size.iter().product::<i128>()) as f64 - 1.).abs() < 1e-12);
            assert!(r.audit.affine < 1e-10 && r.audit.jump < 1e-12);
            assert_eq!(body.to_json(), old);
        }
    }
    Ok(())
}

#[test]
fn smooth_refusals_do_not_change_the_body() {
    let mut b = stepped([2, 4, 3], false, 0);
    for h in [0., -1., f64::NAN, f64::INFINITY, 1e-14] {
        let old = b.to_json();
        assert!(solve::smooth(&b, h).is_err());
        assert_eq!(old, b.to_json());
    }
    b.parents[0].controls[1][0] += 1;
    assert!(solve::smooth(&b, 4.).is_err());
    b.parents[0].controls[1][0] -= 1;
    b.interfaces[0].first.domain[1][1] = ratio(1, 3);
    assert!(solve::smooth(&b, 4.).is_err());
}

#[test]
fn simple_knots_reproduce_a_cubic_and_its_gradient() {
    for n in 1..=16 {
        let knots = |i: usize| i.saturating_sub(3).min(n) as f64 / n as f64;
        for i in 0..=7 * n {
            let x = i as f64 / (7 * n) as f64;
            let mut jet = [0.; 2];
            for (j, b) in cubic::basis(n, x).iter().enumerate() {
                let c = knots(j + 1) * knots(j + 2) * knots(j + 3);
                for k in 0..2 {
                    jet[k] += b[k] * c;
                }
            }
            assert!((jet[0] - x.powi(3)).abs() < 1e-12);
            assert!((jet[1] - 3. * x * x).abs() < 1e-11);
        }
    }
}

#[test]
fn refine_partial_pairs_and_reject_invalid_probes() -> Result<()> {
    let mut seed = 4984u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let b = stepped(size, rot, o);
            let old = b.to_json();
            let f = adaptive::refine(&b, 9. * s as f64)?;
            let r = &f.solution;
            assert_eq!(r.shared, 1);
            assert!(r.audit.jump < 1e-12 && r.audit.affine < 1e-11);
            assert!((r.volume / (3 * size.iter().product::<i128>()) as f64 - 1.).abs() < 1e-11);
            f.report(&b, "1", [0.2, 0.8, o as f64 + 0.5])?;
            assert!(f
                .report(&b, "1", [0.2, 0.8, (o + 2 * size[2]) as f64])
                .is_err());
            assert!(f.report(&b, "0", [1.1, 0., o as f64]).is_err());
            assert_eq!(old, b.to_json());
        }
    }
    Ok(())
}

fn label_caps(b: &mut WideNurbsBody) -> Result<()> {
    for w in &mut b.boundary_regions {
        if w.region.axis == 2 {
            w.lineage = parse(if !w.region.upper {
                r#"{"operation_id":"base"}"#
            } else if w.region.parent_id == "0" {
                r#"{"operation_ids":["a","b"]}"#
            } else {
                r#"{"operation_id":"side"}"#
            })?;
        }
    }
    Ok(())
}

#[test]
fn seeded_pressure_uses_only_the_named_cap() -> Result<()> {
    let mut seed = 9249u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        let mut previous = None;
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let mut b = stepped(size, rot, o);
            label_caps(&mut b)?;
            let before = b.to_json();
            let req = faces::Request {
                fixed: "base".into(),
                loaded: "a,b".into(),
                pressure: 2.,
            };
            let field =
                solve::loaded(&b, 16. * s as f64, &BTreeSet::new(), Some(req.resolve(&b)?))?;
            let resolved = req.resolve(&b)?;
            let marked = resolved.footprint(&b)?;
            assert_eq!(marked, BTreeSet::from([0, 1]));
            let zoom = solve::loaded(&b, 16. * s as f64, &marked, Some(resolved))?;
            assert!(zoom.slabs.iter().all(|l| l.n == 2));
            assert!(zoom.patches.iter().all(|p| p.n == [2, 2]));
            assert!((zoom.solution.force / field.solution.force - 1.).abs() < 1e-12);
            let xml = view::render(&field)?;
            assert!(xml.contains(r#"NumberOfCells="12""#));
            assert!(xml.contains(r#"NumberOfPoints="54""#));
            assert!(xml.contains(r#"Name="u" NumberOfComponents="3""#));
            let sol = field.solution;
            assert!((sol.force / (2 * size[0] * size[1]) as f64 - 1.).abs() < 1e-12);
            for (&(z, _), &i) in &sol.nodes {
                if z == 0 {
                    assert_eq!(sol.displacement[i..i + 3], [0.; 3]);
                }
            }
            if let Some(first) = previous {
                let ratio: f64 = sol.work / first;
                assert!((ratio - 27.).abs() < 1e-7);
            }
            previous = Some(sol.work);
            assert_eq!(before, b.to_json());
        }
    }
    Ok(())
}

#[test]
fn face_failures_are_transactional() -> Result<()> {
    let mut b = stepped([3, 5, 7], false, 0);
    label_caps(&mut b)?;
    let before = b.to_json();
    for (fixed, loaded, pressure) in [
        ("base", "a", 1.),
        ("base", "a,b", 0.),
        ("lost", "side", 1.),
        ("base", "a,b", f64::NAN),
        ("side", "base", 1.),
    ] {
        assert!(faces::Request {
            fixed: fixed.into(),
            loaded: loaded.into(),
            pressure
        }
        .resolve(&b)
        .is_err());
    }
    assert_eq!(before, b.to_json());
    let req = faces::Request {
        fixed: "base".into(),
        loaded: "a,b".into(),
        pressure: 1.,
    };
    let w = b
        .boundary_regions
        .iter_mut()
        .find(|w| w.region.axis == 2 && w.region.upper)
        .unwrap();
    w.region.domain[0][1] = ratio(1, 2);
    assert!(req.resolve(&b).is_err());
    Ok(())
}

#[test]
fn graded_basis_and_clock_reversal() {
    for base in [1, 2, 7] {
        for ends in [[false, false], [true, false], [false, true], [true, true]] {
            let g = shoulder::Knots::new(base, ends);
            let n = g.spans();
            for i in 0..=2 * n {
                let t = g.half(i);
                assert!((1. - t - g.reversed().half(2 * n - i)).abs() < 1e-14);
                if i < 2 * n {
                    assert!(t < g.half(i + 1));
                }
                let f = cubic::values(g, t);
                let mut v = [0.; 2];
                for (j, a) in f.iter().enumerate() {
                    let p = (1..=3)
                        .map(|k| g.at((j + k).saturating_sub(3).min(n)))
                        .product::<f64>();
                    for d in 0..2 {
                        v[d] += a[d] * p;
                    }
                }
                assert!((v[0] - t.powi(3)).abs() < 1e-13);
                assert!((v[1] - 3. * t * t).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn seeded_pressure_grades_only_analysis_knots() -> Result<()> {
    let mut seed = 17327u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        let mut previous = None;
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let mut b = stepped(size, rot, o);
            label_caps(&mut b)?;
            let before = b.to_json();
            let req = faces::Request {
                fixed: "base".into(),
                loaded: "side".into(),
                pressure: 2.,
            };
            let f = req.resolve(&b)?;
            let marked = f.footprint(&b)?;
            let field = solve::profile(&b, 16. * s as f64, &marked, Some(f), shoulder::Mode::Both)?;
            assert!(field.slabs.iter().all(|l| l.n == 4));
            assert!(field.patches.iter().all(|p| p.n == [4, 2]));
            // Compare the solved vector at the same physical station.
            // Both parameters run backwards in the shorter column.
            for t in [0.02, 0.41, 0.97, 1.] {
                let mut displacements = [[0.; 3]; 2];
                for (idx, c) in field.cells.iter().enumerate() {
                    let v = if c.parent == 0 { t } else { 1. - t };
                    let sample = field.patches[idx].sample([1., v])?;
                    displacements[c.parent] = field.at(idx, &sample, 0, t)?.0;
                }
                for d in 0..3 {
                    assert!((displacements[0][d] - displacements[1][d]).abs() < 1e-14);
                }
            }
            let sol = &field.solution;
            assert!((sol.force / (2 * size[0] * size[1]) as f64 - 1.).abs() < 1e-12);
            assert!(sol.work > 0.);
            assert!(sol.audit.jump < 1e-10 && sol.audit.affine < 1e-10);
            for (&(z, _), &i) in &sol.nodes {
                if z == 0 {
                    assert_eq!(sol.displacement[i..i + 3], [0.; 3]);
                }
            }
            if let Some(first) = previous {
                let ratio: f64 = sol.work / first;
                assert!((ratio - 27.).abs() < 1e-7);
            }
            previous = Some(sol.work);
            assert_eq!(before, b.to_json());
        }
    }
    Ok(())
}

#[test]
fn grading_requires_a_loaded_step() -> Result<()> {
    let mut b = stepped([2, 4, 3], false, 0);
    label_caps(&mut b)?;
    let before = b.to_json();
    let req = faces::Request {
        fixed: "base".into(),
        loaded: "a,b".into(),
        pressure: 2.,
    };
    for f in [Some(req.resolve(&b)?), None] {
        assert!(solve::profile(&b, 4., &BTreeSet::new(), f, shoulder::Mode::Both).is_err());
    }
    assert_eq!(before, b.to_json());
    Ok(())
}

#[test]
fn host_measures_load_conservation_and_clamp_identity() -> Result<()> {
    let mut seed = 34197u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (scale, rot, offset) in [(1, false, 0), (2, true, -7)] {
            let size = dims.map(|x| x * scale);
            let mut body = stepped(size, rot, offset);
            label_caps(&mut body)?;
            let v = host::Volumes {
                body,
                displaced: 0,
                profile_bound_mm: None,
            };
            let before = v.body.to_json();
            let seat = v
                .caps()?
                .into_iter()
                .find(|c| c.operations == ["side"])
                .unwrap();
            let mut bc = host::Conditions::default();
            bc.clamped.extend([(0, false), (1, false)]);
            let prep = v.prepare(16. * scale as f64, BTreeSet::from([seat.cap]), false)?;
            let [a, b, c] = size.map(|x| x as f64);
            let m = prep.measures();
            let s = &m.sections[&seat.cap.0];
            assert!((m.volume / (3. * a * b * c) - 1.).abs() < 1e-12);
            assert!((s.area / (a * b) - 1.).abs() < 1e-12);
            let xy = if rot {
                [-b / 2., 1.5 * a]
            } else {
                [1.5 * a, b / 2.]
            };
            for d in 0..2 {
                let centre = xy[d]
                    + if d == 0 {
                        offset as f64
                    } else {
                        -offset as f64
                    };
                assert!((s.first[d] / s.area - centre).abs() < 1e-11);
            }
            let force = [3., -4., -10.];
            bc.traction.insert(seat.cap, force.map(|x| x / s.area));
            let field = prep.solve(70000., 0.33, &bc)?;
            for d in 0..3 {
                assert!((field.applied()[d] - force[d]).abs() < 1e-9);
                let r: f64 = field.reactions().iter().map(|(_, f)| f[d]).sum();
                assert!((r + force[d]).abs() < 1e-8);
            }
            assert!(field.at(seat.point, 1e-8).is_some());
            assert_eq!(before, v.body.to_json());
        }
    }
    Ok(())
}

#[test]
fn host_fails_closed_before_solving() -> Result<()> {
    let mut body = stepped([2, 4, 3], false, 0);
    label_caps(&mut body)?;
    let mut v = host::Volumes {
        body,
        displaced: 0,
        profile_bound_mm: None,
    };
    let before = v.body.to_json();
    let load = BTreeSet::from([(1, true)]);
    assert!(v.prepare(4., BTreeSet::from([(2, true)]), false).is_err());
    assert!(v.prepare(4., BTreeSet::from([(1, false)]), true).is_err());
    let mut bc = host::Conditions::default();
    bc.traction.insert((1, true), [0., 0., -1.]);
    bc.clamped.insert((1, true));
    assert!(v
        .prepare(4., load.clone(), false)?
        .solve(70000., 0.33, &bc)
        .is_err());
    bc.clamped = BTreeSet::from([(0, false)]);
    assert!(v
        .prepare(4., load.clone(), false)?
        .solve(70000., 0.5, &bc)
        .is_err());
    v.displaced = 1;
    assert!(v.prepare(4., load, false).is_err());
    assert_eq!(before, v.body.to_json());
    Ok(())
}

#[test]
fn wall_loads_and_symmetries_use_only_exposed_segments() -> Result<()> {
    use host::{Surface, WallLoad};
    let mut seed = 9871u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 5 + 1)
        });
        for (scale, rot, offset) in [(1, false, 0), (2, true, -11)] {
            let size = dims.map(|x| x * scale);
            let mut body = stepped(size, rot, offset);
            label_caps(&mut body)?;
            let before = body.to_json();
            let v = host::Volumes {
                body,
                displaced: 0,
                profile_bound_mm: None,
            };
            let prep = v.prepare_surfaces(16. * scale as f64, BTreeSet::new(), false)?;
            let [a, b, c] = size.map(|x| x as f64);
            let mut bc = host::Conditions::default();
            let x = usize::from(rot);
            let y = 1 - x;
            let mut partial = false;
            for (id, w) in prep.measures().walls.iter().enumerate() {
                let face = Surface::Wall(id);
                let mut fixed = [None; 3];
                if w.vector_area[x] < -w.area / 2. {
                    fixed[x] = Some(0.);
                }
                if w.vector_area[y] * (if rot { -1. } else { 1. }) < -w.area / 2. {
                    fixed[y] = Some(0.);
                }
                if fixed.iter().any(Option::is_some) {
                    bc.supports.insert(face, fixed);
                }
                if w.vector_area[x] > w.area / 2. {
                    assert!(
                        (w.area / (b * c) - 1.).abs() < 1e-12,
                        "{:?} {:?} {} {}",
                        w.vector_area,
                        w.centre,
                        b,
                        c
                    );
                    partial |= (w.centre[2] - offset as f64) > c;
                    bc.walls.insert(
                        id,
                        WallLoad {
                            pressure: 2.,
                            ..Default::default()
                        },
                    );
                }
            }
            assert!(partial);
            for parent in 0..2 {
                bc.supports
                    .insert(Surface::Cap((parent, false)), [None, None, Some(0.)]);
            }
            bc.body_force[2] = -0.1;
            let field = prep.solve(70000., 0.3, &bc)?;
            let mut force = [0., 0., -0.3 * a * b * c];
            force[x] = -4. * b * c;
            for d in 0..3 {
                assert!((field.applied()[d] - force[d]).abs() < 1e-8);
                assert!(
                    (field.reactions().iter().map(|(_, r)| r[d]).sum::<f64>() + force[d]).abs()
                        < 1e-8
                );
            }
            assert_eq!(before, v.body.to_json());
        }
    }
    Ok(())
}

#[test]
fn imposed_wall_motion_and_rigid_mode_refusal() -> Result<()> {
    use host::Surface;
    let mut body = stepped([2, 3, 1], false, 0);
    label_caps(&mut body)?;
    let v = host::Volumes {
        body,
        displaced: 0,
        profile_bound_mm: None,
    };
    let prep = || v.prepare_surfaces(10., BTreeSet::new(), false);
    let mut bc = host::Conditions::default();
    let m = prep()?;
    for (id, w) in m.measures().walls.iter().enumerate() {
        let y = if w.vector_area[1] > 0. { 3. } else { 0. };
        if w.vector_area[1].abs() > w.area / 2. {
            bc.supports
                .insert(Surface::Wall(id), [None, Some(0.001 * y), None]);
        }
    }
    assert!(m.solve(1000., 0., &bc).is_err());
    for (id, w) in prep()?.measures().walls.iter().enumerate() {
        if w.vector_area[0] < -w.area / 2. {
            bc.supports
                .insert(Surface::Wall(id), [Some(0.), None, None]);
        }
    }
    bc.supports
        .insert(Surface::Cap((0, false)), [None, None, Some(0.)]);
    let f = prep()?.solve(1000., 0., &bc)?;
    let (u, s) = f.at([1., 1., 1.], 1e-8).unwrap();
    assert!((u[1] - 0.001).abs() < 1e-9 && (s[1] - 1.).abs() < 1e-8);
    assert!((f.strain_energy() - 0.009).abs() < 1e-10);
    bc.supports.insert(Surface::Wall(usize::MAX), [Some(0.); 3]);
    assert!(prep()?.solve(1000., 0., &bc).is_err());
    Ok(())
}

#[test]
fn edge_targets_preserve_clock_and_select_inside_level() -> Result<()> {
    let mut seed = 397u32;
    for _ in 0..50 {
        let size = [(); 3].map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (scale, turn, offset) in [(1, false, 0), (2, true, -11)] {
            let body = stepped(size.map(|d| d * scale), turn, offset);
            let cells = plan(&body, 3, f64::MAX)?;
            let tr = traces::Traces::build(&body, &cells, 3)?;
            let targets = edge_targets::Targets {
                caps: BTreeSet::new(),
                walls: vec![],
                reentrant: true,
            };
            let grading = targets.classify(&cells, &tr)?;
            assert_eq!(
                grading.levels,
                BTreeSet::from([int(offset + size[2] * scale)])
            );
            assert_eq!(grading.roots.len(), 1);
            assert!(grading.corners.is_empty());
            let k = grading.height(&[int(offset), int(offset + size[2] * scale)], 1);
            assert!(k.spans() > 1);
            for i in 0..=k.spans() {
                assert_eq!(k.at(i), 1. - k.reversed().at(k.spans() - i));
            }
        }
    }
    Ok(())
}

#[test]
fn grade_wall_ends_and_refuse_missing_restraint() -> Result<()> {
    let mut body = stepped([2, 4, 3], false, 0);
    label_caps(&mut body)?;
    let before = body.to_json();
    let v = host::Volumes {
        body,
        displaced: 0,
        profile_bound_mm: None,
    };
    let prepare = || v.prepare_surfaces(12., BTreeSet::new(), false);
    let p = prepare()?;
    let n = p.measures().walls.len();
    let volume = p.measures().volume;
    let graded = v.refine_edges(p, &BTreeSet::from([host::Surface::Wall(0)]), false)?;
    assert!((graded.measures().volume - volume).abs() < 1e-10);
    assert_eq!(graded.measures().walls.len(), n);
    assert!(v
        .refine_edges(prepare()?, &BTreeSet::from([host::Surface::Wall(n)]), false)
        .is_err());
    assert!(v
        .refine_edges(
            prepare()?,
            &BTreeSet::from([host::Surface::Cap((usize::MAX, false))]),
            false
        )
        .is_err());
    assert_eq!(v.body.to_json(), before);
    Ok(())
}

#[test]
fn wall_cuts_align_traces_without_splitting_a_parent() -> Result<()> {
    let mut seed = 917u32;
    for n in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let mut b = stepped([2, 4, 3].map(|x| x * (1 + n % 3)), n % 2 == 1, n - 21);
        label_caps(&mut b)?;
        let i = b
            .boundary_regions
            .iter()
            .position(|w| w.region.axis == 0 && !w.region.upper)
            .unwrap();
        let mut v = host::Volumes {
            body: b,
            displaced: 0,
            profile_bound_mm: None,
        };
        let t = ratio(i128::from(seed % 89 + 4), 97);
        let before = v.body().parents.len();
        v = v.with_wall_cuts(BTreeMap::from([(i, vec![t, t])]))?;
        assert_eq!(v.body().parents.len(), before);
        let cells = plan(v.body(), 3, f64::MAX)?;
        let tr = traces::Traces::build(v.body(), &cells, 3)?;
        assert_eq!(tr.edges[0].len(), 2);
        assert_eq!(tr.edges[0][0].ids[3], tr.edges[0][1].ids[0]);
        if n == 0 {
            let p = v.prepare_surfaces(12., BTreeSet::new(), false)?;
            assert!(p.measures().walls.iter().all(|w| w.aligned));
        }
        assert!(v
            .with_wall_cuts(BTreeMap::from([(i, vec![ratio(1, 1)])]))
            .is_err());
    }
    Ok(())
}
