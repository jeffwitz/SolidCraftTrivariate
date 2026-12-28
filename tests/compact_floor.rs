//! Sharp geometry comes from the public SolidCraft route, not a stored net.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    json::{parse, Json},
    nurbs_body::WideNurbsBody,
    section_patches::{columns::placed_cells_wide, floor_round::round_floor},
};
const SOURCE: &str =
    include_str!("regressions/closed_arc_columns/cases/blind_obround_slot.export.json");
const FLOOR: &str = "composite/feature-2,feature-3,feature-4/end";

fn source(variant: Option<i32>) -> WideNurbsBody {
    let mut recipe = parse(SOURCE).unwrap();
    if let Some(i) = variant {
        let Json::Object(ref mut all) = recipe else {
            panic!()
        };
        let Json::Object(script) = all.get_mut("script").unwrap() else {
            panic!()
        };
        let Json::Array(rows) = script.get_mut("commands").unwrap() else {
            panic!()
        };
        for (j, row) in rows.iter_mut().enumerate() {
            let Json::Object(row) = row else { panic!() };
            let Json::Object(params) = row.get_mut("params").unwrap() else {
                panic!()
            };
            let Json::Object(f) = params.get_mut("feature").unwrap() else {
                panic!()
            };
            match j {
                0 => {
                    f.insert("width".into(), Json::String((48 + i % 6).to_string()));
                    f.insert("length".into(), Json::String((78 + i).to_string()));
                }
                1 => {
                    f.insert("length".into(), Json::String((26 + i).to_string()));
                }
                3 => {
                    let Json::Array(base) = f.get_mut("base").unwrap() else {
                        panic!()
                    };
                    base[0] = Json::Number((46 + i).to_string());
                }
                _ => {}
            }
        }
    }
    let (a, t) = placed_cells_wide(&recipe, None).unwrap();
    assert!(t.is_empty());
    a.body
}
fn rat(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn mean([a, b]: [Ratio; 2]) -> Ratio {
    rat(
        a.numerator() * b.denominator() + b.numerator() * a.denominator(),
        2 * a.denominator() * b.denominator(),
    )
}

fn check(
    sharp: &WideNurbsBody,
    end: f64,
    amount: i128,
    scale: i128,
    axis: usize,
    shift: [i128; 3],
    direction: i128,
) {
    let mut input = sharp.clone();
    for p in &mut input.parents {
        for h in &mut p.controls {
            for i in 0..3 {
                h[i] = scale * h[i] * if i == 0 { 1 } else { direction } + shift[i] * h[3];
            }
            h[..3].rotate_left(axis);
        }
    }
    let r = rat(amount * scale, 10);
    let radius = amount as f64 / 10.;
    let out = round_floor(&input, FLOOR, "round", r).unwrap();
    assert_eq!(out.interfaces, input.interfaces);
    assert_eq!(out.parents.len(), input.parents.len());
    assert_eq!(
        input
            .parents
            .iter()
            .zip(&out.parents)
            .filter(|(a, b)| a == b)
            .count(),
        10
    );
    assert!(input
        .parents
        .iter()
        .zip(&out.parents)
        .all(|(a, b)| a.id == b.id));
    let mut sides = [false; 2];
    let mut straight = false;
    let mut curved = false;
    // Independent rolling profile about the spine segment, in the unposed frame.
    for f in &out.boundary_regions {
        if f.feature != "feature/round/floor-round" {
            continue;
        }
        let a = &f.region;
        let p = out.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        let [u, v] = a.domain.map(mean);
        let xyz = if a.axis == 2 {
            sides[0] = true;
            [u, v, Ratio::one()]
        } else {
            sides[1] = true;
            [u, Ratio::one(), v]
        };
        let mut point = p.evaluate(xyz).unwrap().point.map(|x| x.to_f64().unwrap());
        point.rotate_right(axis);
        let [x, y, z] = std::array::from_fn(|k| {
            (point[k] - shift[k] as f64) / (scale * if k == 0 { 1 } else { direction }) as f64
        });
        let t = x.clamp(20., end);
        straight |= x == t;
        curved |= x != t;
        let rho = (x - t).hypot(y - 25.);
        assert!(((rho - 5. + radius).hypot(z - 4. - radius) - radius).abs() < 1e-10);
        assert!(rho > 5. - radius && rho < 5. && z > 4. && z < 4. + radius);
    }
    assert!(straight && curved && sides == [true, true]);
}

#[test]
fn public_slot_and_atomic_refusals() {
    let body = source(None);
    check(&body, 50., 10, 1, 0, [0; 3], 1);
    check(&body, 50., 10, 3, 1, [7, -21, 56], -1);
    let before = body.to_json();
    for (floor, operation, r) in [
        (FLOOR, "round", 0),
        (FLOOR, "round", -1),
        (FLOOR, "round", 5),
        (FLOOR, "round", 6),
        ("absent", "round", 1),
        (FLOOR, "feature-3", 1),
    ] {
        assert!(round_floor(&body, floor, operation, rat(r, 1)).is_err());
        assert_eq!(body.to_json(), before);
    }
    let edited = round_floor(&body, FLOOR, "round", rat(1, 1)).unwrap();
    assert!(round_floor(&edited, FLOOR, "again", rat(1, 1)).is_err());
    let saved = edited.to_json();
    let replay = WideNurbsBody::from_json(&saved).unwrap();
    assert_eq!(replay.to_json(), saved);
    assert_eq!(replay.validate_structure().unwrap().spans, 48);
    assert_eq!(replay.interfaces.len(), 54);
    assert!(replay
        .export_step_wide()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}

#[test]
fn generated_rounds() {
    let mut seed = 20261227u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    for i in 0..10 {
        let sharp = source(Some(i));
        for j in 0..5 {
            let shift = std::array::from_fn(|_| next() % 501 - 250);
            check(
                &sharp,
                (46 + i) as f64,
                6 + j,
                1 + next() % 6,
                (next() % 3) as usize,
                shift,
                if next() % 2 == 0 { 1 } else { -1 },
            );
        }
    }
}
fn built(history: &str) -> WideNurbsBody {
    placed_cells_wide(&parse(history).unwrap(), None)
        .unwrap()
        .0
        .body
}

fn verify_pose(sharp: &WideNurbsBody, floor: &str, radius: Ratio, result: &WideNurbsBody) {
    // A coordinate permutation, translation and scaling also exercise
    // independence from storage order and from the seed operation name.
    let mut posed = sharp.clone();
    let transform = |[x, y, z, w]: [i128; 4]| [2 * z + 31 * w, 2 * x - 5 * w, 2 * y + 7 * w, w];
    for p in &mut posed.parents {
        for h in &mut p.controls {
            *h = transform(*h);
        }
    }
    posed.parents.reverse();
    posed.interfaces.reverse();
    let alt = round_floor(
        &posed,
        floor,
        "finish-alternate",
        rat(2 * radius.numerator(), radius.denominator()),
    )
    .unwrap();
    for (a, b) in result.parents.iter().zip(alt.parents.iter().rev()) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.knots, b.knots);
        for (&u, v) in a.controls.iter().zip(&b.controls) {
            let t = transform(u);
            for i in 0..3 {
                assert_eq!(t[i] * v[3], v[i] * t[3]);
            }
        }
    }
}

fn verify_loop(
    sharp: &WideNurbsBody,
    floor: &str,
    radius: Ratio,
    bounds: [f64; 4],
    rho: f64,
    z: f64,
) {
    // Euclidean distance to the spine rectangle, including a point spine.
    let [l, r, b, t] = bounds;
    let input = sharp.to_json();
    let result = round_floor(sharp, floor, "finish", radius).unwrap();
    assert_eq!(input, sharp.to_json());
    assert_eq!(result.interfaces, sharp.interfaces);
    assert_eq!(result.parents.len(), sharp.parents.len());
    verify_pose(sharp, floor, radius, &result);
    let mut count = 0;
    let radius = radius.numerator() as f64 / radius.denominator() as f64;
    for face in &result.boundary_regions {
        if face.feature != "feature/finish/floor-round" {
            continue;
        }
        let a = &face.region;
        let p = result.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        let mut u = [rat(i128::from(a.upper), 1); 3];
        let mut local = a.domain.map(mean).into_iter();
        for (i, v) in u.iter_mut().enumerate() {
            if i != a.axis {
                *v = local.next().unwrap();
            }
        }
        let [x, y, h] = p.evaluate(u).unwrap().point.map(|x| x.to_f64().unwrap());
        let d = (x - x.clamp(l, r)).hypot(y - y.clamp(b, t));
        assert!(((d - rho + radius).hypot(h - z - radius) - radius).abs() < 1e-10);
        assert!(h > z && h < z + radius && d < rho && d > rho - radius);
        count += 1;
    }
    assert!(count > 0);
}

#[test]
fn public_closed_floor_strips() {
    let floor = "composite/feature-2,feature-3,feature-4,feature-5,feature-6,feature-7/end";
    let p = built(include_str!(
        "regressions/closed_arc_columns/cases/rounded_pocket_blind.export.json"
    ));
    for radius in [rat(1, 2), rat(1, 1), rat(2, 1)] {
        verify_loop(&p, floor, radius, [24., 56., 15., 35.], 4., 4.);
    }
    let narrow = built(include_str!(
        "regressions/closed_arc_columns/cases/rounded_pocket_blind_r2.export.json"
    ));
    verify_loop(&narrow, floor, rat(1, 1), [22., 58., 13., 37.], 2., 4.);
    let sharp = built(include_str!(
        "regressions/closed_arc_columns/cases/pocket_one_rounded_corner.export.json"
    ));
    let before = sharp.to_json();
    let face = sharp
        .boundary_regions
        .iter()
        .find(|f| f.region.axis == 2 && f.region.upper && f.feature != "end")
        .unwrap();
    use solidcraft_trivariate::section_patches::{certify_regular_spans, certify_vertex_spans};
    let out = round_floor(&sharp, &face.feature, "finish", rat(1, 1)).unwrap();
    verify_pose(&sharp, &face.feature, rat(1, 1), &out);
    assert_eq!(out.interfaces, sharp.interfaces);
    assert_eq!(out.parents.len(), sharp.parents.len());
    assert_eq!(certify_vertex_spans(&out).unwrap().len(), 1);
    assert!(certify_regular_spans(&out).is_err());
    assert!(round_floor(&sharp, &face.feature, "finish", rat(5, 1)).is_err());
    assert_eq!(before, sharp.to_json());
}

#[test]
fn public_annular_floors() {
    let b = built(include_str!(
        "regressions/closed_arc_columns/cases/counterbored_plate.export.json"
    ));
    for (id, x, y) in [(3, 10., 10.), (5, 10., 40.), (7, 70., 10.), (9, 70., 40.)] {
        verify_loop(
            &b,
            &format!("feature/feature-{id}/loop-0/lower"),
            rat(1, 1),
            [x, x, y, y],
            5.,
            5.,
        );
    }
}

#[test]
fn public_floor_history_uses_named_owners() {
    use solidcraft_trivariate::section_patches::floor_history::FloorRound;
    let source = source(None);
    let doc = r#"{"script":{"commands":[{"command":"timeline.add","params":{"feature":{"id":83,"type":"fillet","turn":"auto","overflow":"keep_edges","suppressed":false,"edge_names":["F2:-y|F2:-z"],"radius":"1.0 mm"}}}]},"steps":1}"#;
    let input = parse(doc).unwrap();
    let (prev, edit) = FloorRound::split(&input).unwrap().unwrap();
    assert_eq!(prev.field("steps").unwrap().number::<usize>(), Ok(0));
    assert_eq!(
        edit.apply(&source).unwrap().to_json(),
        round_floor(&source, FLOOR, "feature-83", rat(1, 1))
            .unwrap()
            .to_json()
    );
    assert_eq!(input, parse(doc).unwrap());
    let mut ambiguous = source.clone();
    ambiguous
        .boundary_regions
        .iter_mut()
        .find(|f| f.feature == FLOOR)
        .unwrap()
        .feature = "second".into();
    assert!(edit.apply(&ambiguous).is_err());
    let unknown = parse(&doc.replace("F2:", "F29:")).unwrap();
    assert!(FloorRound::split(&unknown)
        .unwrap()
        .unwrap()
        .1
        .apply(&source)
        .is_err());
    assert!(FloorRound::split(&parse(&doc.replace("1.0 mm", "1 in")).unwrap()).is_err());
}

const RECT: &str = include_str!("regressions/rectangular_floor.export.json");
#[test]
fn public_four_sides_one_cap() {
    let b = built(RECT);
    let floor = "feature/feature-2/loop-0/lower";
    let out = round_floor(&b, floor, "finish", rat(1, 1)).unwrap();
    verify_pose(&b, floor, rat(1, 1), &out);
    assert_eq!(out.parents.len(), b.parents.len());
    assert_eq!(out.interfaces, b.interfaces);
    solidcraft_trivariate::section_patches::certify_regular_spans(&out).unwrap();
    let mut sides = 0;
    for face in &out.boundary_regions {
        if face.feature != "feature/finish/floor-round" {
            continue;
        }
        sides += 1;
        let a = &face.region;
        let p = out.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        for t in [rat(0, 1), rat(1, 3), rat(1, 1)] {
            let mut u = [rat(i128::from(a.upper), 1); 3];
            u[1 - a.axis] = t;
            u[2] = mean(a.domain[1]);
            let [x, y, z] = p.evaluate(u).unwrap().point.map(|x| x.to_f64().unwrap());
            let d = (x - 20.).min(60. - x).min(y - 15.).min(35. - y);
            assert!(d > 0. && d < 1. && z > 4. && z < 5.);
            assert!(((d - 1.).hypot(z - 5.) - 1.).abs() < 1e-10);
        }
    }
    assert_eq!(sides, 4);
}

// Vary the aspect ratio and independent radius without changing the wall graph.
#[test]
fn generated_junctions() {
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    let template = built(RECT);
    for _ in 0..50 {
        let mut b = template.clone();
        let k = [1 + next() % 6, 1 + next() % 5, 1 + next() % 3];
        let offset: [i128; 3] = std::array::from_fn(|_| next() % 501 - 250);
        let shift = (next() % 3) as usize;
        for p in &mut b.parents {
            for h in &mut p.controls {
                let old = *h;
                for i in 0..3 {
                    h[(i + shift) % 3] = k[i] * old[i] + offset[i] * old[3];
                }
            }
        }
        let r = rat(1 + next() % 7, 2);
        let out = round_floor(&b, "feature/feature-2/loop-0/lower", "finish", r).unwrap();
        assert_eq!(b.interfaces, out.interfaces);
        solidcraft_trivariate::section_patches::certify_regular_spans(&out).unwrap();
    }
}
