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
