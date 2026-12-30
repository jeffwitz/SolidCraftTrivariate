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
    // The host can re-express an existing dimension in inches. A full
    // inch must not accidentally be applied as one millimetre.
    let with_size = |value| FloorRound::split(&parse(&doc.replace("1.0 mm", value)).unwrap());
    assert_eq!(
        with_size("0.04 in")
            .unwrap()
            .unwrap()
            .1
            .apply(&source)
            .unwrap()
            .to_json(),
        round_floor(&source, FLOOR, "feature-83", rat(127, 125))
            .unwrap()
            .to_json()
    );
    assert!(with_size("1 in")
        .unwrap()
        .unwrap()
        .1
        .apply(&source)
        .is_err());
    for bad in ["1 inch²", "1 rad", "1 in mm", "1e mm", "0.5 + 0.5 mm"] {
        assert!(with_size(bad).is_err());
    }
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

fn suffix(
    commands: &[String],
) -> solidcraft_trivariate::section_patches::floor_history::FloorRound {
    use solidcraft_trivariate::section_patches::floor_history::FloorRound;
    let input = parse(&format!(
        r#"{{"script":{{"commands":[{}]}},"steps":{}}}"#,
        commands.join(","),
        commands.len()
    ))
    .unwrap();
    let (prev, edits) = FloorRound::split(&input).unwrap().unwrap();
    assert_eq!(prev.field("steps").unwrap().number::<usize>(), Ok(0));
    edits
}
fn op(id: u32, bevel: bool, size: &str, picks: &[(&str, [i32; 3])]) -> String {
    let (kind, key) = if bevel {
        ("chamfer", "distance")
    } else {
        ("fillet", "radius")
    };
    let names = picks
        .iter()
        .map(|(n, _)| format!("{n:?}"))
        .collect::<Vec<_>>()
        .join(",");
    let at = picks.iter().map(|(_, x)| *x).collect::<Vec<_>>();
    format!(
        r#"{{"command":"timeline.add","params":{{"feature":{{"type":"{kind}","id":{id},"suppressed":false,"turn":"auto","overflow":"keep_edges","edge_names":[{names}],"edges":{at:?},"{key}":"{size} mm"}}}}}}"#
    )
}

#[test]
fn public_ordered_finishes() {
    let original = built(RECT);
    let doc = original.to_json();
    let left = ("F2:-x|F2:-z", [20, 25, 4]);
    let right = ("F2:+x|F2:-z", [60, 25, 4]);
    let back = ("F2:+y|F2:-z", [40, 35, 4]);
    let first = op(3, false, "1", &[left]);
    for (a, b) in [(false, true), (true, false), (true, true), (false, false)] {
        let commands = [op(3, a, "1", &[left]), op(4, b, "0.5", &[right])];
        let out = suffix(&commands).apply(&original).unwrap();
        assert_eq!(out.interfaces, original.interfaces);
        assert_eq!(
            out.boundary_regions.len(),
            original.boundary_regions.len() + 2
        );
        // Check the meridian of each operation in physical coordinates.
        for f in &out.boundary_regions[original.boundary_regions.len()..] {
            let r = &f.region;
            let p = out.parents.iter().find(|p| p.id == r.parent_id).unwrap();
            let mut u = [rat(i128::from(r.upper), 1); 3];
            u[1 - r.axis] = mean(r.domain[0]);
            u[2] = mean(r.domain[1]);
            let [x, _, z] = p.evaluate(u).unwrap().point.map(|x| x.to_f64().unwrap());
            let (d, s, bevel, id) = if x < 40. {
                (x - 20., 1., a, "feature-3")
            } else {
                (60. - x, 0.5, b, "feature-4")
            };
            assert_eq!(f.lineage.field("operation_id").unwrap().text().unwrap(), id);
            let h = z - 4.;
            assert!(d > 0. && d < s && h > 0. && h < s);
            let residual = if bevel {
                d + h - s
            } else {
                (d - s).hypot(h - s) - s
            };
            assert!(residual.abs() < 1e-10);
        }
    }
    let mut posed = original.clone();
    for p in &mut posed.parents {
        for h in &mut p.controls {
            let [x, y, z, w] = *h;
            *h = [2 * z + 31 * w, 2 * x - 5 * w, 2 * y + 7 * w, w];
        }
    }
    let transformed = suffix(&[
        op(34, false, "2", &[("F2:-y|F2:-x", [39, 35, 57])]),
        op(35, true, "1", &[("F2:+y|F2:-x", [39, 115, 57])]),
    ])
    .apply(&posed)
    .unwrap();
    assert_eq!(transformed.interfaces, original.interfaces);
    let joint = suffix(&[op(3, false, "1", &[left, back])])
        .apply(&original)
        .unwrap();
    assert_eq!(
        joint.boundary_regions.len(),
        original.boundary_regions.len() + 2
    );
    for pick in [
        left,
        back,
        ("F2:-x|F2:-z", [60, 25, 4]),
        ("F2:+x|F2:-z", [60, 25, 5]),
        ("F2:+x|F2:+z", [60, 25, 4]),
    ] {
        assert!(suffix(&[first.clone(), op(4, true, "1", &[pick])])
            .apply(&original)
            .is_err());
    }
    assert_eq!(doc, original.to_json());
}
#[test]
fn public_separate_annular_edits() {
    let body = built(include_str!(
        "regressions/closed_arc_columns/cases/counterbored_plate.export.json"
    ));
    let out = suffix(&[
        op(10, false, "1", &[("F3:bottom|F3:side", [15, 10, 5])]),
        op(11, true, "1", &[("F5:bottom|F5:side", [15, 40, 5])]),
    ])
    .apply(&body)
    .unwrap();
    assert_eq!(body.interfaces, out.interfaces);
    assert_eq!(body.parents.len(), out.parents.len());
    for operation in ["feature-10", "feature-11"] {
        assert!(out.boundary_regions.iter().any(|w| w
            .lineage
            .field("operation_id")
            .and_then(Json::text)
            == Ok(operation)));
    }
}

// The second edge stops against an earlier plane. Independent equations
// in the original coordinates also cover the shared part of each face.
fn check_bevel_pair(
    b: &WideNurbsBody,
    scale: i32,
    axis: usize,
    offset: [i32; 3],
    a: i32,
    d: i32,
    bevel: bool,
) {
    let pose = |p: [i32; 3]| {
        let mut x = offset;
        for i in 0..3 {
            x[(i + axis) % 3] += scale * p[i];
        }
        x
    };
    let mut body = b.clone();
    for p in &mut body.parents {
        for h in &mut p.controls {
            let g = *h;
            for i in 0..3 {
                let j = (i + axis) % 3;
                h[j] = i128::from(scale) * g[i] + i128::from(offset[j]) * g[3];
            }
        }
    }
    body.parents.reverse();
    body.boundary_regions.reverse();
    let names = ["x", "y", "z"];
    let left = format!("F2:-{}|F2:-{}", names[axis], names[(axis + 2) % 3]);
    let back = format!(
        "F2:+{}|F2:-{}",
        names[(axis + 1) % 3],
        names[(axis + 2) % 3]
    );
    let out = suffix(&[
        op(
            7,
            true,
            &(a * scale).to_string(),
            &[(&left, pose([20, 25, 4]))],
        ),
        op(
            12,
            bevel,
            &(d * scale).to_string(),
            &[(&back, pose([40, 35, 4]))],
        ),
    ])
    .apply(&body)
    .unwrap();
    assert_eq!(out.interfaces, b.interfaces);
    assert_eq!(out.parents.len(), b.parents.len());
    let mut seen = [false; 2];
    for f in &out.boundary_regions {
        let first = match f.lineage.field("operation_id").and_then(Json::text) {
            Ok("feature-7") => true,
            Ok("feature-12") => false,
            _ => continue,
        };
        seen[usize::from(first)] = true;
        let r = &f.region;
        let p = out.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        for t in [rat(0, 1), rat(2, 5), rat(1, 1)] {
            for z in [r.domain[1][0], mean(r.domain[1]), r.domain[1][1]] {
                let mut u = [rat(i128::from(r.upper), 1); 3];
                u[1 - r.axis] = t;
                u[2] = z;
                let x = p.evaluate(u).unwrap().point;
                let [x, y, z]: [f64; 3] = std::array::from_fn(|i| {
                    let j = (i + axis) % 3;
                    (x[j].to_f64().unwrap() - f64::from(offset[j])) / f64::from(scale)
                });
                let (h, u, v) = (z - 4., x - 20., 35. - y);
                let error = if first {
                    h + u - f64::from(a)
                } else if bevel {
                    h + v - f64::from(d)
                } else {
                    let rad = f64::from(d);
                    (h - rad).hypot(v - rad) - rad
                };
                assert!(error.abs() < 1e-10);
                assert!(u + h >= f64::from(a) - 1e-10);
            }
        }
    }
    assert!(seen.into_iter().all(|v| v));
}

#[test]
fn public_ordered_bevel_corners() {
    let b = built(RECT);
    for (a, d, bevel) in [(1, 1, true), (2, 1, true), (2, 1, false)] {
        check_bevel_pair(&b, 1, 0, [0; 3], a, d, bevel);
        check_bevel_pair(&b, 2, 1, [3, -5, 9], a, d, bevel);
    }
    let before = b.to_json();
    for (first, size, x) in [(false, "3", 40), (true, "3", 40), (true, "1", 21)] {
        let pair = [
            op(7, first, "2", &[("F2:-x|F2:-z", [20, 25, 4])]),
            op(12, first, size, &[("F2:+y|F2:-z", [x, 35, 4])]),
        ];
        assert!(suffix(&pair).apply(&b).is_err());
    }
    assert_eq!(before, b.to_json());
}
#[test]
fn generated_ordered_bevel_corners() {
    let b = built(RECT);
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as u32
    };
    for _ in 0..50 {
        let a = 1 + (next() % 4) as i32;
        let d = 1 + (next() % a as u32) as i32;
        check_bevel_pair(
            &b,
            1 + (next() % 5) as i32,
            (next() % 3) as usize,
            std::array::from_fn(|_| (next() % 201) as i32 - 100),
            a,
            d,
            next() % 2 == 0,
        );
    }
}

use solidcraft_trivariate::section_patches::floor_round::{round_floor_varying, FloorRadius};

fn slope() -> FloorRadius {
    FloorRadius {
        origin: [rat(35, 1), rat(25, 1), rat(4, 1)],
        radius: rat(1, 1),
        gradient: [rat(1, 40), rat(0, 1), rat(0, 1)],
    }
}

// Recover the original contact by radial projection onto the sharp outline.
// No parameter correspondence to a particular parent is assumed.
fn varying_loop(
    body: &WideNurbsBody,
    floor: &str,
    bounds: [f64; 4],
    rho: f64,
    law: FloorRadius,
    axis: usize,
    scale: i128,
    delta: [i128; 3],
) {
    let mut input = body.clone();
    let mut posed = law;
    for i in 0..3 {
        let r = law.origin[i];
        posed.origin[(i + axis) % 3] = rat(
            r.numerator() * scale + delta[i] * r.denominator(),
            r.denominator(),
        );
        posed.gradient[(i + axis) % 3] = law.gradient[i];
    }
    posed.radius = rat(law.radius.numerator() * scale, law.radius.denominator());
    for p in &mut input.parents {
        for h in &mut p.controls {
            let g = *h;
            for i in 0..3 {
                h[(i + axis) % 3] = scale * g[i] + delta[i] * g[3];
            }
        }
    }
    input.parents.reverse();
    let out = round_floor_varying(&input, floor, "vary", posed).unwrap();
    assert_eq!(out.interfaces, input.interfaces);
    assert!(out
        .parents
        .iter()
        .map(|p| &p.id)
        .eq(input.parents.iter().map(|p| &p.id)));
    let [l, r, b, t] = bounds;
    let scalar = |q: Ratio| q.numerator() as f64 / q.denominator() as f64;
    let [cx, cy, z] = law.origin.map(scalar);
    let [dx, dy, _] = law.gradient.map(scalar);
    let mut seen = [false; 2];
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    for f in &out.boundary_regions {
        if f.feature != "feature/vary/floor-round" {
            continue;
        }
        let a = &f.region;
        seen[usize::from(a.axis == 2)] = true;
        let p = out.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        for i in 0..5 {
            let mut u = [rat(i128::from(a.upper), 1); 3];
            let mut domains = a.domain.into_iter();
            for (j, v) in u.iter_mut().enumerate() {
                if j == a.axis {
                    continue;
                }
                let [lo, hi] = domains.next().unwrap();
                *v = match i {
                    0 => lo,
                    1 => hi,
                    2 => mean([lo, hi]),
                    3 => mean([lo, mean([lo, hi])]),
                    _ => mean([hi, mean([lo, hi])]),
                };
            }
            let point = p.evaluate(u).unwrap().point;
            let [x, y, h]: [f64; 3] = std::array::from_fn(|k| {
                (point[(k + axis) % 3].to_f64().unwrap() - delta[k] as f64) / scale as f64
            });
            let (a, b) = (x.clamp(l, r), y.clamp(b, t));
            let d = (x - a).hypot(y - b);
            let radius = scalar(law.radius)
                + dx * (a + (x - a) * rho / d - cx)
                + dy * (b + (y - b) * rho / d - cy);
            range = [range[0].min(radius), range[1].max(radius)];
            assert!(((d - rho + radius).hypot(h - z - radius) - radius).abs() < 1e-10);
            assert!(
                d <= rho + 1e-10
                    && d >= rho - radius - 1e-10
                    && h >= z - 1e-10
                    && h <= z + radius + 1e-10
            );
        }
    }
    assert!(seen == [true, true] && range[0] < range[1]);
}
#[test]
fn public_swept_radius() {
    let b = source(None);
    let law = slope();
    let before = b.to_json();
    for (axis, scale, shift) in [(0, 1, [0; 3]), (2, 3, [75, 3, -7])] {
        varying_loop(&b, FLOOR, [20., 50., 25., 25.], 5., law, axis, scale, shift);
    }
    let pocket = built(include_str!(
        "regressions/closed_arc_columns/cases/rounded_pocket_blind.export.json"
    ));
    let oblique = FloorRadius {
        origin: [rat(40, 1), rat(25, 1), rat(4, 1)],
        gradient: [rat(1, 50), rat(1, 100), rat(0, 1)],
        ..law
    };
    for (axis, scale, shift) in [(0, 1, [0; 3]), (1, 2, [7, -15, 2])] {
        varying_loop(
            &pocket,
            "composite/feature-2,feature-3,feature-4,feature-5,feature-6,feature-7/end",
            [24., 56., 15., 35.],
            4.,
            oblique,
            axis,
            scale,
            shift,
        );
    }
    let flat = FloorRadius {
        gradient: [rat(0, 1); 3],
        ..law
    };
    assert_eq!(
        round_floor_varying(&b, FLOOR, "vary", flat)
            .unwrap()
            .to_json(),
        round_floor(&b, FLOOR, "vary", law.radius)
            .unwrap()
            .to_json()
    );
    for gradient in [
        [rat(1, 20), rat(0, 1), rat(0, 1)],
        [rat(0, 1), rat(0, 1), rat(1, 50)],
    ] {
        assert!(round_floor_varying(&b, FLOOR, "vary", FloorRadius { gradient, ..law }).is_err());
    }
    assert!(round_floor_varying(
        &b,
        FLOOR,
        "vary",
        FloorRadius {
            radius: rat(19, 4),
            ..law
        }
    )
    .is_err());
    assert!(round_floor_varying(&b, FLOOR, "feature-1", law).is_err());
    assert_eq!(before, b.to_json());
}
#[test]
fn generated_swept_radius() {
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i32 & 0x7fff
    };
    for _ in 0..50 {
        let i = next() % 10;
        let law = FloorRadius {
            gradient: [rat(1, (50 + next() % 50).into()), rat(-1, 80), rat(0, 1)],
            ..slope()
        };
        varying_loop(
            &source(Some(i)),
            FLOOR,
            [20., f64::from(46 + i), 25., 25.],
            5.,
            law,
            (next() % 3) as usize,
            (1 + next() % 3).into(),
            std::array::from_fn(|_| i128::from(next() % 201 - 100)),
        );
    }
}

#[path = "compact_floor/rational.rs"]
mod rational;

#[path = "compact_floor/rolling.rs"]
mod rolling;

#[path = "compact_floor/eased.rs"]
mod eased;

#[path = "compact_floor/bounded.rs"]
mod bounded;

#[path = "compact_floor/pose.rs"]
mod pose;

#[test]
fn public_named_edge_context() {
    use solidcraft_trivariate::section_patches::floor_history::FloorRound;
    let base = parse(RECT).unwrap();
    let commands = base
        .field("script")
        .unwrap()
        .field("commands")
        .unwrap()
        .items()
        .unwrap();
    let finish = |count: usize, ops: &[String]| {
        let mut rows: Vec<_> = commands[..count].iter().map(Json::to_string).collect();
        rows.extend_from_slice(ops);
        let history = parse(&format!(
            r#"{{"omitted":[],"script":{{"commands":[{}]}},"steps":{}}}"#,
            rows.join(","),
            rows.len()
        ))
        .unwrap();
        let (prefix, edit) = FloorRound::split(&history).unwrap().unwrap();
        let original = placed_cells_wide(&prefix, None).unwrap().0.body;
        let snapshot = original.to_json();
        let out = edit.apply(&original);
        assert_eq!(original.to_json(), snapshot);
        out
    };
    let top = finish(1, &[op(7, false, "1", &[("F1:+z|F1:-y", [40, 0, 10])])]).unwrap();
    top.validate_interface_orientation().unwrap();
    let picks = [
        ("F2:-x|F2:-y", [20, 15, 7]),
        ("F2:+x|F2:-y", [60, 15, 7]),
        ("F2:-x|F2:+y", [20, 35, 7]),
        ("F2:+x|F2:+y", [60, 35, 7]),
    ];
    let uprights = op(11, false, "4", &picks);
    let pocket = finish(2, std::slice::from_ref(&uprights)).unwrap();
    let floor = finish(
        2,
        &[
            uprights,
            op(12, false, "1", &[("F2:-z|F2:-y", [40, 15, 4])]),
        ],
    )
    .unwrap();
    assert_eq!(floor.parents.len(), pocket.parents.len());
    for id in ["feature-11", "feature-12"] {
        assert!(floor.boundary_regions.iter().any(|w| w
            .lineage
            .field("operation_id")
            .and_then(Json::text)
            == Ok(id)));
    }
    for p in [
        ("F2:+x|F2:-y", [20, 15, 7]),
        ("F2:-x|F2:-y", [20, 15, 3]),
        ("F1:-x|F1:-y", [20, 15, 7]),
    ] {
        assert!(finish(2, &[op(7, false, "4", &[p])]).is_err());
    }
}

#[test]
fn public_connected_caps() {
    use solidcraft_trivariate::section_patches::floor_history::FloorRound;
    for (s, name, stale) in [
        (
            include_str!("regressions/bossage_R1.export.json"),
            "F1:+z|F2:side",
            "F1:-z|F2:side",
        ),
        (
            include_str!("regressions/poche_L_R1.export.json"),
            "F2:-x|F2:-z",
            "F2:+x|F2:-z",
        ),
        (
            include_str!("regressions/deux_poches_2_profondeurs_R1.export.json"),
            "F2:-y|F2:-z",
            "F2:-y|F3:-z",
        ),
    ] {
        let (prefix, edit) = FloorRound::split(&parse(s).unwrap()).unwrap().unwrap();
        let body = placed_cells_wide(&prefix, None).unwrap().0.body;
        let before = body.to_json();
        let out = edit.apply(&body).unwrap();
        assert_eq!(out.parents.len(), body.parents.len());
        assert_eq!(out.interfaces, body.interfaces);
        out.validate_interface_orientation().unwrap();
        out.validate_structure().unwrap();
        solidcraft_trivariate::section_patches::certify_vertex_spans(&out).unwrap();
        assert!(out.boundary_regions.len() > body.boundary_regions.len());
        assert!(s.contains(name));
        let (_, bad) = FloorRound::split(&parse(&s.replace(name, stale)).unwrap())
            .unwrap()
            .unwrap();
        assert!(bad.apply(&body).is_err());
        assert_eq!(before, body.to_json());
    }
}

#[test]
fn generated_connected_caps() {
    use solidcraft_trivariate::section_patches::floor_history::FloorRound;
    let input = parse(include_str!(
        "regressions/deux_poches_2_profondeurs_R1.export.json"
    ))
    .unwrap();
    let (prefix, _) = FloorRound::split(&input).unwrap().unwrap();
    let body = placed_cells_wide(&prefix, None).unwrap().0.body;
    let mut state = 0x203bf24au64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i32
    };
    for k in 0..50 {
        let d = k % 3;
        let u = 1 + (next() % 9).abs();
        let shift = [next() % 41, next() % 53, next() % 37];
        let mut b = body.clone();
        let pose = |mut x: [i32; 3]| {
            x.rotate_right(d);
            [0, 1, 2].map(|i| u * x[i] + shift[i])
        };
        for p in &mut b.parents {
            for h in &mut p.controls {
                h[..3].rotate_right(d);
                for i in 0..3 {
                    h[i] = i128::from(u) * h[i] + i128::from(shift[i]) * h[3]
                }
            }
        }
        let axis = ["x", "y", "z"];
        let name = format!("F2:-{}|F2:-{}", axis[(1 + d) % 3], axis[(2 + d) % 3]);
        let request = suffix(&[op(7, false, &u.to_string(), &[(&name, pose([20, 15, 4]))])]);
        let out = request.apply(&b).unwrap();
        assert_eq!(out.interfaces, b.interfaces);
        assert!(out.boundary_regions.len() > b.boundary_regions.len());
    }
}
