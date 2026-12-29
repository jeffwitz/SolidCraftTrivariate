use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::Construction};
fn dual(a: i64, b: i64) -> String {
    include_str!("regressions/h_croises.export.json")
        .replace(r#""height":"40.0""#, &format!(r#""height":"{a}.0""#))
        .replace(
            r#""height":"30.0","id":3"#,
            &format!(r#""height":"{b}.0","id":3"#),
        )
}
#[test]
fn public_crossed_floors() {
    for (a, b) in [(20, 15), (21, 16), (23, 13), (33, 25)] {
        let source = parse(&dual(a, b)).unwrap();
        let Construction::Spatial(placed) =
            Construction::plan(&source).unwrap_or_else(|e| panic!("{a} {b}: {e}"))
        else {
            panic!()
        };
        eprintln!(
            "{a} {b}: {} parents, {} interfaces",
            placed.body.parents.len(),
            placed.body.interfaces.len()
        );
        let set = placed
            .body
            .boundary_regions
            .iter()
            .filter(|x| x.lineage.field("role").unwrap().text() == Ok("pocket_floor"))
            .map(|x| x.lineage.field("operation_id").unwrap().text().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(set, ["feature-2", "feature-3"].into());
        placed.body.export_step_wide().unwrap();
        let body = placed.into_analysis_body().unwrap();
        solidcraft_trivariate::section_patches::certify_vertex_spans(&body).unwrap();
    }
}

fn tilted(axis: [i64; 3], base: [i64; 3], height: i64) -> String {
    let mut v = parse(include_str!("regressions/h_croises.export.json")).unwrap();
    use solidcraft_trivariate::json::Json;
    let Json::Object(ref mut doc) = v else {
        panic!()
    };
    doc.insert("steps".into(), Json::Number("2".into()));
    let Json::Object(script) = doc.get_mut("script").unwrap() else {
        panic!()
    };
    let Json::Array(rows) = script.get_mut("commands").unwrap() else {
        panic!()
    };
    rows.pop();
    v.to_string()
        .replace("[0.0,1.0,0.0]", &format!("{axis:?}"))
        .replace("[30.0,0.0,15.0]", &format!("{base:?}"))
        .replace("40.0\",\"id\":2", &format!("{height}.0\",\"id\":2"))
}
#[test]
fn public_oblique() {
    for d in [[1, 1, 5], [1, 0, 3], [-1, -1, 6]] {
        let v = tilted(d, [24, 16, -10], 60);
        let p = Construction::plan(&parse(&v).unwrap()).unwrap_or_else(|e| panic!("{d:?} {v} {e}"));
        assert_eq!(p.description().0, "oblique_drill");
        p.build().unwrap().export_step_wide().unwrap();
    }
}

// Apply a common signed permutation, translation and scale to the entire
// operation list. Also commute the two subtractive features.
fn pose(source: &str, seed: &mut u64, k: usize) -> solidcraft_trivariate::json::Json {
    use solidcraft_trivariate::json::Json;
    let mut next = || {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (*seed >> 32) as i64
    };
    let mut v = parse(source).unwrap();
    let shift = [next() % 200 - 100, next() % 200 - 100, next() % 200 - 100];
    let scale = (next() % 5) + 1;
    let n = |x: i64| Json::Number(x.to_string());
    let integer = |x: &Json| x.to_string().trim_matches('"').parse::<f64>().unwrap() as i64;
    let Json::Object(doc) = &mut v else { panic!() };
    let Json::Object(script) = doc.get_mut("script").unwrap() else {
        panic!()
    };
    let Json::Array(rows) = script.get_mut("commands").unwrap() else {
        panic!()
    };
    for cmd in rows.iter_mut() {
        let Json::Object(c) = cmd else { panic!() };
        let Json::Object(p) = c.get_mut("params").unwrap() else {
            panic!()
        };
        let Json::Object(f) = p.get_mut("feature").unwrap() else {
            panic!()
        };
        let stock = f.contains_key("corner");
        let keys = ["length", "width", "height"];
        let mut size = keys.map(|key| f.get(key).map(|x| scale * integer(x)).unwrap_or_default());
        for key in ["corner", "base", "axis"] {
            let Some(Json::Array(a)) = f.get_mut(key) else {
                continue;
            };
            for i in 0..3 {
                let flip = k % 4 == i || (k % 4 < 3 && (k + 1) % 3 == i);
                let mut x = integer(&a[i]);
                if key != "axis" {
                    x *= scale;
                }
                if flip {
                    x = -x - if stock { size[i] } else { 0 };
                }
                if key != "axis" {
                    x += shift[i];
                }
                a[i] = n(x);
            }
            a.rotate_right(k % 3);
        }
        let dim = |x: i64| Json::String(x.to_string());
        if stock {
            size.rotate_right(k % 3);
            for (key, value) in keys.into_iter().zip(size) {
                f.insert(key.into(), dim(value));
            }
        } else {
            f.insert("height".into(), dim(size[2]));
            let r = integer(&f["radius"]) * scale;
            f.insert("radius".into(), dim(r));
        }
    }
    if rows.len() == 3 && k % 2 == 0 {
        rows.swap(1, 2);
    }
    v
}

#[test]
fn generated_blind() {
    let mut seed = 0x187cac;
    for k in 0..50 {
        let (a, b) = [(20, 15), (21, 16), (19, 14), (22, 18), (20, 13)][k % 5];
        let input = pose(&dual(a, b), &mut seed, k);
        let before = input.to_string();
        let body = Construction::plan(&input)
            .unwrap_or_else(|e| panic!("{k}: {e}"))
            .build()
            .unwrap();
        assert_eq!(input.to_string(), before);
        for id in ["feature-2", "feature-3"] {
            assert!(body.boundary_regions.iter().any(|w| w
                .lineage
                .field("role")
                .and_then(|x| x.text())
                == Ok("pocket_floor")
                && w.lineage.field("operation_id").and_then(|x| x.text()) == Ok(id)));
        }
    }
}

#[test]
fn generated_oblique() {
    let mut seed = 0x56cdea;
    for k in 0..50 {
        let v = pose(
            &tilted(
                [(k % 5) as i64 - 2, 1, 10 + (k % 7) as i64],
                [30, 18, -10],
                60,
            ),
            &mut seed,
            k,
        );
        let p = Construction::plan(&v).unwrap_or_else(|e| panic!("{k}: {e}"));
        assert_eq!(p.description().0, "oblique_drill");
        assert_eq!(p.build().unwrap().parents.len(), 8);
    }
}

fn crossing(a: [i64; 3], b: [i64; 3], x: i64) -> String {
    let y = [30 - 3 * a[0], -10, 15 - 3 * a[2]];
    let z = [30 + x - 3 * b[0], 20 - 3 * b[1], -15];
    include_str!("regressions/h_croises.export.json")
        .replace("[0.0,1.0,0.0]", &format!("{a:?}"))
        .replace("[0.0,0.0,1.0]", &format!("{b:?}"))
        .replace("[30.0,0.0,15.0]", &format!("{y:?}"))
        .replace("[30.0,20.0,0.0]", &format!("{z:?}"))
        .replace("\"height\":\"40.0\"", "\"height\":\"65.0\"")
        .replace(
            "\"height\":\"30.0\",\"id\":3",
            "\"height\":\"65.0\",\"id\":3",
        )
}
#[test]
fn public_skew() {
    for (a, b, offset) in [
        ([1, 10, 1], [1, -1, 10], 0),
        ([0, 10, 0], [1, 1, 10], 2),
        ([1, 10, 2], [-1, 0, 10], 0),
    ] {
        let v = parse(&crossing(a, b, offset)).unwrap();
        let p = Construction::plan(&v).unwrap_or_else(|e| panic!("{a:?} {b:?} {e}"));
        assert_eq!(p.description().0, "oblique_pair");
        let body = p.build().unwrap();
        eprintln!(
            "{} parents, {} interfaces",
            body.parents.len(),
            body.interfaces.len()
        );
        body.export_step_wide().unwrap();
    }
}

#[test]
fn public_simultaneous_tips() {
    let v = parse(&dual(20, 15).replace("\"6.0\"", "\"5.0\"")).unwrap();
    let b = Construction::plan(&v).unwrap().build().unwrap();
    eprintln!("equal blind {} parents", b.parents.len());
    solidcraft_trivariate::section_patches::certify_vertex_spans(&b).unwrap();
    b.export_step_wide().unwrap();
}

#[test]
fn generated_skew() {
    let mut seed = 0x65a39;
    for k in 0..50 {
        let (a, b, off) = [
            ([1, 10, 1], [1, -1, 10], 0),
            ([0, 10, 0], [1, 1, 10], 2),
            ([1, 10, 2], [-1, 0, 10], 0),
            ([-1, 10, -1], [0, 2, 10], 0),
            ([0, 10, 1], [0, 1, 10], 2),
        ][k % 5];
        let source = pose(&crossing(a, b, off), &mut seed, k);
        let plan = Construction::plan(&source).unwrap_or_else(|e| panic!("{k}: {e}"));
        assert_eq!(plan.description().0, "oblique_pair");
        let body = plan.build().unwrap();
        let tools = body
            .boundary_regions
            .iter()
            .filter(|w| w.lineage.field("role").and_then(|v| v.text()) == Ok("through_wall"))
            .map(|w| w.lineage.field("operation_id").unwrap().text().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(tools, ["feature-2", "feature-3"].into());
    }
}

#[test]
fn public_invalid_spatial_operands() {
    for file in [
        dual(20, 15).replace("\"id\":2", "\"id\":3"),
        dual(20, 15).replace("[30.0,0.0,15.0]", "[30.0,3.0,15.0]"),
        tilted([0, 0, 0], [20, 10, -10], 60),
        tilted([1, 1, 5], [24, 16, -10], 37),
        tilted([1, 1, 5], [24, 16, 0], 60),
        tilted([1, 1, 5], [1, 1, -10], 60),
        tilted([1, 1, 5], [24, 16, -10], 60).replace("\"cut\"", "\"join\""),
        crossing([1, 10, 1], [1, -1, 10], 0).replace("\"65.0\"", "\"27.0\""),
    ] {
        let v = parse(&file).unwrap();
        let before = v.to_string();
        assert!(
            Construction::plan(&v).is_err(),
            "unexpected construction {file}"
        );
        assert_eq!(before, v.to_string());
    }
}

#[test]
fn public_decimal_axes() {
    let source = crossing([1, 10, 2], [-1, 0, 10], 0);
    for (a, b) in [
        (
            "[0.09759000729485333,0.9759000729485332,0.19518001458970666]",
            "[-0.09950371902099892,0.0,0.9950371902099892]",
        ),
        ("[0.1234,0.9824,0.2001]", "[-0.11,0.003,0.961]"),
        ("[0.123,0.974,0.187]", "[-0.117,-0.019,0.981]"),
    ] {
        let v = source.replace("[1, 10, 2]", a).replace("[-1, 0, 10]", b);
        let c = Construction::plan(&parse(&v).unwrap()).unwrap_or_else(|e| panic!("{a} {b}: {e}"));
        assert_eq!(c.description().0, "oblique_pair");
        c.build().unwrap().export_step_wide().unwrap();
    }
}
