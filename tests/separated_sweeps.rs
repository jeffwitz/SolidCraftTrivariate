use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::separated};

#[test]
fn public_separated_and_crossing_directions() {
    for s in [
        include_str!("regressions/h_deux_dir_separes.export.json"),
        include_str!("regressions/h_equerre_2dir.export.json"),
    ] {
        let v = parse(s).unwrap();
        let body = separated(&v).unwrap().unwrap();
        body.validate_structure().unwrap();
        body.validate_interface_orientation().unwrap();
        assert!(body
            .interfaces
            .iter()
            .any(|i| i.first.parent_id.starts_with("adjacent/")
                != i.second.parent_id.starts_with("adjacent/")));
        body.export_step_wide().unwrap();
    }
    let cross = parse(include_str!("regressions/h_croises.export.json")).unwrap();
    assert!(separated(&cross)
        .unwrap_err()
        .contains("no clear stock plane"));
}

use solidcraft_trivariate::json::Json;
fn get<'a>(v: &'a mut Json, k: &str) -> &'a mut Json {
    let Json::Object(map) = v else { panic!() };
    map.get_mut(k).unwrap()
}

fn transform(v: &mut Json, k: usize, mut random: impl FnMut() -> i32) {
    let Json::Array(rows) = get(get(v, "script"), "commands") else {
        panic!()
    };
    let scale = (random() % 4).abs() + 1;
    let delta = [random() % 105, random() % 85, random() % 47];
    for row in rows {
        let f = get(get(row, "params"), "feature");
        let stock = f.field("type").unwrap().text().unwrap() == "box";
        let keys = if stock {
            vec!["corner"]
        } else {
            vec!["axis", "base"]
        };
        for key in keys {
            let Json::Array(x) = get(f, key) else {
                panic!()
            };
            if key != "axis" {
                for i in 0..3 {
                    x[i] = Json::Number(
                        (x[i].number::<f64>().unwrap() as i32 * scale + delta[i]).to_string(),
                    );
                }
            }
            x.rotate_right(k % 3);
        }
        let keys = if stock {
            vec!["length", "width", "height"]
        } else {
            vec!["radius", "height"]
        };
        let mut dims: Vec<_> = keys
            .iter()
            .map(|name| {
                f.field(name)
                    .unwrap()
                    .text()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap() as i32
                    * scale
            })
            .collect();
        if stock {
            dims.rotate_right(k % 3)
        }
        for (key, n) in keys.into_iter().zip(dims) {
            *get(f, key) = Json::String(n.to_string())
        }
    }
}
#[test]
fn generated_axial_pairs() {
    let mut state = 12032026u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i32
    };
    for k in 0..50 {
        let mut v = parse(if k % 2 == 0 {
            include_str!("regressions/h_deux_dir_separes.export.json")
        } else {
            include_str!("regressions/h_equerre_2dir.export.json")
        })
        .unwrap();
        transform(&mut v, k, &mut random);
        let b = separated(&v).unwrap().unwrap();
        assert!(b.parents.len() > 1);
    }
}

fn layer_input(x: i32, y: i32, r: i32) -> Json {
    let mut h = parse(include_str!("regressions/h_croises.export.json")).unwrap();
    *get(&mut h, "steps") = Json::Number("4".into());
    let Json::Array(rows) = get(get(&mut h, "script"), "commands") else {
        panic!()
    };
    let mut cmd = rows[2].clone();
    let f = get(get(&mut cmd, "params"), "feature");
    *get(f, "name") = Json::String("F4".into());
    *get(f, "id") = Json::Number("4".into());
    *get(f, "param_names") = parse(r#"["d8","d9"]"#).unwrap();
    *get(f, "base") = parse(&format!("[{x},{y},0]")).unwrap();
    *get(f, "radius") = Json::String(r.to_string());
    rows.push(cmd);
    h
}

#[test]
fn removal_layers() {
    use solidcraft_trivariate::section_patches::{
        certify_vertex_spans, solidcraft_columns::Construction,
    };
    let mut state = 305145u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 33) as i32
    };
    for k in 0..50 {
        let x = 8 + random() % 7;
        let mut input = layer_input(
            if k % 2 == 0 { x } else { 60 - x },
            10 + random() % 21,
            2 + random() % 3,
        );
        transform(&mut input, k, &mut random);
        let plan = Construction::plan(&input).unwrap_or_else(|e| panic!("{k}: {e}"));
        assert!(plan.description().1.is_some());
        let Construction::Spatial(part) = plan else {
            panic!()
        };
        let b = &part.body;
        b.validate_structure().unwrap();
        b.validate_interface_orientation().unwrap();
        let owners = b
            .boundary_regions
            .iter()
            .map(|w| w.lineage.field("operation_id").unwrap().text().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(
            owners,
            ["feature-1", "feature-2", "feature-3", "feature-4"].into()
        );
        if k < 3 {
            b.export_step_wide().unwrap();
            certify_vertex_spans(&part.into_analysis_body().unwrap()).unwrap();
        }
    }
    // No intact separator between the three cuts. Never drop the last tool.
    let v = layer_input(24, 20, 3);
    let original = v.clone();
    assert!(Construction::plan(&v).is_err());
    assert_eq!(original, v);
}
