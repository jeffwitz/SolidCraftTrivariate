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

#[test]
fn generated_axial_pairs() {
    use solidcraft_trivariate::json::Json;
    fn get<'a>(v: &'a mut Json, k: &str) -> &'a mut Json {
        let Json::Object(map) = v else { panic!() };
        map.get_mut(k).unwrap()
    }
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
        let Json::Array(rows) = get(get(&mut v, "script"), "commands") else {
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
        let b = separated(&v).unwrap().unwrap();
        assert!(b.parents.len() > 1);
    }
}
