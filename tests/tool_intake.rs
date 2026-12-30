#[path = "references/paired_splines.rs"]
mod paired_splines;
use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::Construction};
#[test]
fn public_crossed_drills() {
    let src = parse(include_str!("regressions/h_croises.export.json")).unwrap();
    let p = Construction::plan(&src).unwrap();
    let p_description = p.description();
    let b = p.build().unwrap();
    assert_eq!(p_description.0, "synchronized_sweeps");
    solidcraft_trivariate::section_patches::certify_vertex_spans(&b).unwrap();
    b.export_step_wide().unwrap();
}

#[test]
fn public_closed_profiles() {
    let (input, mut f, req) = paired_splines::request(48);
    let mixed = solidcraft_trivariate::section_patches::mixed_sweep::construct(
        input.field("base").unwrap(),
        &req,
    )
    .unwrap();
    // Independent Green integral of the profiles and the exact missing extrusion.
    use num_traits::ToPrimitive;
    let v = 167146.48387703078 - 8. * 343.6892570018766;
    assert!((mixed.volume.to_f64().unwrap() - v).abs() < 1.);
    f.set_local_transverse_profile(req).unwrap();
    f.body().validate_structure().unwrap();
    f.body().validate_interface_orientation().unwrap();
    f.body().export_step_split_edges().unwrap();
}

#[test]
fn public_exact_common_radius() {
    let raw = include_str!("regressions/h_croises.export.json").replace("\"6.0\"", "\"5.0\"");
    let p = Construction::plan(&parse(&raw).unwrap()).unwrap();
    assert_eq!(p.description(), ("exact_crossed_bores", None));
    let body = p.build().unwrap();
    solidcraft_trivariate::section_patches::certify_vertex_spans(&body).unwrap();
    body.export_step_wide().unwrap();
}

fn crossed(mut seed: u64, k: usize, equal: bool) -> solidcraft_trivariate::json::Json {
    let mut next = |n: i64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % n
    };
    let s = 1 + next(6);
    let mut widths = [60 + next(10), 40 + next(10), 30 + next(10)];
    let mut shift = [next(70) - 37, next(90) - 40, next(30) - 13];
    let x = 25 + next(9);
    let mut y = [x, 0, 12 + next(6)];
    let mut z = [x, 15 + next(7), 0];
    let mut d = [0, 1, 0];
    let mut e = [0, 0, 1];
    let (a, b) = (widths[1] * s, widths[2] * s);
    if k % 2 != 0 {
        d[1] *= -1;
        y[1] = widths[1];
    }
    if k % 4 > 1 {
        e[2] *= -1;
        z[2] = widths[2];
    }
    let r = 3 + next(3);
    let other = if equal { r } else { r + 2 };
    for i in 0..3 {
        y[i] = s * y[i] + shift[i];
        z[i] = s * z[i] + shift[i];
        widths[i] *= s;
    }
    for v in [&mut widths, &mut shift, &mut y, &mut z, &mut d, &mut e] {
        v.rotate_right(k % 3)
    }
    let [l, w, h] = widths;
    let tool = |id: u64, dir: [i64; 3], p: [i64; 3], radius, height| {
        format!(
            r#"{{"command":"timeline.add","params":{{"feature":{{"type":"cylinder","id":{id},"suppressed":false,"operation":"cut","axis":{dir:?},"base":{p:?},"radius":"{radius}","height":"{height}"}}}}}}"#
        )
    };
    let mut tools = [tool(22, d, y, r * s, a), tool(31, e, z, other * s, b)];
    if k % 5 > 1 {
        tools.reverse();
    }
    let [one, two] = tools;
    parse(&format!(r#"{{"commands":[{{"command":"timeline.add","params":{{"feature":{{"id":11,"suppressed":false,"operation":"new_body","type":"box","corner":{shift:?},"length":"{l}","width":"{w}","height":"{h}"}}}}}},{one},{two}]}}"#)).unwrap()
}

fn generated(first: usize) {
    for k in first..first + 10 {
        let equal = (k / 4) % 2 == 0;
        let v = crossed(0xf6911468 + k as u64, k, equal);
        let before = v.to_string();
        let choice = Construction::plan(&v).unwrap_or_else(|e| panic!("generated {k}: {e}"));
        let (route, limit) = choice.description();
        assert_eq!(
            route,
            if equal {
                "exact_crossed_bores"
            } else {
                "synchronized_sweeps"
            }
        );
        assert_eq!(limit.is_none(), equal);
        let body = choice.build().unwrap();
        let owners = body
            .boundary_regions
            .iter()
            .map(|w| w.lineage.field("operation_id").unwrap().text().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(owners, ["feature-11", "feature-22", "feature-31"].into());
        assert_eq!(v.to_string(), before);
    }
}
#[test]
fn generated_one() {
    generated(0)
}
#[test]
fn generated_two() {
    generated(10)
}
#[test]
fn generated_three() {
    generated(20)
}
#[test]
fn generated_four() {
    generated(30)
}
#[test]
fn generated_five() {
    generated(40)
}

#[test]
fn public_unequal_entry_depths_and_offset_axes() {
    let src = include_str!("regressions/h_croises.export.json");
    let a = src.replace(r#""height":"40.0""#, r#""height":"33.0""#);
    let b = src.replace(r#""height":"30.0","id":3"#, r#""height":"25.0","id":3"#);
    let offset = src.replace("[30.0,20.0,0.0]", "[32.0,20.0,0.0]");
    for (case, floor) in [
        (a, Some("feature-2")),
        (b, Some("feature-3")),
        (offset, None),
    ] {
        assert_ne!(case, src);
        let p = Construction::plan(&parse(&case).unwrap()).unwrap();
        let body = p.build().unwrap();
        let floors = body
            .boundary_regions
            .iter()
            .filter(|w| w.lineage.field("role").and_then(|v| v.text()) == Ok("pocket_floor"))
            .map(|w| w.lineage.field("operation_id").unwrap().text().unwrap())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(floors, floor.into_iter().collect());
    }
}

#[test]
fn public_ambiguous_mixed_operations_refuse_atomically() {
    let src = include_str!("regressions/h_croises.export.json");
    for case in [
        src.replace(r#""omitted":[]"#, r#""omitted":[1]"#),
        src.replace(r#""id":2"#, r#""id":3"#),
        src.replace(r#""height":"40.0""#, r#""height":"21.0""#),
        src.replace(r#""height":"40.0""#, r#""height":"-33.0""#)
            .replace(r#""height":"30.0","id":3"#, r#""height":"25.0","id":3"#),
        src.replacen("Body1", "Other", 1),
        src.replace("[30.0,20.0,0.0]", "[41.0,20.0,0.0]"),
        src.replace("[30.0,20.0,0.0]", "[19.0,20.0,0.0]"),
        src.replace(r#""operation":"cut""#, r#""operation":"join""#),
    ] {
        assert_ne!(case, src);
        let v = parse(&case).unwrap();
        let before = v.to_string();
        assert!(
            Construction::plan(&v).is_err(),
            "unexpected acceptance: {case}"
        );
        assert_eq!(v.to_string(), before);
    }
}
