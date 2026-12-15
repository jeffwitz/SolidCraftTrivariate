use num_rational::BigRational as Q;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio, json::parse, nurbs_body::NurbsBody, revolution::revolve,
};

fn section() -> solidcraft_trivariate::json::Json {
    parse(include_str!("references/revolve-section.json")).unwrap()
}

#[test]
fn shoulder() {
    for deg in [90, 137, 180, 270, 360] {
        let (b, e) = revolve(&section(), 1, Q::from_integer(0.into()), deg).unwrap();
        assert_eq!(e == Q::from_integer(0.into()), deg % 90 == 0);
        assert_eq!(NurbsBody::from_json(&b.to_json()).unwrap(), b);
        assert!(b
            .export_step_split_edges()
            .unwrap()
            .contains("MANIFOLD_SOLID_BREP"));
        assert_eq!(
            b.boundary_regions.iter().any(|r| r.region.axis == 2),
            deg != 360
        );
    }
}

#[test]
fn sweep() {
    let mut seed = 34167_u64;
    for i in 0..52 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = i % 2;
        let r = 1 - a;
        let shift = (seed % 21) as i64 - 10;
        let scale = ((seed >> 9) % 8 + 1) as i64;
        let sign = if i % 4 < 2 { 1 } else { -1 };
        let s = rectangle(a, shift, sign, scale, 2);
        let degrees = 1 + ((seed >> 13) % 360) as u16;
        let (b, bound) = revolve(&s, a, Q::from_integer(shift.into()), degrees).unwrap();
        check_snapshot_export(&b, false, i);
        assert!(bound <= Q::new(1.into(), 1000.into()));
        let v = b.parents.last().unwrap();
        let h = Ratio::new(1, 2).unwrap();
        let p = v
            .evaluate([h, h, Ratio::one()])
            .unwrap()
            .point
            .map(|x| x.to_f64().unwrap());
        let theta = f64::from(degrees).to_radians();
        let radius = 3. * scale as f64;
        let err = (p[r] - shift as f64 - sign as f64 * radius * theta.cos())
            .hypot(p[2] - radius * theta.sin());
        assert!(err <= bound.to_f64().unwrap() + 1e-10, "{i} {err}");
    }
}

#[test]
fn refuses() {
    for (axis, d, off) in [(1, 360, 4), (1, 0, 0), (1, 361, 0), (2, 90, 0)] {
        assert!(revolve(&section(), axis, Q::from_integer(off.into()), d).is_err());
    }
}

#[test]
fn circular_profile() {
    use solidcraft_trivariate::section_patches::{section_recipe_from_spans, sketch_quarter_arc};
    let c = [6., 1.];
    let p = [[7., 1.], [6., 2.], [5., 1.], [6., 0.]];
    let arcs = (0..4)
        .map(|i| sketch_quarter_arc(c, p[i], p[(i + 1) % 4]).unwrap())
        .collect::<Vec<_>>();
    let recipe =
        section_recipe_from_spans(&arcs, &["a", "b", "c", "d"].map(String::from), 1., "ring")
            .unwrap();
    let (b, _) = revolve(&recipe, 1, Q::from_integer(0.into()), 360).unwrap();
    b.export_step_split_edges().unwrap();
}

#[test]
fn closed_cavity_is_not_a_second_solid() {
    let s = parse(include_str!("references/revolve-hole.json")).unwrap();
    for axis in 0..2 {
        for angle in [90, 360] {
            let (b, _) = revolve(&s, axis, Q::from_integer((-10).into()), angle).unwrap();
            let step = b.export_step_split_edges().unwrap();
            assert_eq!(
                step.matches("BREP_WITH_VOIDS(").count(),
                usize::from(angle == 360)
            );
            assert_eq!(
                step.matches("MANIFOLD_SOLID_BREP(").count(),
                usize::from(angle != 360)
            );
        }
    }
}

#[test]
fn solid_shaft() {
    for d in [90, 137, 360] {
        let (b, _) = revolve(&section(), 1, Q::from_integer(3.into()), d).unwrap();
        b.validate_structure().unwrap();
        assert_eq!(
            b.export_step_split_edges()
                .unwrap()
                .matches("MANIFOLD_SOLID_BREP(")
                .count(),
            1
        );
        assert_eq!(NurbsBody::from_json(&b.to_json()).unwrap(), b);
    }
}
#[test]
fn axis_sweep() {
    let mut seed = 0x65ef27_u64;
    for i in 0..52 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = i % 2;
        let r = 1 - a;
        let shift = (seed % 21) as i64 - 10;
        let scale = ((seed >> 9) % 8 + 1) as i64;
        let sign = if i % 4 < 2 { 1 } else { -1 };
        let s = rectangle(a, shift, sign, scale, 0);
        let degrees = if i % 8 < 4 {
            360
        } else {
            1 + ((seed >> 13) % 359) as u16
        };
        let (b, _) = revolve(&s, a, Q::from_integer(shift.into()), degrees).unwrap();
        check_snapshot_export(&b, true, i);
        let h = Ratio::new(1, 2).unwrap();
        let z = Ratio::zero();
        let mut center = false;
        for v in &b.parents {
            let p = v.evaluate([z, z, h]).unwrap().point;
            center |= p[r] == Q::from_integer(shift.into()) && p[2] == Q::from_integer(0.into());
        }
        assert!(center);
        if i < 8 {
            b.certified_spans(4096).unwrap();
        }
    }
}

fn rectangle(
    a: usize,
    shift: i64,
    sign: i64,
    scale: i64,
    inner: i64,
) -> solidcraft_trivariate::json::Json {
    let r = 1 - a;
    let mut coords = [[inner, 0], [4, 0], [4, 3], [inner, 3]].map(|[x, y]| {
        let mut v = [0; 2];
        v[r] = shift + sign * scale * x;
        v[a] = scale * y + shift;
        v
    });
    if (a == 0) == (sign > 0) {
        coords.reverse()
    }
    let mut s = section();
    if let solidcraft_trivariate::json::Json::Object(ref mut m) = s {
        m.insert(
            "outer".into(),
            parse(&format!(
                r#"{{"id":"rect","vertices":{coords:?},"entity_ids":["a","b","c","d"]}}"#
            ))
            .unwrap(),
        );
    }
    s
}

#[test]
fn axis_contact_requires_radial_ends() {
    let sloping =
        parse(&include_str!("references/revolve-section.json").replace("[3,0]", "[3,1]")).unwrap();
    assert!(revolve(&sloping, 1, Q::from_integer(3.into()), 360).is_err());
    let (b, _) = revolve(&section(), 0, Q::from_integer(0.into()), 360).unwrap();
    b.export_step_split_edges().unwrap();
}

fn check_snapshot_export(body: &NurbsBody, axis_contact: bool, case: usize) {
    use std::{fs, path::Path, process::Command};
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "sweep-{}-{axis_contact}-{case}",
        std::process::id()
    ));
    fs::create_dir_all(&dir).unwrap();
    let input = dir.join("body.json");
    let output = dir.join("body.step");
    let export = || {
        Command::new(env!("CARGO_BIN_EXE_solidcraft-trivariate"))
            .arg("export-host-step")
            .arg(&input)
            .arg(&output)
            .output()
            .unwrap()
    };
    fs::write(&input, body.to_json().to_string()).unwrap();
    let run = export();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let actual = fs::read_to_string(&output).unwrap();
    let expected = body.export_step_split_edges().unwrap();
    assert_eq!(
        actual.split_once("\nDATA;\n").unwrap().1,
        expected.split_once("\nDATA;\n").unwrap().1
    );
    if case == 0 {
        fs::remove_file(&output).unwrap();
        let mut broken = body.clone();
        broken.parents[0].controls[0][3] = 0;
        fs::write(&input, broken.to_json().to_string()).unwrap();
        assert!(!export().status.success());
        assert!(!output.exists());
    }
    fs::remove_dir_all(dir).unwrap();
}
