#[path = "references/stations/mod.rs"]
mod data;
use data::oracle::checked_moments;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::columns::material_cells,
};
use std::f64::consts::PI;
use std::path::Path;
fn load(prefix: &str) -> Json {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/regressions/material_cells");
    let file = std::fs::read_dir(dir)
        .unwrap()
        .flatten()
        .find(|p| p.file_name().to_str().unwrap().starts_with(prefix))
        .unwrap();
    parse(&std::fs::read_to_string(file.path()).unwrap()).unwrap()
}
fn volume(j: &Json) -> f64 {
    let (a, c) = material_cells(j, false).unwrap();
    assert!(c.is_empty());
    checked_moments(&a.body, true, |_| true).unwrap()[0]
}
#[test]
fn assembled_gestures() {
    for i in 1..=24 {
        let j = load(&format!("{i:02}_"));
        let saved = j.clone();
        let r = material_cells(&j, false);
        if matches!(i, 20 | 21 | 24) {
            assert!(r.is_err());
            assert_eq!(j, saved);
            continue;
        }
        let (a, c) = r.unwrap_or_else(|e| panic!("gesture {i}: {e}"));
        assert!(c.is_empty());
        a.body.validate_structure().unwrap();
        a.body.validate_interface_orientation().unwrap();
        assert_eq!(
            a.body.validate_structure().unwrap().spans,
            a.reports.iter().map(|r| r.after).sum::<usize>()
        );
        if i == 19 {
            assert_eq!(a.reports.len(), 3);
        }
    }
}
#[test]
fn host_selected_regions_and_all_have_distinct_meanings() {
    let rectangle = 80. * 60. * 12.;
    let hole = PI * 8. * 8. * 12.;
    for (p, expected) in [
        ("05_", rectangle),
        ("probe-rectangle", rectangle - hole),
        ("probe-circle", PI * 20. * 20. * 12. - hole),
        ("19_", rectangle - 20. * 60. * 4.),
    ] {
        assert!((volume(&load(p)) - expected).abs() < 1e-6);
    }
    let missing = load("probe-circle")
        .to_string()
        .replace("[[\"c1\"]]", "[[\"absent\"]]");
    assert!(material_cells(&parse(&missing).unwrap(), false).is_err());
}
#[test]
fn common_events_keep_both_sweeps_certified() {
    let (a, m) = material_cells(&load("24_"), true).unwrap();
    assert_eq!(m.len(), 2);
    for c in &m {
        assert_eq!(c.events, 2);
        assert!(c.bound_mm2.to_f64().unwrap() <= (10e-6_f64).powi(2));
    }
    assert_eq!(m[0].shift[0], -&m[1].shift[0]);
    let x = 15. + m[0].shift[0].to_f64().unwrap();
    let cap = 400. * (x / 20.).acos() - x * (400. - x * x).sqrt();
    let expected = PI * 400. * 15. - 20. * cap;
    let v = checked_moments(&a.body, true, |_| true).unwrap()[0];
    assert!((v - expected).abs() < 1e-5);
}
#[test]
fn disconnected_side_and_detached_height_are_rejected() {
    let s = load("14_").to_string();
    for j in [
        s.replace("[80,20,0]", "[81,20,0]"),
        s.replace("[80,20,0]", "[80,20,12]"),
    ] {
        assert_ne!(s, j);
        let source = parse(&j).unwrap();
        assert!(material_cells(&source, false).is_err());
        assert_eq!(source.to_string(), j);
    }
}

#[test]
fn never_relax_the_limit_to_fit_storage() {
    for (raw, mm) in [
        (
            include_str!("regressions/material_cell_limits/nm_bore.json"),
            4e-12_f64,
        ),
        (
            include_str!("regressions/material_cell_limits/32.json"),
            13e-6,
        ),
        (
            include_str!("regressions/material_cell_limits/48.json"),
            8e-6,
        ),
        (
            include_str!("regressions/material_cell_limits/24--6.json"),
            1e-11,
        ),
        (
            include_str!("regressions/material_cell_limits/24-3.json"),
            1e-3,
        ),
    ] {
        let j = parse(raw).unwrap();
        let before = j.clone();
        match material_cells(&j, true) {
            Err(e) => assert!(e.contains("exceeds i64"), "{e}"),
            Ok((_, certs)) => {
                assert!(!certs.is_empty());
                for c in certs {
                    assert!(c.bound_mm2.to_f64().unwrap() <= mm.powi(2))
                }
            }
        }
        assert_eq!(j, before);
    }
}
