use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
    section_patches::columns::{material_cells, placed_cells},
};
use std::path::Path;

fn case(n: usize) -> Json {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/regressions/placed_cells");
    let file = std::fs::read_dir(dir)
        .unwrap()
        .flatten()
        .find(|f| {
            f.file_name()
                .to_string_lossy()
                .starts_with(&format!("{n:02}_"))
        })
        .unwrap();
    parse(&std::fs::read_to_string(file.path()).unwrap()).unwrap()
}

#[test]
fn finite_segments_and_inactive_vertices() {
    for n in [1, 2, 12] {
        let j = case(n);
        if n != 12 {
            assert!(material_cells(&j, false).is_ok())
        }
        let (a, c) = placed_cells(&j).unwrap();
        assert!(c.is_empty());
        a.body.validate_interface_orientation().unwrap();
    }
}

#[test]
fn active_contacts_stay_on_the_circle_and_declare_bent_walls() {
    for n in 3..=9 {
        let j = case(n);
        assert!(material_cells(&j, false).is_err());
        let (a, c) = placed_cells(&j).unwrap_or_else(|e| panic!("case {n}: {e}"));
        assert_eq!(c.len(), 2);
        let integer = |x: i32| Q::from_integer(x.into());
        let (x, y, r) = match n {
            7 => (0, 0, 10),
            8 => (60, 25, 9),
            9 => (40, 25, 7),
            _ => (0, 0, 30),
        };
        for p in c {
            assert_eq!(
                (&p.position[0] - integer(x)).pow(2) + (&p.position[1] - integer(y)).pow(2),
                integer(r * r)
            );
            assert!(p.bound_mm2 > integer(0));
            assert!(p.bound_mm2 * integer(1_000_000).pow(2) <= p.local_mm2);
            assert_eq!(p.split_plane, matches!(n, 8 | 9));
        }
        let restored =
            NurbsBody::from_json(&parse(&a.body.to_json().to_string()).unwrap()).unwrap();
        assert_eq!(restored, a.body);
        restored.validate_interface_orientation().unwrap();
        restored.export_step_split_edges().unwrap();
    }
}

#[test]
fn unsupported_events_refuse_without_mutation() {
    // A transverse step can now use a different section. Put the same
    // step close to tangency so the actual material angle rules out
    // every regular layout, regardless of the proposed diagonals.
    let before = case(9).to_string();
    let near = before.replace("[43,-1,6]", "[46.999,-1,6]");
    assert_ne!(before, near);
    let j = parse(&near).unwrap();
    let saved = j.to_string();
    let err = placed_cells(&j).unwrap_err();
    assert!(err.contains("acute material corner"), "{err}");
    assert_eq!(saved, j.to_string());
    for (n, reason) in [(10, "irrational event"), (11, "swept circle")] {
        let j = case(n);
        let saved = j.to_string();
        let err = placed_cells(&j).unwrap_err();
        assert!(err.contains(reason), "{n} {err}");
        assert_eq!(saved, j.to_string());
    }
}

#[test]
fn exact_subquantum_origin_and_dimensions() {
    let original = case(1);
    let mut tiny = original.clone();
    fn scale(j: &mut Json) {
        if let Json::Object(map) = j {
            for (k, v) in map {
                match k.as_str() {
                    "corner" | "base" => {
                        if let Json::Array(values) = v {
                            for n in values {
                                *n = Json::Number(format!("{n}e-9"))
                            }
                        }
                    }
                    "height" | "radius" | "width" | "length" => {
                        *v = Json::Number(format!("{}e-9", v.text().unwrap()))
                    }
                    _ => scale(v),
                }
            }
        } else if let Json::Array(a) = j {
            for x in a {
                scale(x)
            }
        }
    }
    scale(&mut tiny);
    assert!(material_cells(&tiny, false).is_err());
    let a = placed_cells(&original).unwrap().0;
    let b = placed_cells(&tiny).unwrap().0;
    assert_eq!(a.reports[0].grids, b.reports[0].grids);
    assert_eq!(a.body.parents.len(), b.body.parents.len());
    for (p, q) in a.body.parents.iter().zip(b.body.parents.iter()) {
        assert_eq!(p.shape, q.shape);
        for (u, v) in p.controls.iter().zip(q.controls.iter()) {
            for i in 0..3 {
                assert_eq!(
                    Q::new(u[i].into(), u[3].into()),
                    Q::new(v[i].into(), v[3].into()) * Q::from_integer(1_000_000_000.into())
                )
            }
        }
    }
}

#[test]
fn explicit_ceiling_must_be_positive_and_cannot_loosen_the_budget() {
    use solidcraft_trivariate::section_patches::columns::placed_cells_with_cap;
    let j = case(6);
    for invalid in ["0", "-1", "false"] {
        assert!(placed_cells_with_cap(&j, Some(&parse(invalid).unwrap())).is_err());
    }
    let (a, c) = placed_cells(&j).unwrap();
    let (b, d) = placed_cells_with_cap(&j, Some(&parse("0.001").unwrap())).unwrap();
    assert_eq!(a.body, b.body);
    assert_eq!(c[0].position, d[0].position);
}

#[test]
fn erased_circle_crossings_leave_the_analytic_slot() {
    use std::f64::consts::PI;
    for (raw, length) in [
        (
            include_str!("regressions/hidden_circles/01_short_slot.export.json"),
            6.0,
        ),
        (
            include_str!("regressions/hidden_circles/02_long_slot_control.export.json"),
            10.0,
        ),
    ] {
        let source = parse(raw).unwrap();
        let (section, contacts) = placed_cells(&source).unwrap();
        assert!(contacts.is_empty());
        section.body.validate_interface_orientation().unwrap();
        let v = slot_oracle::oracle::checked_moments(&section.body, true, |_| true).unwrap()[0];
        let reference = (80. * 50. - 8. * length - 16. * PI) * 10.;
        assert!((v - reference).abs() < 1e-6);
    }
}
#[path = "references/stations/mod.rs"]
mod slot_oracle;

#[test]
fn mirrored_hole_layouts_have_the_same_material() {
    for raw in [
        include_str!("regressions/column_frames/05_plate_orientation.export.json"),
        include_str!("regressions/column_frames/06_plate_orientation_mirrored.export.json"),
    ] {
        let (section, contacts) = placed_cells(&parse(raw).unwrap()).unwrap();
        assert!(contacts.is_empty());
        section.body.validate_interface_orientation().unwrap();
        let v = slot_oracle::oracle::checked_moments(&section.body, true, |_| true).unwrap()[0];
        let reference = 80. * 52. * 18. - 6. * 52. * 9. - 4. * 9. * std::f64::consts::PI * 18.;
        assert!((v - reference).abs() < 1e-6);
    }
}
