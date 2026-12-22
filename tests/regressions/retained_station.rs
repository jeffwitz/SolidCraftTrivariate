//! The edit retains the old uniform clock even when an independent insertion
//! would choose a different one. The recipe, not a loaded body, records it.
use super::*;

const PIN: &str = "retained_axial_spans";
fn num(n: i64) -> Json {
    Json::Number(n.to_string())
}
fn get<'a>(j: &'a mut Json, k: &str) -> &'a mut Json {
    fields(j).get_mut(k).unwrap()
}
fn design(section: &Json, height: i64, moved: bool) -> Json {
    let mut d = line(section, height);
    if moved {
        *get(&mut d, "frame") =
            parse(r#"{"origin":[5,2,-1],"axes":[[0,1,0],[0,0,1],[1,0,0]]}"#).unwrap();
    }
    d
}
fn verify_grid(before: Json, mut after: Json, count: Option<usize>) {
    let mut f = build(before.clone());
    let initial = f.revision();
    let a = f.body().clone();
    let n = a.parents[0].shape[2] - 1;
    if let Some(expected) = count {
        assert_eq!(n, expected);
    }
    assert_ne!(n, build(after.clone()).body().parents[0].shape[2] - 1);
    f.edit_station(after.clone()).unwrap();
    let b = f.body();
    assert_eq!(a.boundary_regions, b.boundary_regions);
    assert_eq!(a.interfaces, b.interfaces);
    assert_eq!(a.embedded_edges, b.embedded_edges);
    assert_eq!(a.parents.len(), b.parents.len());
    for (p, q) in a.parents.iter().zip(&b.parents) {
        assert_eq!(
            (&p.id, p.shape, p.degrees, &p.knots),
            (&q.id, q.shape, q.degrees, &q.knots)
        );
        assert_ne!(p.controls, q.controls);
    }
    fields(&mut after).insert(PIN.into(), num(n as i64));
    assert_eq!(
        f.station_report()
            .unwrap()
            .field("condition")
            .unwrap()
            .text(),
        Ok("certified")
    );
    assert_eq!(&f.definition_body().unwrap(), b);
    let edited = f.revision();
    assert_eq!(build(after.clone()).revision(), edited);
    let mut g = reopen(&f).unwrap();
    g.edit_station(before).unwrap();
    assert_eq!(initial, g.revision());
    g.edit_station(after).unwrap();
    assert_eq!(edited, g.revision());
}
fn scaled(mut section: Json, scale: i64, h: i64) -> Json {
    fn grow(p: &mut Json, s: i64) {
        for e in array(get(p, "nurbs_entities")) {
            for point in array(get(e, "controls")) {
                for c in &mut array(point)[..2] {
                    *c = num(c.number::<i64>().unwrap() * s);
                }
            }
        }
    }
    if scale != 1 {
        *get(&mut section, "height_mm") = num(h * scale);
        grow(get(&mut section, "outer"), scale);
        for op in array(get(&mut section, "operations")) {
            array(get(op, "z_interval_mm"))[1] = num(h * scale);
            grow(op, scale);
        }
    }
    section
}
#[test]
fn disk_and_plate_keep_six_and_two_spans() {
    for (raw, h, n) in [
        (
            include_str!("../references/nurbs_profile_lineage_v2.recipe.json"),
            2,
            6,
        ),
        (include_str!("three_edge_replay/plate.json"), 10, 2),
    ] {
        for scale in [1, 2] {
            let s = scaled(parse(raw).unwrap(), scale, h);
            verify_grid(
                design(&s, scale * h, scale != 1),
                design(&s, scale * (h + 1), scale != 1),
                Some(n),
            );
        }
    }
}
#[test]
fn fifty_grid_preserving_edits_and_copies() {
    for (i, p) in profiles(35799).into_iter().enumerate() {
        for s in [1, 3] {
            let section = sketch(
                &rect("stock", s * i as i64, -s * p.height, s * p.a, s * p.b, None),
                &[],
                s * p.height,
            );
            let d = |h| design(&section, s * h, s != 1);
            let h = p.height + 2 * (p.a + p.b);
            verify_grid(d(h), d(2 * h), None);
        }
    }
}
#[test]
fn wrong_count_law_quality_or_replayed_body_is_atomic() {
    let section = sketch(&rect("stock", 0, 0, 5, 5, None), &[], 10);
    let mut f = build(line(&section, 10));
    let request = line(&section, 30);
    f.edit_station(request.clone()).unwrap();
    let old = f.revision();
    let auto = build(request.clone());
    let n = f.body().parents[0].shape[2] - 1;
    let mut payload = f.to_json();
    fields(get(get(&mut payload, "section"), "base"))
        .remove(PIN)
        .unwrap();
    assert!(NativeFeature::from_json(&payload).is_err());
    let mut payload = f.to_json();
    for k in ["body", "body_digest"] {
        *get(&mut payload, k) = auto.to_json().field(k).unwrap().clone();
    }
    assert!(NativeFeature::from_json(&payload).is_err());
    for bad in ["-1", "0", "1.5", "null", "4097", "18446744073709551615"] {
        let mut j = request.clone();
        fields(&mut j).insert(PIN.into(), parse(bad).unwrap());
        assert!(NativeFeature::compile_station("part".into(), j.clone()).is_err());
        assert!(f.edit_station(j).is_err());
        assert_eq!(old, f.revision());
    }
    let mut replace = request.clone();
    fields(&mut replace).insert(PIN.into(), num(n as i64 + 1));
    assert!(f.edit_station(replace).is_err());
    assert!(f
        .edit_station(line(&section, 1_000_000))
        .unwrap_err()
        .contains("condition proof"));
    assert_eq!(old, f.revision());
    for mut j in [line(&section, 10), turn(&profiles(0)[0], 20)] {
        fields(&mut j).insert(PIN.into(), num(n as i64));
        assert!(NativeFeature::compile_station("part".into(), j).is_err());
    }
}
