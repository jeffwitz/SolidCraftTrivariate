//! The old section builder rejected the complete rim for lack of real corners.
use super::{
    data::{array, fields, oracle::*},
    regular_section, Json,
};
use solidcraft_trivariate::{json::parse, section_patches::NativeFeature};
use std::f64::consts::PI;
fn disk() -> Json {
    parse(include_str!(
        "../references/nurbs_profile_lineage_v2.recipe.json"
    ))
    .unwrap()
}
fn entity(j: &mut Json) -> &mut Json {
    &mut array(
        fields(fields(j).get_mut("outer").unwrap())
            .get_mut("nurbs_entities")
            .unwrap(),
    )[0]
}
// Axis-swapped, unequal semiaxes and nonuniform knot clocks test a
// mechanism based on the source spans, not recognition of circle data.
fn oval(mut j: Json, a: i64, b: i64, k: i64) -> Json {
    let e = fields(entity(&mut j));
    for p in array(e.get_mut("controls").unwrap()) {
        for (c, m) in array(p).iter_mut().zip([a, b]) {
            *c = Json::Number((c.number::<i64>().unwrap() * m).to_string());
        }
    }
    for i in [3, 4] {
        array(e.get_mut("knots").unwrap())[i] = Json::Number(k.to_string());
    }
    j
}
fn check(j: &Json, [cx, cy]: [i64; 2], a: i64, b: i64) {
    let [cx, cy, a, b] = [cx, cy, a, b].map(|x| x as f64);
    let section = regular_section(j).unwrap();
    assert!(section.within_limit());
    let body = section.unit_prism();
    body.validate_interface_orientation().unwrap();
    let m = checked_moments(body, true, |[x, y, _]| {
        ((x - cx) / a).hypot((y - cy) / b) < 1.
    })
    .unwrap();
    assert!(compare(m, [PI * a * b, cx, cy, 0.5]), "{m:?}");
    verify_domains(j, body);
}

// A source span can own several wall pieces (the curved skeleton may
// bisect it). Require a complete, disjoint, oriented tiling of each
// authored knot interval, not a particular number of charts.
fn verify_domains(j: &Json, body: &solidcraft_trivariate::nurbs_body::NurbsBody) {
    use num_rational::Ratio;
    let source = &j
        .field("outer")
        .unwrap()
        .field("nurbs_entities")
        .unwrap()
        .items()
        .unwrap()[0];
    let mut knots: Vec<_> = source
        .field("knots")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|x| Ratio::from_integer(x.number::<i64>().unwrap()))
        .collect();
    knots.dedup();
    let mut pieces = vec![vec![]; knots.len() - 1];
    let fraction = |x: &Json| {
        Ratio::new(
            x.field("numerator").unwrap().number::<i64>().unwrap(),
            x.field("denominator").unwrap().number::<i64>().unwrap(),
        )
    };
    for r in body.boundary_regions.iter().filter(|r| r.region.axis != 2) {
        let origin = r.lineage.field("source").unwrap_or(&r.lineage);
        assert_eq!(origin.field("sketch_entity_id"), source.field("id"));
        assert_eq!(origin.field("operation_id"), j.field("base_operation_id"));
        let d = r.metadata.field("source_domain").unwrap();
        assert_eq!(d.field("entity_id"), source.field("id"));
        let i = d
            .field("source_span_index")
            .unwrap()
            .number::<usize>()
            .unwrap();
        let pair = d.field("oriented_subinterval").unwrap().items().unwrap();
        assert_eq!(pair.len(), 2);
        pieces[i].push((fraction(&pair[0]), fraction(&pair[1])));
    }
    for (span, parts) in knots.windows(2).zip(&mut pieces) {
        parts.sort();
        let mut t = span[0];
        for &(a, b) in parts.iter() {
            assert_eq!(a, t);
            assert!(a < b);
            t = b;
        }
        assert_eq!(t, span[1]);
    }
}
#[test]
fn natural_seam_survives_station_reopen_and_step() {
    let design = |j: &Json| {
        parse(&format!(r#"{{"schema":"station_solid_v1","frame":null,"law":{{"kind":"extrusion","length":2,"section":{j}}}}}"#)).unwrap()
    };
    let j = disk();
    check(&j, [0, 0], 1, 1);
    for (j, area) in [
        (j.clone(), PI),
        (super::similarity(&j, 3, [-13, 2], true), 9. * PI),
    ] {
        let f = NativeFeature::compile_station("plate".into(), design(&j)).unwrap();
        let r = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(f.revision(), r.revision());
        verify_domains(&j, r.body());
        let step = r.export_feature_step().unwrap();
        assert!(compare(
            integrate(r.body(), None).unwrap(),
            [
                2. * area,
                if area == PI { 0. } else { -13. },
                if area == PI { 0. } else { 2. },
                1.
            ]
        ));
        if std::env::var_os("STATION_OCCT").is_some() {
            assert!(compare(
                integrate(r.body(), None).unwrap(),
                readback(&step).unwrap()
            ));
        }
    }
}
#[test]
fn generated_curved_rims() {
    let mut seed = 0x5e241c3eu64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = 12 + i;
        let b = a + ((seed >> 32) % 7) as i64 - 3;
        let j = oval(disk(), a, b, 1 + i % 2);
        check(&j, [0, 0], a, b);
        check(
            &super::similarity(&j, 2, [7, -5], true),
            [7, -5],
            2 * b,
            2 * a,
        );
    }
}
#[test]
fn malformed_seam_is_not_a_smooth_rim() {
    for mut j in [disk(), super::similarity(&disk(), 2, [7, -5], true)] {
        let p = array(fields(entity(&mut j)).get_mut("controls").unwrap());
        let c = &mut array(p.last_mut().unwrap())[0];
        *c = Json::Number((c.number::<i64>().unwrap() + 1).to_string());
        let before = j.to_string();
        assert!(regular_section(&j).is_err());
        assert_eq!(before, j.to_string());
    }
}
