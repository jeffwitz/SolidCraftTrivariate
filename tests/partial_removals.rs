//! Partial-depth removal footprints must lie strictly inside the stock.
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{native_body_rings, plan_conforming, plan_merged, NativeFeature},
};

const REFUSAL: &str = "section_partial_cut_not_certified_inside_stock";

fn refused(recipe: &Json) {
    assert_eq!(native_body_rings(recipe).err(), Some(REFUSAL));
    assert_eq!(plan_conforming(recipe).err(), Some(REFUSAL));
    assert_eq!(plan_merged(recipe).err(), Some(REFUSAL));
    assert_eq!(
        NativeFeature::new("id".into(), recipe.clone()).err(),
        Some(REFUSAL)
    );
}

fn transform(mut recipe: Json, turns: usize, k: i64, dx: i64, dy: i64) -> Json {
    let Json::Object(fields) = &mut recipe else {
        panic!()
    };
    let number = |x: i64| Json::Number(x.to_string());
    let scale = |v: &mut Json| *v = number(k * v.number::<i64>().unwrap());
    scale(fields.get_mut("height_mm").unwrap());
    let profile = |profile: &mut Json| {
        let Json::Object(fields) = profile else {
            panic!()
        };
        if let Some(Json::Array(z)) = fields.get_mut("z_interval_mm") {
            z.iter_mut().for_each(scale);
        }
        let Some(Json::Array(points)) = fields.get_mut("vertices") else {
            panic!()
        };
        for p in points {
            let coords = p.items().unwrap();
            let (mut x, mut y): (i64, i64) =
                (coords[0].number().unwrap(), coords[1].number().unwrap());
            for _ in 0..turns {
                (x, y) = (-y, x);
            }
            *p = Json::Array(vec![number(k * x + dx), number(k * y + dy)]);
        }
    };
    profile(fields.get_mut("outer").unwrap());
    let Some(Json::Array(ops)) = fields.get_mut("operations") else {
        panic!()
    };
    ops.iter_mut().for_each(profile);
    recipe
}

#[test]
fn partial_removals_require_strict_containment() {
    for source in [
        include_str!("regressions/partial_removals/notch_whole_side.json"),
        include_str!("regressions/partial_removals/notch_side.json"),
        include_str!("regressions/partial_removals/notch_corner.json"),
        include_str!("regressions/partial_removals/groove_mid_height.json"),
        include_str!("regressions/partial_removals/pocket_outside_stock.json"),
    ] {
        let corpus = parse(source).unwrap();
        let [case] = corpus.items().unwrap() else {
            panic!("expected one refusal")
        };
        assert_eq!(case.field("expected").unwrap(), &Json::Bool(false));
        let recipe = case.field("recipe").unwrap().clone();
        refused(&recipe);
        for turns in 1..=3 {
            refused(&transform(recipe.clone(), turns, 3, -107, 53));
        }
    }
}

#[test]
fn partial_removals_reject_previously_accepted_revision() {
    // Constructor output from 0d2f3c8c3. Its body digest is valid, yet
    // the body contains only 14,400 of the required 22,800 cubic mm.
    let old = parse(include_str!(
        "regressions/partial_removals/old_feature.json"
    ))
    .unwrap();
    assert_eq!(NativeFeature::from_json(&old).err(), Some(REFUSAL));
}

fn rectangle(left: i64, right: i64) -> Json {
    parse(&format!(
        r#"{{
        "family":"sketch_layers_v2","base_operation_id":"base","height_mm":12,
        "outer":{{"id":"outline","entity_ids":["a","b","c","d"],
            "vertices":[[0,0],[60,0],[60,40],[0,40]]}},
        "operations":[{{"id":"p","operation_id":"op","operation":"remove",
            "z_interval_mm":[6,12],"entity_ids":["e","f","g","h"],
            "vertices":[[{left},10],[{right},10],[{right},30],[{left},30]]}}]
    }}"#
    ))
    .unwrap()
}

#[test]
fn partial_removals_preserve_interior_pockets_and_reject_contact() {
    let mut seed = 0x7d5e_u32;
    for i in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let x = 10 + i64::from(seed % 10);
        let y = 40 + i64::from((seed >> 8) % 10);
        let moved = |r| transform(r, i % 4, 1 + (i % 3) as i64, -x, y);
        let recipe = moved(rectangle(x, y));
        let f = NativeFeature::new("id".into(), recipe).unwrap();
        let saved = f.revision().0;
        let restored = NativeFeature::from_json(&parse(&saved).unwrap()).unwrap();
        assert_eq!(restored.revision().0, saved);
        refused(&moved(rectangle(x, 60)));
    }
}
