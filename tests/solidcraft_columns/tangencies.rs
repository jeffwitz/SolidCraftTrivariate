//! Exact or declared contacts must survive ordinary timeline replay.
//! These exports use the original sketch indices, including helpers.
use super::{parse, Json};
use solidcraft_trivariate::section_patches::solidcraft_columns::{Construction, GeometryReview};

const DOUBLE: &str = include_str!("../regressions/plane_partition/guided/link2equal.json");
const TRIPLE: &str = include_str!("../regressions/plane_partition/guided/link3flat.json");

fn field<'a>(input: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(obj) = input else {
        panic!("expected object")
    };
    obj.get_mut(key).unwrap()
}

fn items(input: &mut Json) -> &mut Vec<Json> {
    let Json::Array(v) = input else {
        panic!("expected array")
    };
    v
}

fn sketch(input: &mut Json) -> &mut Json {
    let command = &mut items(field(field(input, "script"), "commands"))[1];
    field(field(field(command, "params"), "feature"), "sketch")
}

fn contact_body(input: &Json, expected: usize) -> Json {
    let saved = input.clone();
    let result = Construction::plan(input)
        .unwrap()
        .review_geometry()
        .unwrap();
    let GeometryReview::Transition(v) = result else {
        panic!("missing transition proof")
    };
    assert_eq!(&saved, input);
    assert_eq!(v.declarations.len(), expected);
    assert!(v.declarations.iter().all(|d| d.exact));
    assert!(v.changes.is_empty());
    assert_eq!(v.isolated.len(), 2 * expected);
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
    v.body.to_json()
}

#[test]
fn shared_guide_does_not_bow_adjacent_partial_separators() {
    // The old layout moved one end of a shared wall on one side only.
    let mut input = parse(DOUBLE).unwrap();
    let before = contact_body(&input, 4);
    let s = sketch(&mut input);
    let curves = items(field(s, "curves"));
    curves.insert(
        0,
        parse(r#"{"type":"line","a":1,"b":2,"id":"helper","construction":true}"#).unwrap(),
    );
    for c in items(field(s, "constraints")) {
        let a = c.field("a").unwrap().number::<usize>().unwrap();
        let b = c.field("b").unwrap().number::<usize>().unwrap();
        *field(c, "a") = Json::Number((b + 1).to_string());
        *field(c, "b") = Json::Number((a + 1).to_string());
    }
    items(field(s, "constraints")).reverse();
    assert_eq!(before, contact_body(&input, 4));
    contact_body(&parse(TRIPLE).unwrap(), 8);
}

#[test]
fn contradictory_or_missing_guides_refuse_before_a_body_is_returned() {
    for (n, reason) in [
        "missing tangent curve",
        "self tangent constraint",
        "declared tangency disagrees",
        "ambiguous tangent curve",
    ]
    .into_iter()
    .enumerate()
    {
        let mut input = parse(DOUBLE).unwrap();
        let s = sketch(&mut input);
        let constraints = items(field(s, "constraints"));
        match n {
            0 => *field(&mut constraints[0], "b") = Json::Number("999".into()),
            1 => *field(&mut constraints[0], "b") = Json::Number("0".into()),
            2 => *field(&mut items(field(s, "curves"))[4], "r") = Json::Number("25".into()),
            _ => {
                let v = items(field(s, "curves"));
                *field(&mut v[5], "id") = Json::String("l5".into());
            }
        }
        let saved = input.clone();
        let e = Construction::plan(&input)
            .unwrap()
            .review_geometry()
            .err()
            .expect("invalid contact");
        assert!(e.contains(reason), "{e:?} expected {reason}");
        assert_eq!(input, saved);
    }
}

#[test]
fn an_unresolved_temporary_grid_still_requires_exact_restored_spans() {
    use solidcraft_trivariate::section_patches::certify_vertex_spans;
    let input = parse(include_str!(
        "../regressions/plane_partition/guided/link2rational.json"
    ))
    .unwrap();
    let saved = input.clone();
    let GeometryReview::Transition(v) = Construction::plan(&input)
        .unwrap()
        .review_geometry()
        .unwrap()
    else {
        panic!("missing restored body")
    };
    assert_eq!(saved, input);
    assert_eq!(v.declarations.len(), 4);
    assert!(v.declarations.iter().all(|d| d.exact));
    assert_eq!(v.changes.len(), 4);
    assert_eq!(v.isolated.len(), 8);
    assert_eq!(
        certify_vertex_spans(&v.body).unwrap().len(),
        v.isolated.len()
    );
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
}
