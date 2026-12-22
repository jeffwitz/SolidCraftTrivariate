//! Pre-diagram reference: the 45 placed library exports and 13 CLI runs
//! captured before changing 69cddc01. Only the STEP timestamp is volatile.
use super::*;
use solidcraft_trivariate::digest::sha256_hex;
use std::collections::BTreeMap;

fn digest(text: &str) -> String {
    sha256_hex(text.as_bytes())["sha256:".len()..].to_string()
}

fn compare(expected: &mut BTreeMap<&str, (&str, &str)>, name: &str, solid: Certified) {
    let (native, step) = expected.remove(name).unwrap();
    let saved = solid.body().to_json().to_string();
    assert_eq!(digest(&saved), native, "native body: {name}");
    let reopened = NurbsBody::from_json(&parse(&saved).unwrap()).unwrap();
    let mut text = reopened.export_step().unwrap();
    let start = text.find("\nFILE_NAME('").unwrap();
    let stamp = start + text[start..].find("','").unwrap() + 3;
    let end = stamp + text[stamp..].find('\'').unwrap();
    assert_eq!(end - stamp, "YYYY-MM-DDThh:mm:ssZ".len());
    text.replace_range(stamp..end, "TIME");
    assert_eq!(digest(&text), step, "STEP: {name}");
}

#[test]
#[ignore = "byte-level replay of 58 pre-diagram exports"]
fn pre_diagram_exports() {
    let mut expected = BTreeMap::new();
    for row in include_str!("first_hit_replay.sha256").lines() {
        let fields: Vec<_> = row.split_whitespace().collect();
        assert_eq!(fields.len(), 3);
        assert!(expected.insert(fields[0], (fields[1], fields[2])).is_none());
    }
    for (i, p) in PLACEMENTS.into_iter().enumerate() {
        for mut part in [freeform(), oval(), round()] {
            let key = |kind| format!("{kind}-exit-cases/{}-{i}", part.name);
            compare(&mut expected, &key("side"), part.build(p).unwrap());
            part.slope = q(2);
            compare(&mut expected, &key("edge"), part.oblique(p).unwrap());
            compare(
                &mut expected,
                &key("vertex"),
                part.spatial(p, CUBE, CENTRAL.map(q)).unwrap(),
            );
        }
    }
    for (name, [x, y, z]) in [
        ("main", [1, -1, -2]),
        ("reverse", [9, -11, -20]),
        ("unequal", [10, -9, -20]),
        ("skew", [-11, -10, -20]),
        ("left", [-1, -1, -2]),
        ("opposite", [-1, 1, -2]),
        ("positive", [1, 1, -2]),
        ("flat-side", [4, 0, -3]),
        ("flat-edge", [1, 0, -2]),
        ("flat-opposite", [1, 0, -6]),
        ("flat-edge-a", [4, 0, -7]),
        ("flat-edge-b", [4, 0, -9]),
        ("skew-extra", [11, -9, -21]),
    ] {
        let solid = freeform()
            .single_spline()
            .spatial(BASE, CUBE, [-x, y, -z].map(q))
            .unwrap();
        compare(&mut expected, &format!("{name}/passage"), solid);
    }
    assert!(expected.is_empty());
}
