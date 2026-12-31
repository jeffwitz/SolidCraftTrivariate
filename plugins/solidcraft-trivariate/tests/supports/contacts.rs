//! The host may deliver evidence, but must never promote the result by itself.
use super::{placed_candidate, review_requested};
use serde_json::{Value, json};
use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};

fn history(scale: i32, shift: usize, x: i32, y: i32, r: i32, cut: i32, h: i32) -> String {
    let world = |mut v: [i32; 3]| {
        v.rotate_right(shift);
        v
    };
    let axis = world([0, 0, 1]);
    let base = world([x, y, 0]);
    let corner = world([x + cut * scale, y - 2 * r * scale, -scale]);
    let [l, w, t] = world([2 * r * scale, 4 * r * scale, (h + 2) * scale]);
    let stock = json!({"type":"cylinder","id":1,"base":base,"axis":axis,
        "radius":(scale*r).to_string(),"height":(h*scale).to_string(),"operation":"new_body",
        "suppressed":false,"body_names":["Stock"],"name":"Round"});
    let tool = json!({"type":"box","id":2,"corner":corner,"length":l.to_string(),"width":w.to_string(),
        "height":t.to_string(),"operation":"cut","body_names":["Stock"],"name":"Side","suppressed":false});
    let commands = [stock, tool].map(|f| json!({"command":"timeline.add","params":{"feature":f}}));
    json!({"omitted":[],"steps":commands.len(),"script":{"commands":commands}}).to_string()
}

use num_rational::BigRational as Q;

fn line_witness(detail: &str, x: i32, y: i32, r: i32, cut: i32) -> (bool, Q) {
    let v: Vec<_> = detail.split_ascii_whitespace().collect();
    let after = |token: &str, n: usize| {
        v[v.iter().position(|t| *t == token).unwrap() + n]
            .parse::<Q>()
            .unwrap()
    };
    let int = |a: i64| Q::from_integer(a.into());
    let px = after("point", 1) - int(x.into());
    let py = after("point", 2) - int(y.into());
    let radius2 = int(r.into()).pow(2);
    assert_eq!(px.pow(2) + py.pow(2), radius2);
    let at = int(cut.into());
    let origin = after("line", 2) - int(y.into());
    let end = after("line", 4) - int(y.into());
    for i in [1, 3] {
        assert_eq!(after("line", i) - int(x.into()), at);
    }
    let lower = after("root", 1);
    let upper = after("root", 2);
    assert!(lower > int(0) && lower < upper && upper < int(1));
    let reach = after("bound_mm2", 1);
    assert!(reach > int(0) && &reach * int(1_000_000_000_000) <= after("local_mm2", 1));
    // Both ends bracket a root on the same semicircle. The convex
    // squared distance to the chosen point takes its maximum at an end.
    let errors = [lower, upper].map(|t| {
        let ordinate = &origin + t * (&end - &origin);
        assert!(&ordinate * &py > int(0));
        assert!((&px - &at).pow(2) + (&py - &ordinate).pow(2) <= reach);
        ordinate.pow(2) + at.pow(2) - &radius2
    });
    assert!(&errors[0] * &errors[1] < int(0));
    (py > int(0), reach)
}

fn inspect(raw: &str, shift: usize, x: i32, y: i32, r: i32, cut: i32) {
    let before = raw.to_owned();
    let candidate = placed_candidate(raw, review_requested(&json!({})).unwrap())
        .unwrap_or_else(|e| panic!("{e}\n{raw}"));
    let meta = &candidate.info;
    let mut axes = ["X", "Y", "Z"];
    axes.rotate_left(shift);
    assert_eq!(meta["contact_axes"], json!(axes));
    assert_eq!(meta["displaced_contacts"], 2);
    for flag in ["host_verified", "analysis_admitted", "cad_operand_updated"] {
        assert_eq!(meta[flag], false)
    }
    let bound = meta["contact_bound_mm2"]
        .as_str()
        .unwrap()
        .parse::<Q>()
        .unwrap();
    let body = WideNurbsBody::from_json(&parse(&candidate.net).unwrap()).unwrap();
    body.validate_interface_orientation().unwrap();
    let Some(super::Evidence::Contacts(records)) = candidate.evidence.as_ref() else {
        panic!("expected a contact ledger");
    };
    let (mut signs, bounds): (Vec<_>, Vec<_>) = records
        .lines()
        .map(|d| line_witness(d, x, y, r, cut))
        .unzip();
    assert_eq!(bounds.into_iter().max(), Some(bound));
    signs.sort();
    assert_eq!(signs, [false, true]);
    let bundle = candidate.prepare(raw).unwrap();
    for (field, suffix) in [
        ("timeline", "timeline.json"),
        ("contacts", "contacts.txt"),
        ("body", "body.json"),
        ("step", "step"),
    ] {
        assert_eq!(bundle.reply[field], format!("review.{suffix}"));
    }
    assert_eq!(raw, before);
}

#[test]
fn explicit_movements_retain_both_root_witnesses_in_the_sketch_frame() {
    let mut seed = 0x9ab249u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed >> 16) as i32
    };
    for _ in 0..50 {
        let r = 17 + next() % 48;
        let h = 8 + next() % 29;
        let mut cut = r / 3 + next() % (r / 3);
        while ((r * r - cut * cut) as f64).sqrt().fract() == 0. {
            cut += 1
        }
        let shift_x = next() % 51 - 26;
        let shift_y = next() % 83 - 15;
        for (shift, s, x, y) in [
            (0, 1, 0, 0),
            (1, 3, shift_x, shift_y),
            (2, 5, -shift_y, shift_x),
        ] {
            let raw = history(s, shift, x, y, r, cut, h);
            inspect(&raw, shift, x, y, s * r, s * cut)
        }
    }
}

#[test]
fn exact_exports_need_no_record_and_workflows_do_not_mix() {
    assert!(review_requested(&json!({})).unwrap());
    for strict in [
        json!({"review_contacts":false}),
        json!({"build_placed":true}),
        json!({"build_placed":false}),
        json!({"build_columns":true}),
    ] {
        assert!(!review_requested(&strict).unwrap());
    }
    assert!(review_requested(&json!({"review_contacts":true})).unwrap());
    for bad in [
        json!({"review_contacts":"true"}),
        json!({"review_contacts":true,"build_placed":true}),
        json!({"review_contacts":true,"build_columns":true}),
    ] {
        assert!(review_requested(&bad).is_err());
    }
    let raw = history(1, 0, 1, 2, 30, 18, 12);
    let primary = placed_candidate(&raw, false).unwrap();
    let review = placed_candidate(&raw, true).unwrap();
    assert!(review.evidence.is_none());
    assert_eq!(primary.net, review.net);
    assert_eq!(primary.info, review.info);
    assert_eq!(
        review.prepare(&raw).unwrap().reply["body"],
        "placed.body.json"
    );
    let offset = history(1, 0, 1, 2, 30, 20, 12);
    assert_eq!(
        placed_candidate(&offset, false).err().unwrap(),
        "host review requires undisplaced contacts"
    );
    let mut bad: Value = serde_json::from_str(&offset).unwrap();
    bad["script"]["commands"][0]["params"]["feature"]["radius"] = json!("-1");
    assert!(placed_candidate(&bad.to_string(), true).is_err());
}
