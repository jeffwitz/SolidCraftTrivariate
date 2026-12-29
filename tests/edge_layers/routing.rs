use super::*;
use solidcraft_trivariate::section_patches::{
    floor_history::FloorRound,
    solidcraft_columns::{Construction, FinishRoute, Placement},
};

fn place(text: &str) -> Result<Placement, String> {
    let j = parse(text)?;
    Construction::plan(&j).map_err(str::to_owned)?.place()
}

fn run_edges(model: &WideNurbsBody, selections: &[Edge], radius: i128) {
    let fitted = fit(
        model,
        selections,
        Finish::Round,
        Ratio::new(radius, 1).unwrap(),
        512,
    )
    .unwrap();
    assert!(fitted.singular_vertices.is_empty());
    assert_eq!(
        fitted
            .origins
            .iter()
            .filter_map(|v| v.1)
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        selections.len()
    );
}

#[test]
fn the_default_constructor_keeps_compact_charts_and_curve_identity() {
    let vertical = include_str!("../regressions/edge_layers/design_fillet_vertical.export.json");
    let rim = include_str!("../regressions/edge_layers/design_fillet_rim.export.json");
    let floor = include_str!("../regressions/edge_layers/design_chamfer_floor.export.json");
    let mixed = include_str!("../regressions/edge_layers/design_chamfer_mixed.export.json");
    let placed = place(floor).unwrap();
    assert_eq!(placed.route, FinishRoute::Compact);
    let (source, finish) = FloorRound::split(&parse(floor).unwrap()).unwrap().unwrap();
    let b = Construction::plan(&source).unwrap().build().unwrap();
    assert_eq!(placed.body, finish.apply(&b).unwrap());
    for text in [vertical, rim, mixed] {
        let placed = place(text).unwrap();
        assert_eq!(placed.route, FinishRoute::Layers);
        assert!(placed.layer_contacts.unwrap().is_empty());
    }
    for bad in [
        vertical.replace("F2:side:l2", "F2:side:l1"),
        vertical.replace("F2:side:l2", "F2:side:l21"),
        vertical.replace("F2:side:l2", "F1:side:l2"),
        vertical.replace("F2:side:l2", "F2:side:l3"),
        vertical.replace("F2:side:l2", "F2:side:"),
        vertical.replace(
            "\"id\": 3, \"name\": \"Fillet1\"",
            "\"id\": 2, \"name\": \"Fillet1\"",
        ),
        rim.replace("F2:top", "F2:start"),
        rim.replace("F2:top", "F2:bottom"),
        floor.replace("F4:side:c1", "F4:side:c2"),
        floor.replace("F4:side:c1", "F4:side:c1/2"),
        mixed.replace("F1:+z|F4:side:c1", "F1:+z|F4:side:l1"),
    ] {
        assert!(place(&bad).is_err(), "accepted stale identity in {bad}");
    }
}

#[test]
fn sketch_witnesses_are_checked_after_resizing_and_translation() {
    let template = include_str!("../regressions/edge_layers/design_fillet_vertical.export.json");
    let mut seed = 0x9fe5a9_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for n in 0..50 {
        let dimensions = [18 + next() % 83, 17 + next() % 71, 9 + next() % 50];
        let r = 1 + next() % 6;
        let name = format!("l{}", 100 + n);
        let text = template
            .replace("40.0", &dimensions[0].to_string())
            .replace("25.0", &dimensions[1].to_string())
            .replace("12.7", &dimensions[2].to_string())
            .replace("6.35", &(dimensions[2] / 2).to_string())
            .replace("l2", &name)
            .replace("1 mm", &format!("{r} mm"));
        let (prefix, edit) = FloorRound::split(&parse(&text).unwrap()).unwrap().unwrap();
        let base = Construction::plan(&prefix).unwrap().build().unwrap();
        let view = edit.analysis_layers(&base, 32).unwrap();
        let edges = view
            .origins
            .iter()
            .filter_map(|(_, e)| *e)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(edges.len(), 1);
        let scale = 1 + next() % 6;
        let body = moved(base, scale, next() % 101 - 50, n);
        run_edges(&body, &edges.into_iter().collect::<Vec<_>>(), r * scale);
    }
}

#[test]
fn following_a_tangent_chain_twice_keeps_the_union_but_checks_both_picks() {
    let txt = include_str!("../regressions/edge_layers/join_fillet_then_1.export.json");
    let original = place(txt).unwrap();
    assert_eq!(original.route, FinishRoute::Layers);
    for pick in ["F2:-x", "F2:+x"] {
        let stale = txt.replace(&format!("F2:+z|{pick}"), "F2:+z|F2:+y");
        if stale != txt {
            assert!(place(&stale).is_err());
        }
    }
    let repeated = txt
        .replace("F2:+z|F2:-x", "F2:+z|F2:-y")
        .replace("[-16.0, 0.5, 16.0]", "[3.0, -13.0, 16.0]");
    assert!(place(&repeated).is_err());
    assert_eq!(original.body, place(txt).unwrap().body);
}

#[test]
fn misplaced_witness_cannot_change_a_finish_or_its_evidence() {
    let text = include_str!("../regressions/edge_layers/y_marche_aretes_verticales_R3.export.json");
    let candidate = place(text).unwrap();
    assert_eq!(candidate.route, FinishRoute::Layers);
    assert_eq!(candidate.layer_contacts.unwrap().len(), 2);
    let three = include_str!("../regressions/edge_layers/y_trois_chanfreins_un_coin.export.json");
    let candidate = place(three).unwrap();
    assert_eq!(candidate.route, FinishRoute::Layers);
    assert_eq!(
        planar_volume::volume(&candidate.body),
        num_rational::BigRational::from_integer(39726.into())
    );
}

#[test]
fn an_open_upright_history_uses_the_local_view_but_still_checks_every_pick() {
    let source = include_str!("../regressions/edge_layers/open_upright_chain.export.json");
    let placed = place(source).unwrap();
    assert_eq!(placed.route, FinishRoute::Layers);
    assert!(placed.layer_contacts.unwrap().is_empty());
    let (prefix, edit) = FloorRound::split(&parse(source).unwrap()).unwrap().unwrap();
    let sharp = Construction::plan(&prefix).unwrap().build().unwrap();
    let before = sharp.clone();
    let proof = edit.analysis_layers(&sharp, 4096).unwrap();
    assert_eq!(placed.body, proof.body);
    let selected = proof
        .origins
        .iter()
        .filter_map(|s| s.1)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(selected.len(), 2);
    let transform = moved(sharp.clone(), 2, 17, 2);
    let other = fit(
        &transform,
        &selected.into_iter().collect::<Vec<_>>(),
        Finish::Round,
        Ratio::new(3, 1).unwrap(),
        256,
    )
    .unwrap();
    assert_eq!(proof.origins, other.origins);
    let stale = source.replace("F2:-x", "F1:-x");
    assert_ne!(source, stale);
    assert!(place(&stale).is_err());
    assert_eq!(sharp, before);
}

#[test]
fn explicit_length_units_survive_dimension_edits_and_replay() {
    let source = include_str!("../regressions/edge_layers/y_trois_chanfreins_un_coin.export.json");
    // The host keeps the original mid-edge witnesses after resizing. They
    // are still on both named supports. No new nearest-face search is needed.
    let resize = |v: &str| source.replace(r#""length":"80.0""#, &format!(r#""length":"{v}""#));
    assert_ne!(resize("96 mm"), source);
    let native = place(&resize("96")).unwrap();
    let edited = resize("96 mm").replace("2 mm", "0,2 cm");
    let export = parse(&edited).unwrap();
    let before = export.clone();
    let placed = Construction::plan(&export).unwrap().place().unwrap();
    assert_eq!(native.body, placed.body);
    assert_ne!(native.body, place(source).unwrap().body);
    assert_eq!(export, before);
    for invalid in [
        "96 cm²", "96 mm mm", "96°", "d2", "96 + 1", "96 0", "9..6", "0/0", "mm",
    ] {
        assert!(place(&resize(invalid)).is_err(), "{invalid}");
    }
    let extrusion = include_str!("../regressions/edge_layers/design_fillet_vertical.export.json");
    let inches = extrusion.replace(r#""distance": "12.7""#, r#""distance": ".5 in""#);
    assert_ne!(inches, extrusion);
    assert_eq!(place(&inches).unwrap().body, place(extrusion).unwrap().body);
}

#[test]
fn metric_and_imperial_literals_have_one_exact_scale() {
    // All lengths are multiples of a tenth of an inch. Z, radius and
    // stock coordinates use distinct syntax. Never attach a unit to a normal.
    let mut seed = 0xb9d790_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 70 + 3) as i64
    };
    for n in 0..50 {
        let scale = next();
        let origin = [next() - 42, next() - 40, next() - 35].map(|x| x * scale);
        let mut axis = [0; 3];
        axis[n % 3] = 1;
        let r = next() * scale;
        let h = next() * scale;
        let script = |radius: String, height: String| {
            format!(
                r#"{{
            "omitted":[],"steps":1,"script":{{"commands":[{{"command":"timeline.add","params":{{"feature":{{
                "id":1,"body_names":["Body1"],"name":"Cylinder","suppressed":false,"type":"cylinder",
                "base":{origin:?},"axis":{axis:?},"operation":"new_body",
                "radius":"{radius}","height":"{height}"
            }}}}}}]}}
        }}"#
            )
        };
        let mm = script(format!("{}e-2", r * 254), format!("{}e-2", h * 254));
        let suffix = ["um", "µm", "μm", "nm", "mm", "cm", "m"][n % 7];
        let exponent = [1, 1, 1, 4, -2, -3, -5][n % 7];
        let annotated = script(
            format!("+{}e{exponent} {suffix}", r * 254),
            format!("{h}e-1 in"),
        );
        assert_eq!(place(&mm).unwrap().body, place(&annotated).unwrap().body);
        let bad = annotated.replace(&format!(r#""axis":{axis:?}"#), r#""axis":[0,0,"1 mm"]"#);
        assert!(place(&bad).is_err());
    }
}

#[test]
fn retain_captured_edge_stations_only_with_an_unambiguous_named_reference() {
    // These are actual parameter edits. The host retained the previous
    // picks, including the radius of the old bore and both old end corners.
    let pocket = include_str!("../regressions/edge_layers/resized-tool.export.json");
    let rim = include_str!("../regressions/edge_layers/resized-rim.export.json");
    for (saved, old, updated) in [
        (rim, "[40.0, 20.0, 20.0]", "[42.0, 20.0, 20.0]"),
        (pocket, "[60.0, ", "[64.0, "),
    ] {
        let direct = saved.replace(old, updated);
        assert_ne!(saved, direct);
        let before = parse(saved).unwrap();
        let body = Construction::plan(&before).unwrap().place().unwrap().body;
        assert_eq!(body, place(&direct).unwrap().body);
        assert_eq!(before, parse(saved).unwrap());
        assert!(place(&saved.replace("edge_refs", "absent")).is_err());
    }
    for bad in [
        rim.replace("[40.0, 20.0, 20.0]", "[40.0, 20.0, 19.0]"),
        rim.replace("[40.0, 20.0, 20.0]", "[30.0, 20.0, 20.0]"),
        rim.replace("F3:bottom", "F3:top"),
        pocket.replacen("[60.0, ", "[61.0, ", 1),
        pocket.replace("F2:+x", "F2:-x"),
    ] {
        assert!(place(&bad).is_err());
    }
}

#[test]
fn transported_named_edges_match_direct_picks_in_fifty_moved_frames() {
    let mut seed = 0x9be83_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 61) as i64
    };
    for n in 0..50 {
        let k = n % 3;
        let u = (k + 1) % 3;
        let v = (k + 2) % 3;
        let scale = 1 + next() % 6;
        let lo = [next() - 34, next() - 24, next() - 18].map(|x| x * scale);
        let lengths = [next(), next(), next()].map(|x| 2 * (x + 7) * scale);
        let hi: [i64; 3] = std::array::from_fn(|i| lo[i] + lengths[i]);
        let mut old = hi;
        old[u] += (1 + next()) * scale;
        if n % 2 == 0 {
            old[k] += 2 * lengths[k];
        }
        let mut tangent = [0; 3];
        tangent[k] = if n % 3 == 2 { -1 } else { 1 };
        let names = ["x", "y", "z"];
        let [l, w, h] = lengths;

        let export = |high: [i64; 3], direction: [i64; 3]| {
            let mut witness = lo;
            witness[k] = (lo[k] + high[k]) / 2;
            witness[u] = high[u];
            let (a, b) = (names[u], names[v]);
            format!(
                r#"{{"omitted":[],"steps":2,"script":{{"commands":[
                {{"command":"timeline.add","params":{{"feature":{{
                    "type":"box","body_names":["Body1"],"operation":"new_body",
                    "id":1,"name":"Stock","suppressed":false,"corner":{lo:?},
                    "length":"{l} mm","width":"{w} mm","height":"{h} mm"
                }}}}}},
                {{"command":"timeline.add","params":{{"feature":{{
                    "type":"chamfer","body":"Body1","id":2,"name":"Break","suppressed":false,
                    "distance":"{scale} mm","edge_names":["F1:+{a}|F1:-{b}"],
                    "edge_refs":[{{"dir":{direction:?},"min":{lo:?},"max":{high:?}}}],"edges":[{witness:?}]
                }}}}}}
            ]}}}}"#
            )
        };
        let direct = place(&export(hi, tangent)).unwrap();
        let recovered = place(&export(old, tangent)).unwrap();
        assert_eq!(direct.body, recovered.body);
        assert!(place(&export(old, [0; 3])).is_err());
    }
}

// The direction of a machining tool fixes the construction frame. These
// pockets deliberately use both named box walls and round-ended cuts.
fn slot_script(mut random: impl FnMut() -> i64, shift: usize, bevel: bool) -> String {
    let perm = |mut p: [i64; 3]| {
        p.rotate_left(shift);
        p
    };
    let [x, y, z] = std::array::from_fn(|_| (random() % 81) - 40);
    let s = 1 + random() % 7;
    let r = 3 + random() % 8;
    let a = 2 * (2 * r + random() % 13);
    let b = r + 3 + random() % 17;
    let d = 3 + random() % 8;
    let pt = |p: [i64; 3]| perm(std::array::from_fn(|i| [x, y, z][i] + s * p[i]));
    let block = |id, corner, lengths, op| {
        let [l, w, h] = perm(lengths).map(|p| s * p);
        let at = pt(corner);
        format!(
            r#"{{"type":"box","body_names":["Body1"],"operation":"{op}","id":{id},"name":"F{id}","suppressed":false,"corner":{at:?},"length":"{l}","width":"{w}","height":"{h}"}}"#
        )
    };
    let end = |id, x| {
        let base = pt([x, b, d]);
        let axis = perm([0, 0, 1]);
        format!(
            r#"{{"type":"cylinder","body_names":["Body1"],"operation":"cut","id":{id},"name":"F{id}","suppressed":false,"base":{base:?},"axis":{axis:?},"radius":"{}","height":"{}"}}"#,
            s * r,
            s * d
        )
    };
    let at = pt([a, b - r, d]);
    let axes = perm([0, 1, 2]);
    let dim = |i| ["x", "y", "z"][axes.iter().position(|&n| n == i).unwrap()];
    let edge = format!("F2:-{}|F2:-{}", dim(1), dim(2));
    let kind = if bevel {
        r#""type":"chamfer","distance""#
    } else {
        r#""type":"fillet","turn":"auto","overflow":"keep_edges","radius""#
    };
    let feats = [
        block(1, [0, 0, 0], [2 * a, 2 * b, 2 * d], "new_body"),
        block(2, [a / 2, b - r, d], [a, 2 * r, d], "cut"),
        end(3, a / 2),
        end(4, 3 * a / 2),
        format!(
            r#"{{{kind}:"{s} mm","body":"Body1","id":5,"name":"F5","suppressed":false,"edges":[{at:?}],"edge_names":["{edge}"]}}"#
        ),
    ];
    let commands = feats
        .map(|f| format!(r#"{{"command":"timeline.add","params":{{"feature":{f}}}}}"#))
        .join(",");
    format!(r#"{{"omitted":[],"steps":5,"script":{{"commands":[{commands}]}}}}"#)
}

#[test]
fn transforms_compact_faces_picks_and_geometry_in_the_same_frame() {
    let mut seed = 0x9fe5a9_u64;
    for n in 0..17 {
        let start = seed;
        let mut reference = None;
        for shift in 0..3 {
            seed = start;
            let source = slot_script(
                || {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    (seed >> 32) as i64
                },
                shift,
                n % 2 == 0,
            );
            let mut placed = place(&source).unwrap();
            assert_eq!(placed.route, FinishRoute::Compact);
            for parent in &mut placed.body.parents {
                for h in &mut parent.controls {
                    h[..3].rotate_right(shift);
                }
            }
            if let Some(expected) = &reference {
                assert_eq!(expected, &placed.body);
            } else {
                reference = Some(placed.body);
            }
            if n == 0 {
                let stale = source.replace("|F2:-", "|F2:+");
                assert!(place(&stale).is_err());
            }
        }
    }
}

#[path = "uprights.rs"]
mod uprights;
