use solidcraft_trivariate::{
    json::parse,
    nurbs_body::WideNurbsBody,
    section_patches::{columns::placed_cells_wide, solidcraft_columns::ColumnFrame},
};

const BLOCK: &str =
    include_str!("regressions/closed_arc_columns/cases/horizontal_hole.export.json");
const BRACKET: &str =
    include_str!("regressions/closed_arc_columns/cases/bracket_L_with_horizontal_hole.export.json");
fn build(history: &str) -> WideNurbsBody {
    let input = parse(history).unwrap();
    let snapshot = input.clone();
    let (frame, local) = ColumnFrame::align(&input).unwrap();
    let (answer, contacts) = placed_cells_wide(&local, None).unwrap();
    assert!(contacts.is_empty());
    assert_eq!(input, snapshot);
    let mut body = answer.body;
    frame.restore(&mut body);
    body.validate_structure().unwrap();
    body.validate_interface_orientation().unwrap();
    assert_eq!(
        WideNurbsBody::from_json(&parse(&body.to_json().to_string()).unwrap()).unwrap(),
        body
    );
    body
}

#[test]
fn horizontal_block_and_bracket() {
    for input in [BLOCK, BRACKET] {
        let body = build(input);
        let mut witnessed = 0;
        for region in &body.boundary_regions {
            let owner = if input == BLOCK {
                "feature-2"
            } else {
                "feature-3"
            };
            if region.lineage.field("operation_id").and_then(|v| v.text()) != Ok(owner) {
                continue;
            }
            let p = body.parent(&region.region.parent_id).unwrap();
            let r = &region.region;
            for i in [0, 1] {
                let mut values = r.domain.iter().map(|d| d[i]);
                let uvw = std::array::from_fn(|j| {
                    if j == r.axis {
                        if r.upper {
                            solidcraft_trivariate::constraint_system::Ratio::one()
                        } else {
                            solidcraft_trivariate::constraint_system::Ratio::zero()
                        }
                    } else {
                        values.next().unwrap()
                    }
                });
                let [x, y, z] = p.evaluate(uvw).unwrap().point;
                let q = |a: i128| solidcraft_trivariate::exact::bezier::Q::from_integer(a.into());
                let (h, r, l) = if input == BLOCK {
                    (5, 2, 80)
                } else {
                    (35, 5, 8)
                };
                assert_eq!((y - q(25)).pow(2) + (z - q(h)).pow(2), q(r * r));
                assert!(x == q(0) || x == q(l));
                witnessed += 1;
            }
        }
        assert!(witnessed > 0);
    }
}

fn variant(k: usize, s: i32, sign: i32) -> String {
    let mut origin = [-11, 13, 7];
    let mut dims = [80 * s, 50 * s, 10 * s];
    let mut start = [
        origin[0] + if sign < 0 { dims[0] } else { 0 },
        origin[1] + 25 * s,
        origin[2] + 5 * s,
    ];
    let mut a = [sign, 0, 0];
    for v in [&mut origin, &mut dims, &mut start, &mut a] {
        v.rotate_right(k)
    }
    format!(
        r#"{{"commands":[{{"command":"timeline.add","params":{{"feature":{{"type":"box","corner":{origin:?},"length":"{}","width":"{}","height":"{}","operation":"new_body","id":1,"suppressed":false,"name":"A","body_names":["Body1"]}}}}}},{{"command":"timeline.add","params":{{"feature":{{"type":"cylinder","base":{start:?},"axis":{a:?},"radius":"{}","height":"{}","operation":"cut","id":2,"suppressed":false,"name":"B","body_names":["Body1"]}}}}}}]}}"#,
        dims[0],
        dims[1],
        dims[2],
        2 * s,
        80 * s
    )
}

#[test]
fn signed_permutations_preserve_the_cut() {
    for (k, sign, s) in [(0, 1, 1), (1, -1, 3), (2, 1, 2)] {
        let mut expected = build(BLOCK);
        for p in &mut expected.parents {
            for h in &mut p.controls {
                for (j, t) in [-11, 13, 7].into_iter().enumerate() {
                    h[j] = h[j] * i128::from(s) + t * h[3]
                }
                h[..3].rotate_right(k);
            }
        }
        let result = build(&variant(k, s, sign));
        assert_eq!(expected.interfaces, result.interfaces);
        for p in &expected.parents {
            let v = result.parent(&p.id).unwrap();
            assert_eq!(p.knots, v.knots);
            assert_eq!(p.shape, v.shape);
            for (a, b) in p.controls.iter().zip(&v.controls) {
                for j in 0..3 {
                    assert_eq!(a[j] * b[3], b[j] * a[3]);
                }
            }
        }
    }
}

#[test]
fn mixed_or_oblique_axes_need_a_spatial_intersection() {
    let s = variant(0, 1, 1);
    let oblique = s.replace("[1, 0, 0]", "[1, 1, 0]");
    assert!(ColumnFrame::align(&parse(&oblique).unwrap()).is_err());
    let mut both = parse(&s).unwrap();
    let mut commands = both.field("commands").unwrap().items().unwrap().to_vec();
    let y = parse(&variant(1, 1, 1)).unwrap();
    commands.push(y.field("commands").unwrap().items().unwrap()[1].clone());
    both = solidcraft_trivariate::json::object([(
        "commands",
        solidcraft_trivariate::json::Json::Array(commands),
    )]);
    assert!(ColumnFrame::align(&both).is_err());
    let mut steps = both.field("commands").unwrap().items().unwrap().to_vec();
    steps.pop();
    steps.push(parse(r#"{"command":"timeline.add","params":{"feature":{"id":3,"suppressed":true,"type":"cylinder","axis":[0,0,1]}}}"#).unwrap());
    let suppressed = solidcraft_trivariate::json::object([(
        "commands",
        solidcraft_trivariate::json::Json::Array(steps),
    )]);
    assert_eq!(build(&suppressed.to_string()), build(&s));
}

#[test]
fn regenerated_join_preserves_single_identity() {
    fn replay(names: &str) -> String {
        BRACKET.replace(
            r#""operation": "join""#,
            &format!(r#""operation": "join","split_names":{names}"#),
        )
    }
    let history = replay(r#"["Body1"]"#);
    assert_ne!(history, BRACKET);
    assert_eq!(build(BRACKET), build(&history));
    for names in [r#"["other"]"#, r#"["Body1","other"]"#, "[]"] {
        let input = parse(&replay(names)).unwrap();
        let (_, local) = ColumnFrame::align(&input).unwrap();
        assert!(placed_cells_wide(&local, None).is_err());
    }
}

fn requested(source: &str, name: &str) -> String {
    source.replacen(
        r#""body_names":"#,
        &format!(r#""requested_body_names":[{name}],"body_names":"#),
        1,
    )
}

#[test]
fn active_stock_name_does_not_change_a_placed_cut() {
    // Preserve every rational control and owner through rotation,
    // rescaling and translation of a signed tool axis.
    let mut seed = 0x96a6cf63_u64;
    for i in 0..54 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let id = format!(r#""Part_{seed}""#);
        let raw = variant(i % 3, 1 + (seed >> 33) as i32 % 7, if i % 2 == 0 {1} else {-1})
            .replace(r#""Body1""#, &id)
            .replacen(r#""commands":"#, r#""about":{"version":"0.63.0","design":"Plate","format":"solidcraft/90","replay":"test"},"commands":"#, 1);
        let labelled = requested(&raw, &id);
        assert_ne!(raw, labelled);
        assert_eq!(build(&raw), build(&labelled));
    }
}

#[test]
fn a_named_stock_carries_its_bevel_and_rejects_an_aliased_output() {
    use solidcraft_trivariate::section_patches::solidcraft_columns::Construction;
    let raw = include_str!("regressions/edge_layers/beveled_boss.export.json");
    let named = requested(raw, r#""Body1""#);
    let load = |s: &str| {
        let input = parse(s).unwrap();
        let snapshot = input.clone();
        let result = Construction::plan(&input)
            .map_err(str::to_string)
            .and_then(|op| op.build());
        assert_eq!(snapshot, input);
        result
    };
    assert_ne!(named, raw);
    assert_eq!(load(raw).unwrap(), load(&named).unwrap());
    for stale in [
        requested(raw, r#""Sibling""#),
        requested(raw, r#""Body1","Sibling""#),
        named.replace("0.63.0", "0.52.0"),
        named.replace("solidcraft/90", "solidcraft/75"),
        named.replace("Body1", " "),
        named.replace(
            r#""operation": "join""#,
            r#""operation":"join","requested_body_names":["Body1"],"body_names":["Body1"]"#,
        ),
    ] {
        assert_ne!(stale, named);
        assert!(load(&stale).is_err());
    }
}
