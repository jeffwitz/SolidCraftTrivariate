use solidcraft_trivariate::{
    exact::bezier::Q,
    json::parse,
    section_patches::{NativeFeature, ThroughCut, ThroughCutRequest},
};
#[path = "regressions/bore_identity.rs"]
mod regression;

fn integer(n: i64) -> Q {
    Q::from_integer(n.into())
}

fn hole(name: &str, x: i64, y: i64, r: i64) -> ThroughCutRequest {
    ThroughCutRequest {
        cut: ThroughCut {
            contour: name.into(),
            operation_id: format!("cut-{name}"),
            entity: format!("edge-{name}"),
            centre: [integer(x), integer(y)],
            radius: integer(r),
        },
        sketch_feature: format!("sketch-{name}"),
        entities: vec!["edge".into()],
        upper: true,
    }
}

// The original 248f694d outline in the current sketch representation.
fn stock(x: i64, y: i64, s: i64, turn: usize, reversed: bool) -> NativeFeature {
    let point = |[a, b]: [i64; 2]| {
        if turn == 0 {
            [x + a * s, y + b * s]
        } else {
            [x - b * s, y + a * s]
        }
    };
    let mut vertices = [[-24, -16], [24, -16], [24, 16], [-24, 16]].map(point);
    let mut entities = ["west-base", "east", "north", "west"];
    if reversed {
        vertices.reverse();
        entities.reverse();
        entities.rotate_left(1);
    }
    vertices.rotate_left(turn);
    entities.rotate_left(turn);
    let recipe=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"base","outer":{{"id":"outline","vertices":{vertices:?},"entity_ids":{entities:?}}},"operations":[],"height_mm":{}}}"#,6*s)).unwrap();
    NativeFeature::new("plate".into(), recipe).unwrap()
}

// The independently specified analytic circle is only a check after identity
// resolution. A radial match must never supply a missing identity.
fn verify(f: &NativeFeature, name: &str, x: i64, y: i64, radius: i64) {
    let op = format!("cut-{name}");
    let entity = format!("edge-{name}");
    let walls = f.through_wall_regions(&op, &entity).unwrap();
    let expected = format!("feature/{name}/wall");
    let actual = f
        .body()
        .boundary_regions
        .iter()
        .filter(|r| {
            r.feature == expected && r.lineage.field("role").unwrap().text() == Ok("through_wall")
        })
        .count();
    assert_eq!(walls.len(), actual);
    assert!(actual >= 4);
    for r in walls {
        assert_eq!(r.feature, expected);
        let parent = f.body().parent(&r.region.parent_id).unwrap();
        let domains = parent.domain().unwrap();
        for end in [0, 1] {
            let mut point = domains.map(|d| d[end]);
            point[r.region.axis] = domains[r.region.axis][usize::from(r.region.upper)];
            let p = parent.evaluate(point).unwrap().point;
            assert_eq!(
                (&p[0] - integer(x)).pow(2) + (&p[1] - integer(y)).pow(2),
                integer(radius).pow(2)
            );
        }
    }
}

#[test]
fn a_competing_cut_and_edits_do_not_steal_the_first_selection() {
    let mut f = stock(0, 0, 1, 0, false);
    f.through_cut(hole("primary", 0, 0, 6)).unwrap();
    let one = f.revision();
    verify(&f, "primary", 0, 0, 6);
    let mut duplicate = hole("primary", -15, 0, 2);
    duplicate.cut.contour = "distinct".into();
    assert!(f.through_cut(duplicate).is_err());
    let mut missing = hole("second", -15, 0, 2);
    missing.cut.entity = " ".into();
    assert!(f.through_cut(missing).is_err());
    assert_eq!(one, f.revision());
    f.through_cut(hole("second", -15, 0, 2)).unwrap();
    verify(&f, "primary", 0, 0, 6);
    verify(&f, "second", -15, 0, 2);
    let both = f.revision();
    let mut edited = NativeFeature::from_json(&parse(&both.0).unwrap()).unwrap();
    edited
        .edit_through_circle(
            "cut-primary",
            "edge-primary",
            [integer(2), integer(1)],
            integer(5),
        )
        .unwrap();
    verify(&edited, "primary", 2, 1, 5);
    verify(&edited, "second", -15, 0, 2);
    assert_eq!(edited.definition_body().unwrap(), *edited.body());
    let moved = edited.revision();
    assert_ne!(both, moved);
    assert!(edited
        .edit_through_circle(
            "cut-primary",
            "edge-primary",
            [integer(-15), integer(0)],
            integer(3)
        )
        .is_err());
    assert!(edited
        .edit_through_circle(
            "cut-second",
            "edge-primary",
            [integer(2), integer(1)],
            integer(5)
        )
        .is_err());
    assert!(edited
        .through_wall_regions("cut-second", "edge-primary")
        .is_err());
    assert_eq!(edited.revision(), moved);
    let reopened = NativeFeature::from_json(&parse(&moved.0).unwrap()).unwrap();
    verify(&reopened, "primary", 2, 1, 5);
    verify(&reopened, "second", -15, 0, 2);
    assert_eq!(f.revision(), both);
}

#[test]
fn seeded_edited_sources_survive_cyclic_reindexing_reversal_and_motion() {
    let mut seed = 0x5dc3d2c8_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let dx = (seed >> 32) as i64 % 7 - 3;
        let dy = (seed >> 48) as i64 % 5 - 2;
        let r = 3 + ((seed >> 24) as i64 % 5);
        for (x, y, s, turn) in [(i, 0, 1, 0), (-i - 17, 7, 2, 1)] {
            let mut f = stock(x, y, s, turn, i % 2 == 0);
            f.through_cut(hole("primary", x, y, 6 * s)).unwrap();
            verify(&f, "primary", x, y, 6 * s);
            let (a, b) = if turn == 0 {
                (x + dx * s, y + dy * s)
            } else {
                (x - dy * s, y + dx * s)
            };
            f.edit_through_circle(
                "cut-primary",
                "edge-primary",
                [integer(a), integer(b)],
                integer(s * r),
            )
            .unwrap();
            verify(&f, "primary", a, b, s * r);
            let copy = NativeFeature::from_json(&f.to_json()).unwrap();
            assert_eq!(f.revision(), copy.revision());
            verify(&copy, "primary", a, b, s * r);
        }
    }
}
