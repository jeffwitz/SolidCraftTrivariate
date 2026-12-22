//! Endpoint-only and chord checks would accept these invalid inputs.
use super::*;

fn items(value: &mut Json) -> &mut Vec<Json> {
    let Json::Array(values) = value else {
        panic!("expected a list")
    };
    values
}

#[test]
fn non_affine_abscissa_and_hidden_contact() {
    let part = twin();
    for p in COPIES {
        let (base, mut req) = inputs(&part, p, STRONG);
        let edge = &mut items(fields(&mut req.profile).get_mut("nurbs_entities").unwrap())[0];
        let c = &mut items(fields(edge).get_mut("controls").unwrap())[1];
        let x = &mut items(c)[0];
        *x = Json::Number((x.number::<i64>().unwrap() + p.scale).to_string());
        assert_eq!(
            NativeFeature::compile_orthogonal_crossing(part.id("body"), base, req).unwrap_err(),
            "crossing requires an affine abscissa on each graph"
        );
        // Both ends are 4 units above the stock base. The low rail meets
        // that base at its midpoint (h=28, m=3) and crosses it for h=29.
        for side in [28, 29] {
            assert_eq!(
                compile(&part, p, Bends { side, ..STRONG }).unwrap_err(),
                "strict crossing rail order not certified"
            );
        }
    }
}

#[test]
fn floor_inside_bow_or_bad_shape_leaves_revision_unchanged() {
    let part = twin();
    for p in COPIES {
        let f = compile(&part, p, STRONG).unwrap();
        let start = f.revision();
        let unit = f.design_rows().unwrap()[1].ticks[0] / part.depth as i128;
        // A straight back at y=10 clears a floor at 10.5, but the bowed
        // back reaches 10.6. Even a single interior contact is forbidden.
        for t in [105, 106] {
            let ticks = unit * t / 10;
            assert!(part
                .compile(p)
                .unwrap()
                .with_design_lengths(1, &[ticks])
                .is_ok());
            assert_eq!(
                f.with_design_lengths(1, &[ticks]).unwrap_err(),
                "strict crossing rail order not certified"
            );
            assert_eq!(f.revision(), start);
        }
        // The narrow unit-wide slab starts where the upper rail has a
        // nonzero slope. Its straight counterpart passes at ratio 50.
        let height = (50 + i128::from(part.side[3])) * unit;
        assert!(part
            .compile(p)
            .unwrap()
            .with_design_lengths(0, &[height])
            .is_ok());
        assert_eq!(
            f.with_design_lengths(0, &[height]).unwrap_err(),
            "orthogonal span fails closed shape bound"
        );
        assert_eq!(f.revision(), start);
        let (mut stale, _) = inputs(&part, p, Bends { wall: 2, ..STRONG });
        // Same chord endpoints and identities, different interior controls.
        let mut saved = f.to_json();
        let section = fields(fields(&mut saved).get_mut("section").unwrap())
            .get_mut("base")
            .unwrap();
        let original = items(fields(section).get_mut("operations").unwrap());
        let altered = items(fields(&mut stale).get_mut("operations").unwrap());
        fields(&mut original[0]).insert(
            "nurbs_entities".into(),
            altered[0].field("nurbs_entities").unwrap().clone(),
        );
        assert_eq!(
            NativeFeature::from_json(&saved).unwrap_err(),
            "compiled orthogonal crossing revision mismatch"
        );
        assert_eq!(f.revision(), start);
    }
}
