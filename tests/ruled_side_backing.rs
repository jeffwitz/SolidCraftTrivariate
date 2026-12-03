#[allow(dead_code)]
#[path = "../examples/lateral_spline_cut_probe.rs"]
mod captured;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    exact::{bezier::Q, ruled_backing::recess_side_layer},
    nurbs_body::NurbsBody,
};
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i64) -> Q {
    Q::from_integer(a.into())
}
#[test]
fn construct_edited_side_backing_with_a_second_millimetre_for_the_floor() {
    let source = captured::prepared_fixture();
    let body = NurbsBody::from_json(source.field("body").unwrap()).unwrap();
    let ids: Vec<_> = body
        .parents
        .iter()
        .filter(|p| p.id.contains("z0_12"))
        .map(|p| p.id.clone())
        .collect();
    let band = [r(7, 13), r(23, 39), r(38, 39), r(1, 1)];
    let result = recess_side_layer(&body, &ids, 0, &q(40), &q(2), band).unwrap();
    assert_eq!(result.supports.len(), 2);
    assert_eq!(result.ramps.len(), 4);
    assert_eq!(body.parents.len(), result.body.parents.len());
    let mut changed = 0;
    for (old, new) in body.parents.iter().zip(&result.body.parents) {
        assert_eq!(old.id, new.id);
        if old != new {
            changed += 1;
            for u in [r(0, 1), r(1, 3), r(1, 1)] {
                for w in band {
                    assert_eq!(
                        old.evaluate([u, r(1, 1), w]).unwrap().point,
                        new.evaluate([u, r(1, 1), w]).unwrap().point
                    );
                }
            }
        }
    }
    assert_eq!(changed, 4);
    for id in result.supports {
        let p = result.body.parent(&id).unwrap();
        for (z, w) in [(2, band[1]), (19, band[2])] {
            let h = p.evaluate([r(1, 2), r(0, 1), w]).unwrap().point;
            assert_eq!(h[0], q(38));
            assert_eq!(
                h[2],
                Q::new(z.into(), if z == 2 { 1.into() } else { 2.into() })
            );
        }
    }
}
