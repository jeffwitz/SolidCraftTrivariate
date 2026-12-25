#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/column_weights.rs"]
mod weights;
use data::{circle, oracle::checked_moments, rect, sketch};
use solidcraft_trivariate::{
    json::{self, Json},
    section_patches::columns::{aligned_layered_section, normalize_clocks},
};
use std::f64::consts::PI;

const SOURCE: &str = include_str!("regressions/external_overlay/1_aligned_plate_one_bore.json");
const BALANCED: &str =
    include_str!("regressions/external_overlay/1_aligned_plate_one_bore__alternating_arcs.json");
#[test]
fn explicit_copy_preserves_source() {
    let source = json::parse(SOURCE).unwrap();
    let before = source.to_string();
    assert!(aligned_layered_section(&source).is_err());
    let (copy, changes) = normalize_clocks(&source).unwrap();
    assert_eq!(copy, json::parse(BALANCED).unwrap());
    assert_eq!(changes.len(), 2);
    for (change, id) in changes.iter().zip(["f2-e1", "f2-e3"]) {
        assert_eq!(change.operation_id, "f2-op");
        assert_eq!(change.entity_id, id);
        assert_eq!(change.lambda.to_string(), "1/2");
        assert_eq!(change.span_index, 0);
    }
    assert_eq!(normalize_clocks(&copy).unwrap(), (copy.clone(), vec![]));
    let b = aligned_layered_section(&copy).unwrap();
    weights::verify(&b.body);
    assert_eq!(before, source.to_string());
}

#[test]
fn unbalanced_products_and_bad_inputs() {
    // Change the clock of only one arc by a factor of two.
    let j = json::parse(&SOURCE.replace("[26,36,1],[40,72,2]", "[52,72,2],[160,288,8]")).unwrap();
    let before = j.to_string();
    assert_eq!(normalize_clocks(&j).unwrap(), (j.clone(), vec![]));
    assert!(aligned_layered_section(&j).is_err());
    assert_eq!(j.to_string(), before);
    let invalid = json::parse(&SOURCE.replace("[26,36,1]", "[26,36,0]")).unwrap();
    assert!(normalize_clocks(&invalid).is_err());
}

fn net(recipe: &Json) -> Vec<[i128; 3]> {
    let tool = &recipe.field("operations").unwrap().items().unwrap()[0];
    let entity = &tool.field("nurbs_entities").unwrap().items().unwrap()[0];
    entity
        .field("controls")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|p| std::array::from_fn(|i| p.items().unwrap()[i].number().unwrap()))
        .collect()
}

// Five distinct local values determine each cross product of two
// quadratic homogeneous polynomials. Use integer arithmetic directly.
fn identity(old: &Json, new: &Json) {
    let (a, b) = (net(old), net(new));
    assert_eq!((a.len(), b.len()), (9, 9));
    for i in 0..4 {
        for n in 0..=4 {
            let eval = |p: &[[i128; 3]], u: i128, v: i128| -> [i128; 3] {
                std::array::from_fn(|k| {
                    u * u * p[2 * i][k] + 2 * u * v * p[2 * i + 1][k] + v * v * p[2 * i + 2][k]
                })
            };
            let p = eval(&a, if i % 2 == 1 { 2 * (4 - n) } else { 4 - n }, n);
            let q = eval(&b, 4 - n, n);
            for k in 0..2 {
                assert_eq!(p[k] * q[2], q[k] * p[2])
            }
        }
    }
}

#[test]
fn composite_quadratics() {
    let mut state = 385241_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    for k in 0..50 {
        let (x, y, s, r, h) = (
            next(115) - 63,
            next(91) - 44,
            1 + next(3),
            4 + next(4),
            10 + next(5),
        );
        let d = next(13) - 6;
        let (w, b, c) = if k % 2 == 0 {
            (40, 30, [x + d * s, y])
        } else {
            (30, 40, [x, y + d * s])
        };
        let j = sketch(
            &rect("stock", x, y, w * s, b * s, None),
            &[circle("bore", c, r * s, h * s)],
            h * s,
        );
        let (copy, changes) = normalize_clocks(&j).unwrap();
        assert_eq!(changes.len(), 2);
        for (m, (index, lo, hi)) in changes.iter().zip([(1, 1, 3), (3, 7, 10)]) {
            assert_eq!(m.span_index, index);
            assert_eq!(
                m.interval.clone().map(|v| v.to_string()),
                [lo.to_string(), hi.to_string()]
            );
            assert_eq!(m.lambda.to_string(), "1/2");
        }
        identity(&j, &copy);
        let answer = aligned_layered_section(&copy).unwrap_or_else(|e| panic!("{k}: {e}"));
        weights::verify(&answer.body);
        let v = checked_moments(&answer.body, true, |[u, v, _]| {
            (u - c[0] as f64).hypot(v - c[1] as f64) > (r * s) as f64
        })
        .unwrap()[0];
        let expect = (4800. - PI * (r * r) as f64) * (h * s * s * s) as f64;
        assert!((v / expect - 1.).abs() < 1e-8);
    }
}

#[test]
fn noncircular_chain_and_multiple_loops() {
    // An affine image preserves the projective clocks, but changes the
    // curvature and area. Repeat the test with two independent cycles.
    let stock = rect("plate", 0, 0, 45, 30, None);
    let mut recipe = sketch(
        &stock,
        &[
            circle("left", [-15, 0], 5, 12),
            circle("right", [15, 0], 5, 12),
        ],
        12,
    );
    let Json::Object(root) = &mut recipe else {
        unreachable!()
    };
    let Json::Array(ops) = root.get_mut("operations").unwrap() else {
        unreachable!()
    };
    let Json::Object(op) = &mut ops[0] else {
        unreachable!()
    };
    let Json::Array(entities) = op.get_mut("nurbs_entities").unwrap() else {
        unreachable!()
    };
    let Json::Object(entity) = &mut entities[0] else {
        unreachable!()
    };
    let Json::Array(p) = entity.get_mut("controls").unwrap() else {
        unreachable!()
    };
    for h in p {
        let Json::Array(v) = h else { unreachable!() };
        v[1] = Json::Number((v[1].number::<i64>().unwrap() * 2).to_string());
    }
    let (copy, changes) = normalize_clocks(&recipe).unwrap();
    assert_eq!(changes.len(), 4);
    assert_eq!(changes[0].operation_id, "left-op");
    assert_eq!(changes[2].operation_id, "right-op");
    identity(&recipe, &copy);
    let b = aligned_layered_section(&copy).unwrap();
    weights::verify(&b.body);
    let v = checked_moments(&b.body, true, |[x, y, _]| {
        (x + 15.).hypot(y / 2.) > 5. && (x - 15.).hypot(y) > 5.
    })
    .unwrap()[0];
    assert!((v / ((5400. - 75. * PI) * 12.) - 1.).abs() < 1e-8);
}
