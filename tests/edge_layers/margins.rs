use super::*;
use num_traits::ToPrimitive;
use solidcraft_trivariate::section_patches::{
    floor_history::FloorRound,
    solidcraft_columns::{Construction, FinishRoute},
};

const RIMS: &str = include_str!("../regressions/edge_layers/crossing_margins.export.json");
const OUTER: &str = include_str!("../regressions/edge_layers/crossing_outer.export.json");

#[test]
fn finishes_across_synchronized_partial_interfaces() {
    // One profile has a nonintegral scale ratio. Its pole must still
    // coincide with the adjacent material interval after normalization.
    for raw in [RIMS, OUTER] {
        let c = Construction::plan(&parse(raw).unwrap()).unwrap();
        let (_, bound) = c.description();
        assert!(bound.is_some());
        let p = c.place().unwrap();
        assert_eq!(p.route, FinishRoute::Layers);
        assert!(p.layer_contacts.unwrap().is_empty());
        p.body.validate_structure().unwrap();
        p.body.validate_interface_orientation().unwrap();
        let owns = |name: &str| {
            p.body
                .boundary_regions
                .iter()
                .any(|r| r.lineage.field("operation_id").and_then(|id| id.text()) == Ok(name))
        };
        for name in ["feature-1", "feature-2", "feature-3", "feature-4"] {
            assert!(owns(name));
        }
    }
}

fn edge(a: &str, b: &str, point: [i128; 3], d: i128, kind: &str) -> FloorRound {
    let key = if kind == "fillet" {
        "radius"
    } else {
        "distance"
    };
    let spec = format!(
        r#"{{"type":"{kind}","id":2,"overflow":"keep_edges","turn":"auto","{key}":"{d} mm","edge_names":["F1:{a}|F1:{b}"],"edges":[{point:?}]}}"#
    );
    let commands = [r#"{"id":1,"type":"box","operation":"new_body"}"#, &spec]
        .map(|f| format!(r#"{{"command":"timeline.add","params":{{"feature":{f}}}}}"#));
    let text = format!(r#"{{"script":{{"commands":[{}]}}}}"#, commands.join(","));
    FloorRound::split(&parse(&text).unwrap())
        .unwrap()
        .unwrap()
        .1
}

#[test]
fn seeded_margins_keep_the_original_clock_and_match_the_analytic_profile() {
    let mut state = 0x5ca7_30aa_u32;
    let mut next = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        i128::from(state >> 8)
    };
    for j in 0..50usize {
        let mut b = body(BOX);
        let t = Ratio::new(1 + next() % 39, 40).unwrap();
        let scale = 1 + next() % 9;
        let shift: [i128; 3] = std::array::from_fn(|_| next() % 500 - 250);
        let index = |k: usize| (j + k) % 3;
        let axes = ['x', 'y', 'z'];
        let high = [j & 1 != 0, false, j & 2 != 0];
        let sign = |k: usize| if high[k] { 1 } else { -1 };
        let name = |k: usize| format!("{}{}", if high[k] { '+' } else { '-' }, axes[index(k)]);
        let move_point = |x: [i128; 3]| {
            let mut u = shift;
            for k in 0..3 {
                u[index(k)] += x[k] * scale;
            }
            u
        };
        let witness = move_point([
            if high[0] { 60 } else { 0 },
            20,
            if high[2] { 30 } else { 0 },
        ]);
        let d = scale * (1 + next() % 7);
        let kind = if j & 4 == 0 { "chamfer" } else { "fillet" };
        let e = edge(&name(0), &name(2), witness, d, kind);
        for p in &mut b.parents {
            for c in &mut p.controls {
                assert_eq!(c[3], 1);
                let q = move_point([c[0], c[1], c[2]]);
                c[..3].copy_from_slice(&q);
            }
            *p = p.insert_knot(0, t, 1).unwrap();
        }
        let old = b.clone();
        let v = e.analysis_layers(&b, 2).unwrap();
        assert_eq!(b, old);
        assert!(v.singular_vertices.is_empty());
        assert_eq!(v.body.parents.len(), 2);
        let patch = v
            .body
            .boundary_regions
            .iter()
            .find(|r| r.lineage.field("operation_id").and_then(|s| s.text()) == Ok("feature-2"))
            .unwrap();
        let p = &v.body.parents[1];
        assert_eq!(p.knots[0], b.parents[0].knots[0]);
        assert_eq!(patch.region.parent_id, p.id);
        assert_eq!(patch.region.axis, 2);
        let at = Ratio::new(if high[0] { 1 } else { 3 }, 4).unwrap();
        let u = p
            .evaluate([t, at, if high[2] { Ratio::one() } else { Ratio::zero() }])
            .unwrap()
            .point;
        let inset = |k: usize| {
            (witness[index(k)] as f64 - u[index(k)].to_f64().unwrap()) * sign(k) as f64 / d as f64
        };
        let [a, b] = [inset(0), inset(2)];
        assert!(a > 0. && a < 1. && b > 0. && b < 1.);
        let measure = if kind == "fillet" {
            (a - 1.).powi(2) + (b - 1.).powi(2)
        } else {
            a + b
        };
        assert!((measure - 1.).abs() < 1e-11);
    }
}

#[test]
fn no_margin_overreach_or_replacement_on_refusal() {
    let mut source = body(BOX);
    source.parents[0] = source.parents[0]
        .insert_knot(0, Ratio::new(1, 2).unwrap(), 1)
        .unwrap();
    let before = source.to_json();
    let valid = edge("-x", "-z", [0, 10, 0], 2, "fillet");
    assert!(valid.analysis_layers(&source, 2).is_ok());
    assert!(valid.analysis_layers(&source, 1).is_err());
    for stale in [
        edge("-x", "-z", [1, 10, 0], 2, "fillet"),
        edge("-x", "+z", [0, 10, 0], 2, "fillet"),
        edge("-x", "-z", [0, -1, 0], 2, "chamfer"),
        edge("-x", "-z", [0, 10, 0], 31, "fillet"),
    ] {
        assert!(stale.analysis_layers(&source, 2).is_err());
        assert_eq!(source.to_json(), before);
    }
}
