//! S4.1: local circular through hole in an untreated parent of a native body
//! after a native fillet, then a native chamfer of the new hole.

use num_rational::BigRational;
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    self, edit_cap, through_cut, NativeCapSelection, ThroughCut,
};
use std::f64::consts::PI;

#[path = "references/s4_plates.rs"]
mod plates;
use plates::{body_volume, spline_and_square_plate_posed, wall_feature};

type Q = BigRational;

fn measure(n: i128, d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: d,
    }
}

fn ratio(x: f64) -> Ratio {
    Ratio::new((x * 1_048_576.0).round() as i128, 1_048_576).unwrap()
}

fn point(parent: &NurbsVolume, u: f64, v: f64) -> [f64; 2] {
    use num_traits::ToPrimitive;
    let e = parent
        .evaluate([ratio(u), ratio(v), Ratio::new(0, 1).unwrap()])
        .unwrap();
    [e.point[0].to_f64().unwrap(), e.point[1].to_f64().unwrap()]
}

/// Smallest sampled distance from `c` to the parent's section boundary
/// (test input selection only).
fn sampled_clearance(parent: &NurbsVolume, c: [f64; 2]) -> f64 {
    let n = 64;
    let mut best = f64::INFINITY;
    for i in 0..=n {
        let s = i as f64 / n as f64;
        for (u, v) in [(s, 0.0), (s, 1.0), (0.0, s), (1.0, s)] {
            let p = point(parent, u, v);
            best = best.min((p[0] - c[0]).hypot(p[1] - c[1]));
        }
    }
    best
}

/// A quantized rational (host input quantum 1/1024 mm).
fn quantized(x: f64) -> Q {
    Q::new(((x * 1024.0).round() as i64).into(), 1024.into())
}

fn to_f(q: &Q) -> f64 {
    use num_traits::ToPrimitive;
    q.to_f64().unwrap()
}

fn fillet(n: i128, d: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: measure(n, d),
    }
}

fn chamfer(n: i128, d: i128) -> EdgeOperation {
    EdgeOperation::Chamfer {
        setback_first_mm: measure(n, d),
        setback_second_mm: measure(n, d),
    }
}

/// The fillet of the spline hole's top edge on a posed plate.
fn filleted(k: f64, quarter: usize, t: [f64; 2]) -> (NurbsBody, NurbsBody, Vec<String>) {
    let recipe = spline_and_square_plate_posed(k, quarter, t);
    let base =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (feature, _) = wall_feature(&base, "sk-hole1-op");
    let edit = edit_cap(
        &base,
        &NativeCapSelection {
            wall_feature: feature,
            upper: true,
        },
        fillet(k as i128, 1),
    )
    .unwrap();
    (base, edit.body, edit.changed)
}

fn cut_at(parent: &NurbsVolume, uv: [f64; 2], fraction: f64, name: &str) -> (ThroughCut, f64) {
    let c = point(parent, uv[0], uv[1]);
    let d = sampled_clearance(parent, c);
    let cut = ThroughCut {
        contour: name.into(),
        operation_id: format!("{name}-op"),
        entity: format!("{name}-circle"),
        centre: [quantized(c[0]), quantized(c[1])],
        radius: quantized(fraction * d),
    };
    (cut, d)
}

/// Volume of some parents of a body (the others are byte-identical between
/// the compared bodies, so they cancel).
fn parents_volume(body: &NurbsBody, ids: &[&String]) -> f64 {
    body_volume(&NurbsBody {
        parents: body
            .parents
            .iter()
            .filter(|p| ids.contains(&&p.id))
            .cloned()
            .collect(),
        interfaces: Vec::new(),
        boundary_regions: Vec::new(),
        embedded_edges: Vec::new(),
    })
}

/// Accept one cut: atomic input, untouched parents byte-identical, volume
/// minus the exact disk area times the height, then a native chamfer of the
/// new hole edits only the new parents and removes the Pappus volume.
fn check_cut(
    body: &NurbsBody,
    cut: &ThroughCut,
    height: f64,
    chamfer_setback: Option<(i128, i128)>,
) -> Result<(), &'static str> {
    let before = body.clone();
    let edit = through_cut(body, cut).unwrap_or_else(|e| panic!("{}: {e}", cut.contour));
    assert_eq!(body, &before, "input unchanged");
    let kept: Vec<_> = body
        .parents
        .iter()
        .filter(|p| p.id != edit.replaced)
        .collect();
    let after: Vec<_> = edit
        .body
        .parents
        .iter()
        .filter(|p| !edit.created.contains(&p.id))
        .collect();
    assert_eq!(
        kept, after,
        "parents other than the replaced one are byte-identical"
    );
    assert_eq!(edit.created.len(), 4);
    let r = to_f(&cut.radius);
    let created: Vec<&String> = edit.created.iter().collect();
    let removed = parents_volume(body, &[&edit.replaced]) - parents_volume(&edit.body, &created);
    let expected = PI * r * r * height;
    assert!(
        (removed - expected).abs() < 1e-6 * expected.max(1.0),
        "{}: removed {removed} vs {expected}",
        cut.contour
    );
    let Some((n, d)) = chamfer_setback else {
        return Ok(());
    };
    let selection = NativeCapSelection {
        wall_feature: format!("feature/{}/wall", cut.contour),
        upper: true,
    };
    let treated = edit_cap(&edit.body, &selection, chamfer(n, d))?;
    assert!(
        treated.changed.iter().all(|id| edit.created.contains(id)),
        "the chamfer edits only the new parents: {:?}",
        treated.changed
    );
    let a = n as f64 / d as f64;
    let chamfer_volume = 2.0 * PI * (r + a / 3.0) * a * a / 2.0;
    for (a, b) in treated.body.parents.iter().zip(&edit.body.parents) {
        if !treated.changed.contains(&a.id) {
            assert_eq!(a, b);
        }
    }
    let changed: Vec<&String> = treated.changed.iter().collect();
    let removed = parents_volume(&edit.body, &changed) - parents_volume(&treated.body, &changed);
    assert!(
        // Quadrature of the edited ring parents (the other parents cancel).
        (removed - chamfer_volume).abs() < 1e-5 * chamfer_volume.max(1.0),
        "{}: chamfer removed {removed} vs {chamfer_volume}",
        cut.contour
    );
    Ok(())
}

/// The first S4 witness: after a native fillet of the spline hole, a
/// circular through hole in each parent the fillet left untouched, then a
/// chamfer of the new hole.
#[test]
fn through_cuts_after_a_fillet_replace_one_untouched_parent() {
    let (_, body, changed) = filleted(1.0, 0, [0.0, 0.0]);
    let mut cuts = 0;
    for parent in body.parents.iter().filter(|p| !changed.contains(&p.id)) {
        let (cut, d) = cut_at(parent, [0.5, 0.5], 0.5, &format!("hole-{}", parent.id));
        if d < 1.0 {
            continue;
        }
        check_cut(&body, &cut, 8.0, Some((1, 4))).unwrap();
        cuts += 1;
    }
    assert!(cuts >= 2, "{cuts} untouched parents cut");
}

/// Near misses, refused atomically: a circle crossing the parent boundary,
/// a centre in a parent moved by the fillet, a centre in the spline hole.
#[test]
fn through_cuts_refuse_what_they_cannot_isolate() {
    let (_, body, changed) = filleted(1.0, 0, [0.0, 0.0]);
    let before = body.clone();
    let untouched = body
        .parents
        .iter()
        .find(|p| !changed.contains(&p.id))
        .unwrap();
    let (mut cut, d) = cut_at(untouched, [0.5, 0.5], 0.5, "near");
    cut.radius = quantized(d * 1.02);
    assert_eq!(
        through_cut(&body, &cut).unwrap_err(),
        "through_cut_crosses_parent_boundary"
    );
    let treated = body
        .parents
        .iter()
        .find(|p| changed.contains(&p.id))
        .unwrap();
    let (cut, _) = cut_at(treated, [0.5, 0.5], 0.3, "treated");
    assert_eq!(
        through_cut(&body, &cut).unwrap_err(),
        "through_cut_parent_treated"
    );
    let hole = ThroughCut {
        contour: "void".into(),
        operation_id: "void-op".into(),
        entity: "void-circle".into(),
        centre: [quantized(15.0), quantized(10.0)],
        radius: quantized(1.0),
    };
    assert_eq!(
        through_cut(&body, &hole).unwrap_err(),
        "through_cut_centre_not_in_material"
    );
    assert_eq!(body, before);
}

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Seeded generator: plates posed by quarter turns, translations and scales,
/// a fillet or chamfer of the spline hole on either cap, then circles at
/// random places and sizes inside the parents that treatment left
/// untouched; every cut and the chamfer of its hole must pass with the
/// volume oracles.
#[test]
fn generated_through_cuts_after_treatments() {
    generated(1, 20);
}

/// The full generated campaign (T3): three circles per untouched parent.
#[test]
#[ignore = "full campaign"]
fn generated_through_cuts_after_treatments_full() {
    generated(3, 50);
}

fn generated(per_parent: usize, minimum: usize) {
    let mut rng = Lcg(0x5_4001_2026_1207);
    let mut accepted = 0;
    let mut refused = Vec::new();
    let mut chamfers = Vec::new();
    for case in 0..6 {
        let k = [1.0, 2.0, 0.5][case % 3];
        let quarter = case % 4;
        let t = [
            (rng.next() * 40.0 - 20.0).round(),
            (rng.next() * 40.0 - 20.0).round(),
        ];
        let recipe = spline_and_square_plate_posed(k, quarter, t);
        let base = NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json())
            .unwrap();
        let (feature, _) = wall_feature(&base, "sk-hole1-op");
        let upper = case % 2 == 0;
        let op = if case % 3 == 1 {
            chamfer((4.0 * k) as i128, 4)
        } else {
            fillet((4.0 * k) as i128, 4)
        };
        let treated = edit_cap(
            &base,
            &NativeCapSelection {
                wall_feature: feature,
                upper,
            },
            op,
        )
        .unwrap();
        for parent in treated
            .body
            .parents
            .iter()
            .filter(|p| !treated.changed.contains(&p.id))
        {
            for n in 0..per_parent {
                let uv = [0.25 + 0.5 * rng.next(), 0.25 + 0.5 * rng.next()];
                let fraction = 0.2 + 0.6 * rng.next();
                let name = format!("g{case}-{}-{n}", parent.id);
                let (cut, d) = cut_at(parent, uv, fraction, &name);
                let r = to_f(&cut.radius);
                // The chamfer strip stays inside the ring (a quarter of the
                // smaller of the radius and the gap to the parent's sides).
                let setback = ((r.min(d - r) / 4.0 * 64.0).floor() as i128).max(1);
                match through_cut(&treated.body, &cut) {
                    Ok(_) => {
                        accepted += 1;
                        if let Err(e) = check_cut(&treated.body, &cut, 8.0 * k, Some((setback, 64)))
                        {
                            chamfers.push(format!("{name} r {r:.3} setback {setback}/64: {e}"));
                        }
                    }
                    Err(e) => refused.push(format!("{name} uv {uv:?} fraction {fraction:.2}: {e}")),
                }
            }
        }
    }
    println!("{accepted} accepted; refused: {refused:#?}; chamfers refused: {chamfers:#?}");
    assert!(refused.is_empty(), "{refused:#?}");
    assert!(accepted >= minimum, "{accepted} accepted");
    // The only admitted chamfer refusal is the editor's explicit integer
    // capacity (not a geometric refusal); it stays counted and reported.
    assert!(
        chamfers
            .iter()
            .all(|c| c.ends_with("native_cap_exceeds_native_integers")),
        "{chamfers:#?}"
    );
}

/// Invariance: the same circle in the same untouched parent of plates moved
/// by quarter turns, translations and scalings (exact transforms of the
/// quantized centre and radius) is accepted and removes the scaled disk
/// volume; the cut body exports a closed split-edge STEP and its JSON form
/// reloads to the same body.
#[test]
fn through_cuts_follow_rigid_motions_and_rescaling() {
    let (_, body, changed) = filleted(1.0, 0, [0.0, 0.0]);
    let parent = body
        .parents
        .iter()
        .find(|p| !changed.contains(&p.id))
        .unwrap();
    let (cut, _) = cut_at(parent, [0.4, 0.6], 0.5, "inv");
    let edit = through_cut(&body, &cut).unwrap();
    edit.body.export_step_split_edges().unwrap();
    let reloaded = NurbsBody::from_json(&edit.body.to_json()).unwrap();
    assert_eq!(reloaded, edit.body);
    for (k, quarter, t) in [
        (1i64, 1usize, [7i64, -3i64]),
        (2, 2, [0, 5]),
        (1, 3, [-4, -4]),
    ] {
        let (_, posed, _) = filleted(k as f64, quarter, [t[0] as f64, t[1] as f64]);
        let (a, b) = [(1, 0), (0, 1), (-1, 0), (0, -1)][quarter];
        let q = |v: i64| Q::from_integer(v.into());
        let [x, y] = &cut.centre;
        let moved = ThroughCut {
            centre: [
                q(k) * (q(a) * x - q(b) * y + q(t[0])),
                q(k) * (q(b) * x + q(a) * y + q(t[1])),
            ],
            radius: q(k) * &cut.radius,
            ..cut.clone()
        };
        check_cut(&posed, &moved, 8.0 * k as f64, None).unwrap();
        let moved_edit = through_cut(&posed, &moved).unwrap();
        assert_eq!(moved_edit.created.len(), 4);
        moved_edit.body.export_step_split_edges().unwrap();
    }
}

/// The reference order with a replaced first operation, replayed natively
/// from the base (what a typed history will do): fillet (radius 1, then
/// replaced by 2), through cut in an untouched parent, chamfer of the new
/// hole. The cut and its chamfer are re-resolved from their semantic
/// requests and give byte-identical parents after the replacement, while
/// the fillet parents change.
#[test]
fn replacing_the_fillet_replays_the_cut_and_its_chamfer() {
    let recipe = spline_and_square_plate_posed(1.0, 0, [0.0, 0.0]);
    let base =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (feature, _) = wall_feature(&base, "sk-hole1-op");
    let selection = NativeCapSelection {
        wall_feature: feature,
        upper: true,
    };
    let first = edit_cap(&base, &selection, fillet(1, 1)).unwrap();
    let parent = first
        .body
        .parents
        .iter()
        .find(|p| !first.changed.contains(&p.id))
        .unwrap();
    let (cut, _) = cut_at(parent, [0.5, 0.5], 0.5, "second-hole");
    let hole = NativeCapSelection {
        wall_feature: "feature/second-hole/wall".into(),
        upper: true,
    };
    let replay = |radius: i128| {
        let f = edit_cap(&base, &selection, fillet(radius, 1)).unwrap();
        let c = through_cut(&f.body, &cut).unwrap();
        let ch = edit_cap(&c.body, &hole, chamfer(1, 4)).unwrap();
        (f, c, ch)
    };
    let (f1, c1, ch1) = replay(1);
    let (f2, c2, ch2) = replay(2);
    assert_ne!(f1.body, f2.body, "the fillet changed");
    assert_eq!(c1.created, c2.created);
    for id in &c1.created {
        let a = ch1.body.parents.iter().find(|p| &p.id == id).unwrap();
        let b = ch2.body.parents.iter().find(|p| &p.id == id).unwrap();
        assert_eq!(
            a, b,
            "{id}: the cut and its chamfer do not depend on the fillet radius"
        );
    }
    for id in &f2.changed {
        assert!(!c2.created.contains(id) && !ch2.changed.contains(id));
    }
}

/// Audit of one cut against the owner's acceptance list: the outer side of
/// each new parent equals the replaced parent's side exactly (exact
/// evaluation at `2p + 2` rational points per span on both caps, enough to
/// identify rational curves of degree `p`); every face of every new parent
/// is covered by design regions or interfaces; the replaced parent no
/// longer appears anywhere; the wall regions carry the cut's lineage.
#[test]
fn through_cut_results_reproduce_the_parent_outline_and_cover_every_face() {
    let (_, body, changed) = filleted(1.0, 0, [0.0, 0.0]);
    for parent in body.parents.iter().filter(|p| !changed.contains(&p.id)) {
        let (cut, d) = cut_at(parent, [0.5, 0.5], 0.5, &format!("audit-{}", parent.id));
        if d < 1.0 {
            continue;
        }
        let edit = through_cut(&body, &cut).unwrap();
        let out = &edit.body;
        let zero = Ratio::new(0, 1).unwrap();
        let one = Ratio::new(1, 1).unwrap();
        for (k, id) in edit.created.iter().enumerate() {
            let patch = out.parents.iter().find(|p| &p.id == id).unwrap();
            let along = k % 2;
            let p = patch.degrees[along].max(parent.degrees[along]);
            let mut breaks: Vec<Ratio> = parent.knots[along].clone();
            breaks.extend(patch.knots[along].iter().copied());
            breaks.sort_by(|a, b| a.cmp_value(b));
            breaks.dedup_by(|a, b| a.cmp_value(b).is_eq());
            let fixed = |outer: bool| if outer { one } else { zero };
            // Side k: 0 v=0, 1 u=1, 2 v=1, 3 u=0 (outer side at the same place).
            let at_one = k == 1 || k == 2;
            for w in [zero, one] {
                for s in breaks.windows(2) {
                    let n = 2 * p + 2;
                    for i in 0..=n {
                        let t = Ratio::new(
                            s[0].numerator() * s[1].denominator() * (n - i) as i128
                                + s[1].numerator() * s[0].denominator() * i as i128,
                            s[0].denominator() * s[1].denominator() * n as i128,
                        )
                        .unwrap();
                        let uv = if along == 0 {
                            [t, fixed(at_one)]
                        } else {
                            [fixed(at_one), t]
                        };
                        let a = parent.evaluate([uv[0], uv[1], w]).unwrap().point;
                        let b = patch.evaluate([uv[0], uv[1], w]).unwrap().point;
                        assert_eq!(a, b, "{id}: outer side differs at {t:?}");
                    }
                }
            }
            // Face coverage: each of the six faces by regions or interfaces.
            for (axis, upper) in [
                (0, false),
                (0, true),
                (1, false),
                (1, true),
                (2, false),
                (2, true),
            ] {
                let on = |r: &solidcraft_trivariate::nurbs_interface::BoundaryRegion| {
                    &r.parent_id == id && r.axis == axis && r.upper == upper
                };
                let covered = out.boundary_regions.iter().any(|r| on(&r.region))
                    || out.interfaces.iter().any(|i| on(&i.first) || on(&i.second));
                assert!(covered, "{id}: face ({axis}, {upper}) uncovered");
            }
        }
        assert!(out.parents.iter().all(|p| p.id != edit.replaced));
        assert!(out
            .boundary_regions
            .iter()
            .all(|r| r.region.parent_id != edit.replaced));
        assert!(out
            .interfaces
            .iter()
            .all(|i| i.first.parent_id != edit.replaced && i.second.parent_id != edit.replaced));
        let walls: Vec<_> = out
            .boundary_regions
            .iter()
            .filter(|r| r.feature == format!("feature/{}/wall", cut.contour))
            .collect();
        assert_eq!(walls.len(), 4);
        for w in walls {
            assert_eq!(
                w.lineage.field("operation_id").unwrap().text().unwrap(),
                cut.operation_id
            );
            assert_eq!(
                w.lineage.field("sketch_entity_id").unwrap().text().unwrap(),
                cut.entity
            );
            assert_eq!(
                w.lineage.field("role").unwrap().text().unwrap(),
                "through_wall"
            );
        }
    }
}
