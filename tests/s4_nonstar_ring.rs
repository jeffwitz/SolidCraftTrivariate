//! S4: local through holes in untreated parents whose section is not
//! star-shaped from the hole centre (the parents around a spline hole).

use num_rational::BigRational;
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{self, through_cut, ThroughCut};

#[path = "references/s4_plates.rs"]
mod plates;
use plates::{body_volume, spline_and_square_plate_posed, wall_feature};
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::section_patches::{edit_cap, NativeCapSelection};
use std::f64::consts::PI;

type Q = BigRational;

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

fn quantized(x: f64) -> Q {
    Q::new(((x * 1024.0).round() as i64).into(), 1024.into())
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

fn plate(k: f64, quarter: usize, t: [f64; 2]) -> (NurbsBody, Vec<String>) {
    let recipe = spline_and_square_plate_posed(k, quarter, t);
    let body =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (_, square) = wall_feature(&body, "sk-hole2-op");
    (body, square)
}

#[test]
#[ignore = "diagnostic"]
fn print_spline_ring_refusals() {
    let (body, square) = plate(1.0, 0, [0.0, 0.0]);
    for parent in body.parents.iter().filter(|p| !square.contains(&p.id)) {
        let corners: Vec<_> = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .iter()
            .map(|&(u, v)| point(parent, u, v))
            .collect();
        println!(
            "{} degrees {:?} corners {corners:?}",
            parent.id, parent.degrees
        );
        for uv in [[0.5, 0.5], [0.3, 0.5], [0.7, 0.5], [0.5, 0.3], [0.5, 0.7]] {
            let (cut, d) = cut_at(parent, uv, 0.4, "diag");
            let r = through_cut(&body, &cut);
            println!(
                "   uv {uv:?} d {d:.2} -> {}",
                match r {
                    Ok(e) => format!(
                        "ok {} parents ({} restricted)",
                        e.created.len(),
                        e.restricted.len()
                    ),
                    Err(e) => e.to_string(),
                }
            );
        }
    }
}

fn to_f(q: &Q) -> f64 {
    use num_traits::ToPrimitive;
    q.to_f64().unwrap()
}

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

fn rq(j: &solidcraft_trivariate::json::Json) -> Q {
    let n: i128 = j.field("numerator").unwrap().number().unwrap();
    let d: i128 = j.field("denominator").unwrap().number().unwrap();
    Q::new(n.into(), d.into())
}

fn to_ratio(q: &Q) -> Ratio {
    use num_traits::ToPrimitive;
    Ratio::new(q.numer().to_i128().unwrap(), q.denom().to_i128().unwrap()).unwrap()
}

/// Exact reproduction of the replaced parent's boundary regions: every
/// region of the replaced parent carrying a source domain is covered by
/// regions of the created parents with the same feature and lineage whose
/// source subintervals tile it, and each new region's side equals the
/// replaced parent's side as a rational map (exact evaluation at `2p + 2`
/// points; the map between region parameters is affine). Returns the
/// number of checked regions.
fn check_boundary(
    before: &NurbsBody,
    after: &NurbsBody,
    replaced: &str,
    created: &[String],
) -> usize {
    let parent = before.parents.iter().find(|p| p.id == replaced).unwrap();
    let mut checked = 0;
    for r in before
        .boundary_regions
        .iter()
        .filter(|r| r.region.parent_id == replaced)
    {
        if r.region.axis == 2 {
            continue;
        }
        let Ok(src) = r.metadata.field("source_domain") else {
            continue;
        };
        let iv = src.field("oriented_subinterval").unwrap().items().unwrap();
        let (a, b) = (rq(&iv[0]), rq(&iv[1]));
        let mut parts: Vec<_> = after
            .boundary_regions
            .iter()
            .filter(|n| {
                created.contains(&n.region.parent_id)
                    && n.feature == r.feature
                    && n.lineage == r.lineage
                    && n.metadata
                        .field("source_domain")
                        .ok()
                        .map(|s| s.field("entity_id").ok().cloned())
                        == Some(src.field("entity_id").ok().cloned())
            })
            .collect();
        assert!(!parts.is_empty(), "{}: region lost", r.feature);
        // Parts of this region: same source span, inside [a, b].
        let inside = |n: &&solidcraft_trivariate::nurbs_body::DesignBoundaryRegion| {
            let s = n.metadata.field("source_domain").unwrap();
            if s.field("source_span_index").ok() != src.field("source_span_index").ok() {
                return false;
            }
            let iv = s.field("oriented_subinterval").unwrap().items().unwrap();
            let (x, y) = (rq(&iv[0]), rq(&iv[1]));
            let f = |v: &Q| (v - &a) / (&b - &a);
            let zero = Q::from_integer(0.into());
            let one = Q::from_integer(1.into());
            f(&x) >= zero && f(&y) <= one && f(&x) < f(&y)
        };
        parts.retain(inside);
        // Tile [a, b] in source order.
        let frac = |n: &&solidcraft_trivariate::nurbs_body::DesignBoundaryRegion| {
            let iv = n
                .metadata
                .field("source_domain")
                .unwrap()
                .field("oriented_subinterval")
                .unwrap()
                .items()
                .unwrap();
            let (x, y) = (rq(&iv[0]), rq(&iv[1]));
            ((&x - &a) / (&b - &a), (&y - &a) / (&b - &a))
        };
        parts.sort_by(|x, y| frac(x).0.cmp(&frac(y).0));
        let mut at = Q::from_integer(0.into());
        for n in &parts {
            let (s0, s1) = frac(n);
            assert_eq!(s0, at, "{}: gap or overlap in the tiling", r.feature);
            at = s1.clone();
            let child = after
                .parents
                .iter()
                .find(|p| p.id == n.region.parent_id)
                .unwrap();
            let d =
                r.region.domain[0].map(|x| Q::new(x.numerator().into(), x.denominator().into()));
            let e =
                n.region.domain[0].map(|x| Q::new(x.numerator().into(), x.denominator().into()));
            let fixed = |region: &solidcraft_trivariate::nurbs_interface::BoundaryRegion| {
                if region.upper {
                    Q::from_integer(1.into())
                } else {
                    Q::from_integer(0.into())
                }
            };
            let m = 2 * parent.degrees[1 - r.region.axis].max(child.degrees[1 - n.region.axis]) + 2;
            for i in 0..=m {
                let s = &s0 + (&s1 - &s0) * Q::new((i as i64).into(), (m as i64).into());
                let local = (&s - &s0) / (&s1 - &s0);
                let x = &d[0] + &s * (&d[1] - &d[0]);
                let y = &e[0] + &local * (&e[1] - &e[0]);
                let uv = |axis: usize, along: &Q, region: &solidcraft_trivariate::nurbs_interface::BoundaryRegion| {
                    if axis == 0 { [fixed(region), along.clone()] } else { [along.clone(), fixed(region)] }
                };
                for w in [0i64, 1] {
                    let wq = Q::from_integer(w.into());
                    let pu = uv(r.region.axis, &x, &r.region);
                    let cu = uv(n.region.axis, &y, &n.region);
                    let p0 = parent
                        .evaluate([to_ratio(&pu[0]), to_ratio(&pu[1]), to_ratio(&wq)])
                        .unwrap()
                        .point;
                    let p1 = child
                        .evaluate([to_ratio(&cu[0]), to_ratio(&cu[1]), to_ratio(&wq)])
                        .unwrap()
                        .point;
                    assert_eq!(p0, p1, "{}: side differs", r.feature);
                }
            }
        }
        assert_eq!(
            at,
            Q::from_integer(1.into()),
            "{}: tiling incomplete",
            r.feature
        );
        checked += 1;
    }
    checked
}

fn assert_closed_step_export(body: &NurbsBody, label: &str) {
    let before = body.clone();
    let step = body
        .export_step_split_edges()
        .unwrap_or_else(|error| panic!("{label}: STEP export refused: {error}"));
    assert!(
        step.contains("CLOSED_SHELL"),
        "{label}: missing closed STEP shell"
    );
    assert_eq!(body, &before, "{label}: STEP export mutated the NURBS body");
}

/// Acceptance of one cut: atomic input, untouched parents byte-identical,
/// removed volume `pi r^2 h` (independent quadrature of the replaced and
/// created parents), every face of every created parent covered, the
/// replaced parent's boundary regions reproduced exactly, wall regions
/// with the cut's lineage, closed split-edge STEP.
fn accept(
    body: &NurbsBody,
    cut: &ThroughCut,
    height: f64,
) -> solidcraft_trivariate::section_patches::ThroughCutEdit {
    let before = body.clone();
    let edit = through_cut(body, cut).unwrap_or_else(|e| panic!("{}: {e}", cut.contour));
    assert_eq!(body, &before);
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
    assert_eq!(kept, after);
    assert!(edit.restricted.iter().all(|id| edit.created.contains(id)));
    let created: Vec<&String> = edit.created.iter().collect();
    let r = to_f(&cut.radius);
    let removed = parents_volume(body, &[&edit.replaced]) - parents_volume(&edit.body, &created);
    let expected = PI * r * r * height;
    assert!(
        (removed - expected).abs() < 1e-6 * expected.max(1.0),
        "{}: {removed} vs {expected}",
        cut.contour
    );
    for id in &edit.created {
        for (axis, upper) in [
            (0, false),
            (0, true),
            (1, false),
            (1, true),
            (2, false),
            (2, true),
        ] {
            let on = |x: &solidcraft_trivariate::nurbs_interface::BoundaryRegion| {
                &x.parent_id == id && x.axis == axis && x.upper == upper
            };
            assert!(
                edit.body.boundary_regions.iter().any(|x| on(&x.region))
                    || edit
                        .body
                        .interfaces
                        .iter()
                        .any(|i| on(&i.first) || on(&i.second)),
                "{id}: face ({axis}, {upper}) uncovered"
            );
        }
    }
    assert!(edit.body.parents.iter().all(|p| p.id != edit.replaced));
    let walls = edit
        .body
        .boundary_regions
        .iter()
        .filter(|w| w.feature == format!("feature/{}/wall", cut.contour))
        .count();
    assert_eq!(walls, 4);
    check_boundary(body, &edit.body, &edit.replaced, &edit.created);
    assert_closed_step_export(&edit.body, &cut.contour);
    edit
}

fn chamfer(n: i128, d: i128) -> EdgeOperation {
    let m = RationalMeasure {
        numerator: n,
        denominator: d,
    };
    EdgeOperation::Chamfer {
        setback_first_mm: m,
        setback_second_mm: m,
    }
}

/// The parents of the spline hole's ring (its wall parents and the parents
/// that touch it only at a node: every parent outside the square ring).
fn spline_ring(body: &NurbsBody, square: &[String]) -> Vec<NurbsVolume> {
    body.parents
        .iter()
        .filter(|p| !square.contains(&p.id))
        .cloned()
        .collect()
}

/// Circles in the parents around the spline hole (not star-shaped from
/// the centre, or with crossing rulings for the whole-parent ring): cut in
/// an exact sub-box, the rest of the parent kept as exact restrictions;
/// a chamfer of the new hole edits only created parents.
#[test]
fn spline_ring_parents_take_local_cuts_in_exact_sub_boxes() {
    let (body, square) = plate(1.0, 0, [0.0, 0.0]);
    let mut split = 0;
    for parent in spline_ring(&body, &square) {
        let (cut, d) = cut_at(&parent, [0.5, 0.5], 0.4, &format!("ring-{}", parent.id));
        let edit = accept(&body, &cut, 8.0);
        split += usize::from(!edit.restricted.is_empty());
        let r = to_f(&cut.radius);
        let setback = ((r.min(d - r) / 4.0 * 64.0).floor() as i128).max(1);
        let hole = NativeCapSelection {
            wall_feature: format!("feature/{}/wall", cut.contour),
            upper: true,
        };
        match edit_cap(&edit.body, &hole, chamfer(setback, 64)) {
            Ok(t) => {
                assert!(
                    t.changed.iter().all(|id| edit.created.contains(id)),
                    "{:?}",
                    t.changed
                );
                assert_closed_step_export(&t.body, &cut.contour);
            }
            Err(e) => assert!(
                e.ends_with("integers") || e == "native_cap_elevation",
                "{}: chamfer {e}",
                cut.contour
            ),
        }
    }
    assert!(split >= 3, "{split} parents split");
}

/// Near misses refused atomically: a circle crossing the parent boundary.
#[test]
fn spline_ring_cuts_refuse_crossing_circles() {
    let (body, square) = plate(1.0, 0, [0.0, 0.0]);
    let before = body.clone();
    for parent in spline_ring(&body, &square) {
        let (mut cut, d) = cut_at(&parent, [0.5, 0.5], 0.4, "near");
        cut.radius = quantized(d * 1.02);
        assert_eq!(
            through_cut(&body, &cut).unwrap_err(),
            "through_cut_crosses_parent_boundary"
        );
    }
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

fn generated(per_parent: usize, minimum: usize) {
    let mut rng = Lcg(0x5_4002_2026_1208);
    let (mut accepted, mut split) = (0, 0);
    let mut geometric = Vec::new();
    let mut capacity = Vec::new();
    let mut chamfers = (0, Vec::new());
    for case in 0..6 {
        let k = [1.0, 2.0, 0.5][case % 3];
        let quarter = case % 4;
        let t = [
            (rng.next() * 40.0 - 20.0).round(),
            (rng.next() * 40.0 - 20.0).round(),
        ];
        let (body, square) = plate(k, quarter, t);
        for parent in spline_ring(&body, &square) {
            for n in 0..per_parent {
                let uv = [0.2 + 0.6 * rng.next(), 0.2 + 0.6 * rng.next()];
                let fraction = 0.2 + 0.6 * rng.next();
                let name = format!("g{case}-{}-{n}", parent.id);
                let (cut, d) = cut_at(&parent, uv, fraction, &name);
                match through_cut(&body, &cut) {
                    Ok(_) => {
                        let edit = accept(&body, &cut, 8.0 * k);
                        accepted += 1;
                        split += usize::from(!edit.restricted.is_empty());
                        let r = to_f(&cut.radius);
                        let setback = ((r.min(d - r) / 4.0 * 64.0).floor() as i128).max(1);
                        let hole = NativeCapSelection {
                            wall_feature: format!("feature/{name}/wall"),
                            upper: true,
                        };
                        match edit_cap(&edit.body, &hole, chamfer(setback, 64)) {
                            Ok(t) => {
                                assert!(t.changed.iter().all(|id| edit.created.contains(id)));
                                assert_closed_step_export(&t.body, &name);
                                chamfers.0 += 1;
                            }
                            Err(e) => chamfers.1.push(format!("{name}: {e}")),
                        }
                    }
                    Err(e)
                        if e.contains("exceed")
                            || e.contains("integers")
                            || e == "native_cap_elevation" =>
                    {
                        capacity.push(format!("{name} uv {uv:.2?} fraction {fraction:.2}: {e}"))
                    }
                    Err(e) => {
                        geometric.push(format!("{name} uv {uv:.2?} fraction {fraction:.2}: {e}"))
                    }
                }
            }
        }
    }
    println!(
        "{accepted} accepted ({split} in sub-boxes); geometric refusals {geometric:#?}; capacity refusals {capacity:#?}; chamfers {} passed, refused {:#?}",
        chamfers.0, chamfers.1
    );
    assert!(geometric.is_empty(), "{geometric:#?}");
    assert!(accepted >= minimum, "{accepted} accepted");
}

/// Seeded generator over poses and scales: circles at random places and
/// sizes inside the parents around the spline hole.
#[test]
fn generated_spline_ring_cuts() {
    generated(1, 20);
}

/// The full campaign (T3).
#[test]
#[ignore = "full campaign"]
fn generated_spline_ring_cuts_full() {
    generated(3, 50);
}

/// Invariance: the same quantized circle moved exactly with the plate
/// (quarter turns, translations, scale 2) is accepted in the moved body.
#[test]
fn spline_ring_cuts_follow_rigid_motions_and_rescaling() {
    let (body, square) = plate(1.0, 0, [0.0, 0.0]);
    let parent = spline_ring(&body, &square)
        .into_iter()
        .find(|p| p.degrees[0] > 1)
        .unwrap();
    let (cut, _) = cut_at(&parent, [0.45, 0.55], 0.4, "inv");
    accept(&body, &cut, 8.0);
    for (k, quarter, t) in [
        (1i64, 1usize, [7i64, -3i64]),
        (2, 2, [0, 5]),
        (1, 3, [-4, -4]),
    ] {
        let (posed, _) = plate(k as f64, quarter, [t[0] as f64, t[1] as f64]);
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
        accept(&posed, &moved, 8.0 * k as f64);
    }
}
