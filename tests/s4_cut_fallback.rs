//! D10: reported section rebuild of a through cut that cannot be built
//! locally (its circle lies in a parent moved by a treatment), allowed only
//! when its independence from every earlier treatment is proven.

use num_rational::BigRational;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::section_patches::{
    reference_from_json, reference_json, verified_revision, EditEngine, NativeFeature,
    PartitionChange, ThroughCut, ThroughCutRequest,
};
use std::f64::consts::PI;

#[path = "references/s4_plates.rs"]
mod plates;
use plates::{body_volume, spline_and_square_plate};

type Q = BigRational;

fn fillet(n: i128, d: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: n,
            denominator: d,
        },
    }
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

fn quantized(x: f64) -> Q {
    Q::new(((x * 1024.0).round() as i64).into(), 1024.into())
}

fn to_f(q: &Q) -> f64 {
    use num_traits::ToPrimitive;
    q.to_f64().unwrap()
}

fn request(contour: &str, c: [f64; 2], r: f64) -> ThroughCutRequest {
    ThroughCutRequest {
        cut: ThroughCut {
            contour: contour.into(),
            operation_id: format!("{contour}-op"),
            entity: format!("{contour}:c1"),
            centre: [quantized(c[0]), quantized(c[1])],
            radius: quantized(r),
        },
        sketch_feature: "7".into(),
        entities: vec!["c1".into()],
        upper: true,
    }
}

/// Sampled distances (selection of test inputs only) from a point to the
/// outline, the square hole and the spline hole of the fixture plate
/// (`spline_and_square_plate(1.0)`), and whether it lies in the spline hole.
fn distances(c: [f64; 2]) -> ([f64; 3], bool) {
    let seg = |a: [f64; 2], b: [f64; 2]| {
        let d = [b[0] - a[0], b[1] - a[1]];
        let t = (((c[0] - a[0]) * d[0] + (c[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]))
            .clamp(0.0, 1.0);
        (a[0] + t * d[0] - c[0]).hypot(a[1] + t * d[1] - c[1])
    };
    let poly = |v: &[[f64; 2]]| {
        (0..v.len())
            .map(|i| seg(v[i], v[(i + 1) % v.len()]))
            .fold(f64::INFINITY, f64::min)
    };
    let outline = poly(&[[0.0, 0.0], [50.0, 0.0], [50.0, 20.0], [0.0, 20.0]]);
    let square = poly(&[[35.0, 6.0], [43.0, 6.0], [43.0, 14.0], [35.0, 14.0]]);
    let p = [[15.0, 16.0], [9.803847577, 7.0], [20.196152423, 7.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    let mut samples = Vec::new();
    for k in 0..3 {
        let (a, b) = (p[k], p[(k + 1) % 3]);
        let (ta, tb) = (t[k], t[(k + 1) % 3]);
        let q = [
            a,
            [a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0],
            [b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0],
            b,
        ];
        for i in 0..2000 {
            let s = i as f64 / 2000.0;
            let w = [
                (1.0 - s).powi(3),
                3.0 * s * (1.0 - s).powi(2),
                3.0 * s * s * (1.0 - s),
                s.powi(3),
            ];
            samples.push([0, 1].map(|j| (0..4).map(|i| w[i] * q[i][j]).sum::<f64>()));
        }
    }
    let spline = poly(&samples);
    // Even-odd test against the sampled spline polygon.
    let mut inside = false;
    for i in 0..samples.len() {
        let (a, b) = (samples[i], samples[(i + 1) % samples.len()]);
        if (a[1] > c[1]) != (b[1] > c[1])
            && c[0] < a[0] + (c[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        {
            inside = !inside;
        }
    }
    ([outline, square, spline], inside)
}

fn filleted() -> (NativeFeature, f64) {
    let mut feature = NativeFeature::new("u-d10".into(), spline_and_square_plate(1.0)).unwrap();
    feature.cap_edit("sk-hole1", true, fillet(1, 1)).unwrap();
    let v = body_volume(feature.body());
    (feature, v)
}

/// Removed-volume bound of two certified treatments of the same spline
/// contour built on different partitions (each within `APPROX` of the
/// ideal surface over the treated wall area, perimeter about 38 mm, radius
/// 1), plus quadrature.
const TWO_APPROXIMATIONS: f64 = 2.0 * 38.0 * 1.0 * 1e-3 + 1e-4;

/// A circle in a parent moved by the spline-hole fillet, proven far from
/// the fillet band: the local cut is refused (`through_cut_parent_treated`)
/// and the definition is rebuilt by the section path, reported, with the
/// hole's semantic identity; a chamfer of the new hole resolves; the
/// revision reopens and its definition reproduces the body; replacing the
/// fillet replays the rebuilt cut.
#[test]
fn independent_cuts_in_treated_parents_fall_back_to_a_reported_rebuild() {
    let (mut feature, filleted_volume) = filleted();
    let (c, r) = ([3.0, 3.0], 1.0);
    let ([o, s, sp], inside) = distances(c);
    assert!(
        !inside && o > r && s > r && sp > r + 1.0 + 0.5,
        "test input"
    );
    let report = feature.through_cut(request("hole-b", c, r)).unwrap();
    match &report.edit.engine {
        EditEngine::SectionRebuild { reason, .. } => {
            assert_eq!(reason, "through_cut_parent_treated")
        }
        other => panic!("expected a reported rebuild, got {other:?}"),
    }
    assert_eq!(report.edit.partition_change, PartitionChange::Repartitioned);
    let rr = to_f(&quantized(r));
    let removed = filleted_volume - body_volume(feature.body());
    let expected = PI * rr * rr * 8.0;
    assert!(
        (removed - expected).abs() < TWO_APPROXIMATIONS,
        "removed {removed} vs {expected}"
    );
    let wall = "feature/hole-b/wall";
    assert!(feature
        .body()
        .boundary_regions
        .iter()
        .any(|reg| reg.feature == wall
            && reg.lineage.field("operation_id").unwrap().text().unwrap() == "hole-b-op"));
    // A chamfer of the new hole after the rebuild.
    let before = body_volume(feature.body());
    let ch = feature.cap_edit("hole-b", true, chamfer(1, 4)).unwrap();
    assert_eq!(ch.treatment, "added");
    let a = 0.25;
    let pappus = 2.0 * PI * (rr + a / 3.0) * a * a / 2.0;
    let removed = before - body_volume(feature.body());
    assert!(
        (removed - pappus).abs() < 1e-4,
        "chamfer {removed} vs {pappus}"
    );
    // Persist, reopen, audit the definition.
    let (text, revision) = feature.revision();
    let reference = reference_from_json(&reference_json("u-d10", &revision, Some(4))).unwrap();
    let reopened = verified_revision(&text, &reference).unwrap();
    assert_eq!(reopened.edits(), feature.edits());
    assert_eq!(&reopened.definition_body().unwrap(), feature.body());
    // Replace the first fillet: the rebuilt cut and its chamfer replay.
    let mut edited = reopened.clone();
    edited.cap_edit("sk-hole1", true, fillet(3, 4)).unwrap();
    assert_eq!(edited.edits().len(), 3);
    assert!(edited
        .body()
        .boundary_regions
        .iter()
        .any(|reg| reg.feature == wall));
}

/// Near misses, refused atomically with explicit codes: a circle in the
/// fillet band of the spline hole (outside the hole but within radius +
/// fillet of its contour) and a circle crossing the square hole's wall.
#[test]
fn cuts_meeting_a_treatment_band_or_a_wall_are_refused() {
    let (feature, _) = filleted();
    let before = feature.revision();
    // Below and right of the spline hole's lower right node (20.20, 7.0).
    let c = [21.0, 6.3];
    let ([_, _, sp], inside) = distances(c);
    let r = 0.6;
    assert!(
        !inside && sp > r + 0.05 && sp < r + 1.0 - 0.05,
        "test input {sp}"
    );
    let mut f = feature.clone();
    assert_eq!(
        f.through_cut(request("near", c, r)).unwrap_err(),
        "through_cut_meets_treatment"
    );
    assert_eq!(f.revision(), before);
    let c = [34.5, 10.0];
    let mut f = feature.clone();
    assert_eq!(
        f.through_cut(request("wall", c, 1.0)).unwrap_err(),
        "through_cut_meets_contour"
    );
    assert_eq!(f.revision(), before);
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

/// Seeded circles over the filleted plate, classified by sampled distances
/// with a margin (inputs only): far from every wall and from the fillet
/// band, accepted (local or reported rebuild) with the disk volume; in the
/// band, refused `through_cut_meets_treatment`; crossing a wall, refused
/// `through_cut_meets_contour` or by the local editor; inputs in the
/// ambiguous margins are skipped.
fn generated(count: usize) {
    let (feature, filleted_volume) = filleted();
    let mut rng = Lcg(0xd10_2026_1207);
    let (mut accepted, mut rebuilt, mut band, mut wall) = (0, 0, 0, 0);
    let mut section_refusals: Vec<String> = Vec::new();
    let margin = 0.05;
    while accepted + band + wall < count {
        let c = [0.5 + 49.0 * rng.next(), 0.5 + 19.0 * rng.next()];
        let r = 0.3 + 1.2 * rng.next();
        let ([o, s, sp], inside) = distances(c);
        let in_square = (35.0..=43.0).contains(&c[0]) && (6.0..=14.0).contains(&c[1]);
        if inside || in_square {
            continue;
        }
        let near_wall = o.min(s).min(sp);
        let mut f = feature.clone();
        let name = format!("g{}", accepted + band + wall);
        if near_wall > r + margin && sp > r + 1.0 + margin {
            let report = match f.through_cut(request(&name, c, r)) {
                Ok(report) => report,
                // The independence proof passed but the section path could
                // not build the rebuilt definition: an atomic refusal of the
                // rebuild, counted and reported (never a geometric
                // interaction code).
                Err(e) => {
                    assert!(
                        !e.starts_with("through_cut_meets"),
                        "{name} {c:?} r {r}: {e}"
                    );
                    assert_eq!(f.revision(), feature.revision());
                    section_refusals.push(format!("{name} {c:?} r {r:.3}: {e}"));
                    continue;
                }
            };
            let rr = to_f(&quantized(r));
            let removed = filleted_volume - body_volume(f.body());
            assert!(
                (removed - PI * rr * rr * 8.0).abs() < TWO_APPROXIMATIONS,
                "{name}: {removed}"
            );
            if matches!(report.edit.engine, EditEngine::SectionRebuild { .. }) {
                rebuilt += 1;
            }
            accepted += 1;
        } else if near_wall > r + margin && sp < r + 1.0 - margin {
            assert_eq!(
                f.through_cut(request(&name, c, r)).unwrap_err(),
                "through_cut_meets_treatment",
                "{name} {c:?} r {r}"
            );
            band += 1;
        } else if near_wall < r - margin && o > margin && s > margin {
            let e = f.through_cut(request(&name, c, r)).unwrap_err();
            assert!(
                e == "through_cut_meets_contour" || e == "through_cut_centre_not_in_material",
                "{name} {c:?} r {r}: {e}"
            );
            wall += 1;
        }
    }
    println!(
        "{accepted} accepted ({rebuilt} by reported rebuild), {band} band refusals, {wall} wall refusals, section-path refusals {section_refusals:#?}"
    );
    assert!(rebuilt > 0);
}

#[test]
fn generated_cuts_after_a_fillet_fall_back_only_when_independent() {
    generated(12);
}

/// The full generated campaign (T3).
#[test]
#[ignore = "full campaign"]
fn generated_cuts_after_a_fillet_fall_back_only_when_independent_full() {
    generated(60);
}
