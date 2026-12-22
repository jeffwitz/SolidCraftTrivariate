//! First boundary of an oblique sweep. No exit, seams, rays or tessellation
//! enter the request. The expectations below are checked *after* compilation.
#[path = "references/side_exit_moments.rs"]
mod moments;
#[path = "counterexamples/edge_exit.rs"]
mod refusal;
#[path = "references/side_exit.rs"]
mod source;
#[path = "references/side_exit_traces.rs"]
mod traces;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::NurbsBody,
    section_patches::side_exit::{Certified, Exit},
    tolerance::approx_mm,
};
use source::*;

fn audit(part: &Sketch, placement: Placement, solid: &Certified) {
    let saved = solid.body().to_json().to_string();
    let b = NurbsBody::from_json(&parse(&saved).unwrap()).unwrap();
    assert_eq!(&b, solid.body());
    assert_eq!(b.to_json().to_string(), saved);
    b.validate_interface_orientation().unwrap();
    assert_eq!(b.validate_structure().unwrap().spans, solid.bounds().len());
    for proof in solid.bounds() {
        assert!(proof.det_lower > q(0) && proof.kappa2_squared_upper <= q(50 * 50));
    }
    let bound = solid.deviation();
    assert!(bound >= &q(0) && bound.to_f64().unwrap() <= approx_mm());
    if *bound == q(0) {
        traces::verify_traces(part, placement, &b);
        moments::check_body(&b, moments::source_moments(part, placement));
    } else {
        assert_eq!(solid.exit(), Exit::AcrossEdge);
        traces::verify_bound(part, placement, &b, bound);
        moments::check_approximation(part, placement, &b, bound.to_f64().unwrap());
    }
    traces::check_edge(&b, placement, solid.exit());
}

fn invariant(part: &Sketch, expected: Exit) {
    let base = part.oblique(BASE).unwrap();
    assert_eq!(base.exit(), expected);
    audit(part, BASE, &base);
    for p in PLACEMENTS.into_iter().skip(1) {
        let solid = part.oblique(p).unwrap();
        assert_eq!(solid.exit(), expected);
        assert_eq!(*solid.deviation(), base.deviation() * q(p.scale));
        assert_eq!(solid.body().interfaces, base.body().interfaces);
        assert_eq!(solid.bounds().len(), base.bounds().len());
        for (c, b) in solid.bounds().iter().zip(base.bounds()) {
            assert_eq!(c.det_lower, &b.det_lower * q(p.scale.pow(3)));
            assert_eq!(c.kappa2_squared_upper, b.kappa2_squared_upper);
        }
        audit(part, p, &solid);
    }
}

#[test]
fn change_only_the_direction() {
    let mut part = freeform();
    let original = part.build(BASE).unwrap();
    let before = original.body().to_json().to_string();
    let automatic = part.oblique(BASE).unwrap();
    assert_eq!(automatic.exit(), Exit::Side);
    assert_eq!(automatic.body(), original.body());
    assert_eq!(automatic.bounds(), original.bounds());
    for (s, expected) in [
        (part.slope.clone(), Exit::Side),
        (q(2), Exit::AcrossEdge),
        (q(6), Exit::Opposite),
    ] {
        part.slope = s;
        let solid = part.oblique(BASE).unwrap();
        assert_eq!(solid.exit(), expected);
        if expected != Exit::Side {
            assert!(part.build(BASE).is_err());
        }
        // One closed spline supplies no cuts at the two transitions.
        let unsplit = part.single_spline().oblique(BASE).unwrap();
        assert_eq!(unsplit.exit(), expected);
        assert_eq!(unsplit.deviation(), solid.deviation());
        assert_eq!(unsplit.body().parents, solid.body().parents);
        assert_eq!(unsplit.body().interfaces, solid.body().interfaces);
        assert_eq!(unsplit.bounds(), solid.bounds());
        for f in &unsplit.body().boundary_regions {
            if f.feature == "feature/passage/wall" {
                assert_eq!(
                    f.lineage.field("sketch_entity_id").unwrap().text().unwrap(),
                    "curve-0"
                );
            }
        }
    }
    assert_eq!(before, original.body().to_json().to_string());
}

#[test]
fn named_invariance() {
    for mut part in [freeform(), oval(), round()] {
        part.slope = q(2);
        let solid = part.oblique(BASE).unwrap();
        assert_eq!(solid.deviation() == &q(0), part.name == "circle");
        println!(
            "{}: {:?}, {} links, det >= {}, cond <= {}, bound (mm) {}, native {:?}, source {:?}",
            part.name,
            solid.body().validate_structure().unwrap(),
            solid.body().interfaces.len(),
            solid
                .bounds()
                .iter()
                .map(|b| &b.det_lower)
                .min()
                .unwrap()
                .to_f64()
                .unwrap(),
            solid
                .bounds()
                .iter()
                .map(|b| &b.kappa2_squared_upper)
                .max()
                .unwrap()
                .to_f64()
                .unwrap()
                .sqrt(),
            solid.deviation().to_f64().unwrap(),
            moments::body_moments(solid.body()),
            moments::source_moments(&part, BASE)
        );
        invariant(&part, Exit::AcrossEdge);
        part.slope = q(6);
        invariant(&part, Exit::Opposite);
    }
}

#[test]
#[ignore = "50 generated sketches with alternating winding, in five placements"]
fn generated_invariance() {
    for (i, mut part) in generated().enumerate() {
        part.slope = if i % 2 == 0 {
            q(12) / q(5)
        } else {
            q(12) / q(7)
        };
        println!("design {}", i + 1);
        invariant(&part, Exit::AcrossEdge);
    }
}

#[test]
#[ignore = "requires independent Open CASCADE reader SCT_SWEEP_OCCT"]
fn occt_step() {
    use std::{fs, path::Path, process::Command};
    let dir = Path::new("build/edge-exit-cases");
    fs::create_dir_all(dir).unwrap();
    for (i, p) in PLACEMENTS.into_iter().enumerate() {
        for mut part in [freeform(), oval(), round()] {
            part.slope = q(2);
            let solid = part.oblique(p).unwrap();
            let label = format!("{}-{i}", part.name);
            let json = dir.join(format!("{label}.json"));
            fs::write(&json, solid.body().to_json().to_string()).unwrap();
            let parsed =
                NurbsBody::from_json(&parse(&fs::read_to_string(json).unwrap()).unwrap()).unwrap();
            let file = dir.join(format!("{label}.step"));
            fs::write(&file, parsed.export_step().unwrap()).unwrap();
            let output = Command::new(std::env::var_os("SCT_SWEEP_OCCT").unwrap())
                .arg(&file)
                .output()
                .unwrap();
            assert!(output.status.success(), "{label}: {output:?}");
            let raw = String::from_utf8(output.stdout).unwrap();
            let read = raw
                .split_whitespace()
                .map(|n| n.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            println!("{label}: {}", raw.trim());
            moments::check_moments(read.try_into().unwrap(), moments::body_moments(&parsed));
        }
    }
}

#[test]
fn off_centre_conic_crossings() {
    // A radius-11 circle at distance 30 from the side. At offset 3R/5
    // both heights are rational, while at offset 5 they involve sqrt(96).
    for sign in [-1, 1] {
        for (offset, exact) in [(q(33) / q(5), true), (q(5), false)] {
            let mut part = round();
            part.slope = q(60) / (q(30) + q(sign) * offset);
            let solid = part.oblique(BASE).unwrap();
            assert_eq!(solid.deviation() == &q(0), exact);
            invariant(&part, Exit::AcrossEdge);
        }
    }
}

#[test]
fn vary_stock_height_without_changing_the_sketch_or_angle() {
    // The central ray reaches the side after a drop of 45 mm. Cutting
    // exactly at this depth removes the first moment of a semicircle
    // times the slope from the unclipped volume. No atlas in the oracle.
    let mut profile = round();
    profile.slope = q(3) / q(2);
    let area = std::f64::consts::PI * 11_f64.powi(2);
    for (height, expected, removed) in [
        (72, Exit::Side, 45. * area),
        (45, Exit::AcrossEdge, 45. * area - 11_f64.powi(3)),
        (18, Exit::Opposite, 18. * area),
    ] {
        for p in PLACEMENTS {
            let solid = profile
                .oblique_box(p, [64, 58, height])
                .unwrap_or_else(|e| panic!("height {height}: {e}"));
            assert_eq!(solid.exit(), expected);
            assert_eq!(solid.deviation(), &q(0));
            let expected = (64. * 58. * height as f64 - removed) * (p.scale as f64).powi(3);
            let actual = moments::body_moments(solid.body())[0];
            assert!(
                (actual - expected).abs() <= 1e-9 * expected,
                "{actual} vs {expected}"
            );
        }
    }
}
