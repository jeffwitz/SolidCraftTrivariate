//! Adjacent-face through openings in a box; no host or solver.
#[path = "references/side_exit_moments.rs"]
mod moments;
#[path = "references/side_exit.rs"]
mod source;
#[path = "references/side_exit_traces.rs"]
mod traces;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::parse, nurbs_body::NurbsBody, section_patches::side_exit::Certified,
};
use source::*;

fn audit(part: &Sketch, p: Placement, solid: &Certified) {
    let body = solid.body();
    let saved = body.to_json().to_string();
    let parsed = NurbsBody::from_json(&parse(&saved).unwrap()).unwrap();
    assert_eq!(&parsed, body);
    assert_eq!(parsed.to_json().to_string(), saved);
    parsed.validate_interface_orientation().unwrap();
    assert_eq!(
        parsed.validate_structure().unwrap().spans,
        solid.bounds().len()
    );
    for b in solid.bounds() {
        assert!(b.det_lower > q(0) && b.kappa2_squared_upper <= q(50 * 50));
    }
    traces::verify_traces(part, p, &parsed);
    moments::check_body(&parsed, moments::source_moments(part, p));
}

fn invariant(part: &Sketch) {
    let reference = part
        .build(BASE)
        .unwrap_or_else(|e| panic!("{}: {e} {part:?}", part.name));
    audit(part, BASE, &reference);
    for p in PLACEMENTS.into_iter().skip(1) {
        let solid = part.build(p).unwrap();
        assert_eq!(solid.body().interfaces, reference.body().interfaces);
        assert_eq!(
            solid.body().boundary_regions,
            reference.body().boundary_regions
        );
        assert_eq!(solid.bounds().len(), reference.bounds().len());
        for (c, b) in solid.bounds().iter().zip(reference.bounds()) {
            assert_eq!(c.det_lower, &b.det_lower * q(p.scale.pow(3)));
            assert_eq!(c.kappa2_squared_upper, b.kappa2_squared_upper);
        }
        audit(part, p, &solid);
    }
}

#[test]
fn native_body_roundtrip() {
    for part in [freeform(), oval(), round()] {
        let solid = part.build(BASE).unwrap();
        let body = solid.body();
        audit(&part, BASE, &solid);
        println!(
            "{}: {:?}, {} links, det >= {}, cond <= {}, moments {:?}",
            part.name,
            body.validate_structure().unwrap(),
            body.interfaces.len(),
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
            moments::source_moments(&part, BASE)
        );
        let step = body.export_step().unwrap();
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
        assert_eq!(step.matches("CLOSED_SHELL(").count(), 1);
    }
}

#[test]
fn named_invariance() {
    for part in [freeform(), oval(), round()] {
        invariant(&part);
    }
}

#[test]
#[ignore = "full seeded qualification, 50 outlines in five placements"]
fn generated_invariance() {
    for (i, part) in generated().enumerate() {
        println!("design {}", i + 1);
        invariant(&part);
    }
}

#[test]
#[ignore = "requires independent Open CASCADE reader SCT_SWEEP_OCCT"]
fn occt_step() {
    use std::{fs, path::Path, process::Command};
    let dir = Path::new("build/side-exit-cases");
    fs::create_dir_all(dir).unwrap();
    for (i, p) in PLACEMENTS.into_iter().enumerate() {
        for part in [freeform(), oval(), round()] {
            let solid = part.build(p).unwrap();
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
            moments::check_moments(read.try_into().unwrap(), moments::source_moments(&part, p));
        }
    }
}

#[path = "counterexamples/side_exit.rs"]
mod refusal;

#[test]
fn single_closed_spline() {
    let original = freeform();
    let mut single = original.clone();
    let mut c = single.arcs.remove(0);
    for (i, arc) in single.arcs.drain(..).enumerate() {
        assert_eq!(c.controls.last(), arc.controls.first());
        c.controls.extend_from_slice(&arc.controls[1..]);
        c.knots.pop();
        c.knots
            .extend(std::iter::repeat_n(i as i64 + 2, c.degree + 1));
    }
    single.arcs.push(c);
    for p in PLACEMENTS {
        let before = original.build(p).unwrap();
        let after = single.build(p).unwrap();
        assert_eq!(before.body().parents, after.body().parents);
        assert_eq!(before.body().interfaces, after.body().interfaces);
        assert_eq!(before.bounds(), after.bounds());
        for face in &after.body().boundary_regions {
            if face.feature == "feature/passage/wall" {
                assert_eq!(
                    face.lineage
                        .field("sketch_entity_id")
                        .unwrap()
                        .text()
                        .unwrap(),
                    "curve-0"
                );
            }
        }
    }
}
