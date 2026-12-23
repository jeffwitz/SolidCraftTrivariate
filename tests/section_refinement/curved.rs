//! The analytic references use ellipses and displaced disks, not a second
//! implementation of the Bernstein enclosure. No sampled test is a proof.
use super::*;
use data::{array, disk, fields, oracle::*};
use std::f64::consts::PI;

fn audit(
    job: &Json,
    expected: [f64; 4],
    inside: impl Fn([f64; 3]) -> bool,
) -> solidcraft_trivariate::section_patches::quality::RefinedSection {
    let saved = job.to_string();
    let r = refined_section(job).unwrap();
    let opened = NurbsBody::from_json(&r.body.to_json()).unwrap();
    assert_eq!(opened, r.body);
    let v = checked_moments(&opened, true, inside).unwrap();
    assert!(compare(v, expected), "{v:?} vs {expected:?}");
    assert!(r.report.volume_ceiling <= 50 && r.report.angle_ceiling <= 50);
    assert!(r.report.design_corners.is_empty());
    assert_eq!(opened.validate_structure().unwrap().spans, r.report.after);
    assert!(opened
        .parents
        .iter()
        .any(|p| p.degrees[0] > 1 || p.degrees[1] > 1));
    let l = regular_section(job).unwrap();
    let before = l.unit_prism();
    assert_eq!(before.validate_structure().unwrap().spans, r.report.before);
    assert_eq!(before.boundary_regions, opened.boundary_regions);
    assert_eq!(before.interfaces, opened.interfaces);
    assert_eq!(before.parents.len(), opened.parents.len());
    for (p, q) in before.parents.iter().zip(&opened.parents) {
        assert_eq!((&p.id, p.degrees), (&q.id, q.degrees));
    }
    if std::env::var_os("STATION_OCCT").is_some() {
        let step = opened.export_step().unwrap();
        let actual = readback(&step).unwrap();
        assert!(compare(actual, expected), "{actual:?} vs {expected:?}");
    }
    assert_eq!(saved, job.to_string());
    r
}

pub(super) fn displaced_opening(job: &Json, [x, y]: [i64; 2], r: i64, h: i64) {
    let removed = PI * (r * r) as f64;
    let area = data::oracle::area(job);
    let expected = [
        area * h as f64,
        -removed * x as f64 / area,
        -removed * y as f64 / area,
        h as f64 / 2.,
    ];
    let out = audit(job, expected, |[x, y, _]| material(job, [x, y]));
    assert!(out
        .body
        .boundary_regions
        .iter()
        .any(|r| r.lineage.to_string().contains("cut-c")));
}

fn ellipse_job(a: i64, b: i64, h: i64, [x, y]: [i64; 2], quarter_turn: bool) -> Json {
    let mut profile = solidcraft_trivariate::json::parse(&disk(1)).unwrap();
    let e = &mut array(fields(&mut profile).get_mut("nurbs_entities").unwrap())[0];
    for q in array(fields(e).get_mut("controls").unwrap()) {
        let c = array(q);
        let [u, v, w] = [0, 1, 2].map(|i| c[i].number::<i64>().unwrap());
        let [s, t] = if quarter_turn {
            [-b * v, a * u]
        } else {
            [a * u, b * v]
        };
        c[0] = Json::Number((s + x * w).to_string());
        c[1] = Json::Number((t + y * w).to_string());
    }
    sketch(&profile.to_string(), &[], h)
}

fn ellipse(
    a: i64,
    b: i64,
    h: i64,
    [x, y]: [i64; 2],
    quarter_turn: bool,
) -> solidcraft_trivariate::section_patches::quality::Report {
    let job = ellipse_job(a, b, h, [x, y], quarter_turn);
    let [a, b, x, y, h] = [a, b, x, y, h].map(|n| n as f64);
    let expected = [PI * a * b * h, x, y, h / 2.];
    let [s, t] = if quarter_turn { [b, a] } else { [a, b] };
    let out = audit(&job, expected, |[u, v, _]| {
        ((u - x) / s).hypot((v - y) / t) < 1.
    });
    out.report
}

#[test]
fn fifty_smooth_profiles_and_rigid_scaled_copies() {
    let mut seed = 0x5ca7_1023_5984u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = 8 + (seed % 13) as i64;
        let b = a + ((seed >> 13) % 10) as i64;
        let h = 3 + ((seed >> 30) % 28) as i64;
        let r = ellipse(a, b, h, [0, 0], false);
        let copy = ellipse(3 * a, 3 * b, 3 * h, [103 - i, -85 + i], true);
        assert_eq!(r, copy);
    }
}

#[test]
fn tall_prisms_keep_the_original_nurbs_walls() {
    for (a, b, h) in [(6, 6, 400), (12, 17, 800)] {
        let r = ellipse(a, b, h, [0, 0], false);
        assert_eq!(r.axial, 16);
        assert_eq!(r.after, r.before * r.axial);
        assert_eq!(r, ellipse(2 * a, 2 * b, 2 * h, [-23, 13], true));
    }
}

#[test]
fn tall_prisms_outside_the_certified_grid_refuse_atomically() {
    // Same profiles as above, still regular at unit height. Failure of
    // this finite search does not imply a geometric impossibility.
    for (a, b, h) in [(6, 6, 800), (12, 17, 1000)] {
        for (s, offset, turned) in [(1, [0, 0], false), (2, [-23, 13], true)] {
            let job = ellipse_job(a * s, b * s, h * s, offset, turned);
            let before = job.to_string();
            assert!(regular_section(&job).is_ok());
            assert!(matches!(refined_section(&job), Err(Failure::NoDyadicGrid)));
            assert_eq!(before, job.to_string());
        }
    }
}

#[test]
fn touching_or_blind_circles_and_excessive_height_refuse() {
    for s in [1, 3] {
        let stock = rect("stock", 0, 0, 24 * s, 20 * s, None);
        for job in [
            sketch(&stock, &[circle("cut", [20 * s, 0], 4 * s, 6 * s)], 6 * s),
            sketch(&stock, &[circle("cut", [s, 2 * s], 4 * s, 3 * s)], 6 * s),
            sketch(&disk(4 * s), &[], 100000 * s),
        ] {
            let before = job.to_string();
            assert!(refined_section(&job).is_err());
            assert_eq!(before, job.to_string());
        }
    }
}
