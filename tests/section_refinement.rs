//! The oracle for rectangular blocks is the diagonal Jacobian, not an
//! evaluation of the implementation's Gram comparisons.
#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, poly, rect, sketch};
use solidcraft_trivariate::{
    json::Json,
    nurbs_body::NurbsBody,
    section_patches::{
        quality::{refined_section, Failure, Level},
        regular_section,
    },
};

fn variants(p: &[[i64; 2]], height: i64) -> impl Iterator<Item = Json> + '_ {
    [
        (1, 0, 1, 0, 0),
        (0, 1, 1, -17, 95),
        (0, -3, 3, 111, -94),
        (3, 4, 5, 21, 5),
    ]
    .into_iter()
    .map(move |(a, b, s, x, y)| {
        let q = p
            .iter()
            .map(|[u, v]| [a * u - b * v + x, b * u + a * v + y])
            .collect::<Vec<_>>();
        sketch(&poly("stock", &q, None), &[], height * s)
    })
}

fn check_box(x: i64, y: i64, z: i64) {
    let small = x.min(y).min(z);
    let counts = [x, y, z].map(|d| {
        [1, 2, 4, 8, 16]
            .into_iter()
            .find(|&n| d <= n * 50 * small)
            .unwrap()
    });
    let cost = counts.iter().product::<i64>() as usize;
    for input in variants(&[[0, 0], [x, 0], [x, y], [0, y]], z) {
        let out = refined_section(&input).unwrap();
        let r = out.report;
        assert_eq!(
            (r.before, r.after, r.axial, r.angle_ceiling),
            (1, cost, counts[2] as usize, 1)
        );
        assert_eq!(
            r.level,
            match cost {
                1 => Level::A,
                2..=4 => Level::B,
                _ => Level::C,
            }
        );
        let old = regular_section(&input).unwrap();
        assert_eq!(out.body.boundary_regions, old.unit_prism().boundary_regions);
        assert_eq!(out.body.interfaces, old.unit_prism().interfaces);
        assert_eq!(out.body.parents.len(), 1);
        assert_eq!(out.body.parents[0].id, old.unit_prism().parents[0].id);
        assert_eq!(out.body.validate_structure().unwrap().spans, cost);
        assert_eq!(NurbsBody::from_json(&out.body.to_json()).unwrap(), out.body);
    }
}

#[test]
fn exact_inclusive_limit_and_common_height() {
    for n in [50, 51, 100, 101, 200, 201, 400, 401, 800] {
        check_box(n, 1, 1);
        check_box(1, 1, n);
    }
    check_box(200, 100, 1);
}

#[test]
fn seeded_orthogonal_prisms() {
    let mut rng = 0x44f03d67_u64;
    for _ in 0..50 {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
        let (w, h) = (
            2 + ((rng >> 16) % 13) as i64,
            51 + ((rng >> 32) % 740) as i64,
        );
        let mut dims = [w, w, w];
        dims[(rng % 3) as usize] *= h;
        check_box(dims[0], dims[1], dims[2]);
    }
}

#[test]
fn acute_design_angle_does_not_buy_a_volume_pass() {
    for n in [16, 24, 51] {
        let side = n * n + 1;
        // Equal lengths; cot(theta / 2) is exactly n.
        for job in variants(
            &[[0, 0], [side, 0], [2 * n * n, 2 * n], [n * n - 1, 2 * n]],
            side,
        ) {
            let saved = job.to_string();
            let result = refined_section(&job);
            if n > 50 {
                assert!(matches!(result, Err(Failure::Angle { .. })), "{result:?}");
            } else {
                let r = result.unwrap().report;
                assert_eq!(
                    (r.level, r.angle_ceiling, r.volume_ceiling, r.after),
                    (Level::A, n as usize, n as usize, 1)
                );
                assert!(!r.design_corners.is_empty());
            }
            assert_eq!(saved, job.to_string());
        }
    }
}

#[test]
fn budget_overflow_and_uncertified_inputs_refuse_atomically() {
    for (x, y) in [(801, 1), (401, 51)] {
        for job in variants(&[[0, 0], [x, 0], [x, y], [0, y]], 1) {
            let saved = job.to_string();
            let error = refined_section(&job).unwrap_err();
            if y == 1 {
                assert_eq!(error, Failure::NoDyadicGrid)
            } else {
                assert!(matches!(
                    error,
                    Failure::Cost {
                        before: 1,
                        minimum: 32,
                        ..
                    }
                ))
            }
            assert_eq!(job.to_string(), saved);
        }
    }
    let stock = rect("stock", 0, 0, 24, 20, None);
    let job = sketch(&stock, &[rect("hole", 0, 0, 2, 3, Some(3))], 6);
    let saved = job.to_string();
    assert!(refined_section(&job).is_err());
    assert_eq!(job.to_string(), saved);
}

#[test]
fn displaced_circle_has_real_walls_and_exact_volume() {
    // Same through opening previously rejected solely by the polygon guard.
    for (a, b, x, y, s) in [(24, 20, 1, 2, 1), (40, 48, -4, 2, 2)] {
        let stock = rect("stock", 0, 0, a, b, None);
        let job = sketch(&stock, &[circle("cut", [x, y], 4 * s, 6 * s)], 6 * s);
        curved::displaced_opening(&job, [x, y], 4 * s, 6 * s);
    }
}

#[test]
fn interval_counts_follow_the_parent_not_its_neighbors() {
    // Two straight pieces on each long side. Only one of the corresponding
    // intervals needs splitting. They still belong to one parent.
    let profile = [[0, 0], [32, 0], [96, 0], [96, 1], [32, 1], [0, 1]];
    for input in variants(&profile, 1) {
        let result = refined_section(&input).unwrap();
        let r = result.report;
        assert_eq!((r.before, r.after, r.axial), (2, 3, 1));
        assert_eq!(r.grids.len(), 1);
        assert_eq!(r.peak_spans, 3);
        assert_eq!(r.peak_parent, result.body.parents[0].id);
        assert_eq!(r.volume_ceiling, 32);
        assert_eq!(r.angle_ceiling, 1);
        assert_eq!(
            result.body.boundary_regions,
            regular_section(&input)
                .unwrap()
                .unit_prism()
                .boundary_regions
        );
    }
}

#[path = "section_refinement/curved.rs"]
mod curved;
