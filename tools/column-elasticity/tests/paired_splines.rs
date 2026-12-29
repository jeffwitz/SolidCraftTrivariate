//! Native parent solve on the original closed spline operations. Select
//! the two surviving end planes by sketch lineage, independently of tiling.
#[path = "../../../tests/references/paired_splines.rs"]
mod profiles;
use column_elasticity::parents::{solve, Problem};

#[test]
fn paired_spline_parent_load() {
    for depth in [40, 48] {
        let (_, mut part, req) = profiles::request(depth);
        part.set_local_transverse_profile(req).unwrap();
        let saved = part.body().to_json();
        let body = part.prepared_analysis_parents().unwrap();
        assert_eq!(saved, part.body().to_json());
        assert_eq!(body.parents.len() > part.body().parents.len(), depth < 48);
        let retained = part
            .body()
            .parents
            .iter()
            .filter(|v| body.parent(&v.id).is_ok())
            .count();
        assert_eq!(
            part.body().parents.len() - retained,
            if depth == 40 { 2 } else { 0 }
        );
        let end = |id: &str| {
            body.boundary_regions
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    (f.lineage.field("sketch_entity_id").and_then(|v| v.text()) == Ok(id))
                        .then_some(i)
                })
                .collect()
        };
        let problem = Problem {
            fixed: end("l4"),
            loaded: end("l2"),
            pressure: 1.,
            young: 70000.,
            poisson: 0.33,
            spacing: 30.,
            depth: 0,
            order: 8,
        };
        eprintln!(
            "depth {depth} {} fixed, {} loaded",
            problem.fixed.len(),
            problem.loaded.len()
        );
        let field = solve(&body, &problem).unwrap();
        let volume = 167146.48387703078 - (depth - 40) as f64 * 343.6892570018766;
        eprintln!(
            "depth {depth} volume {} energy {} reaction {:?} free {}",
            field.volume, field.energy, field.reaction, field.free
        );
        assert!((field.volume - volume).abs() < 1.);
        assert!((field.applied[0] + 48. * 50.).abs() < 1e-6);
        for k in 0..3 {
            assert!((field.applied[k] + field.reaction[k]).abs() < 1e-5);
        }
        assert!(field.energy > 0. && field.residual < 1e-8);
    }
}
