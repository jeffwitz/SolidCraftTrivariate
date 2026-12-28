//! An octant of the unit sphere projects to three unit quarter disks.
//! Integrate the identified region only, including its upright extension.
use column_elasticity::parents::{solve, Geometry, Problem};
use solidcraft_trivariate::{
    json::parse,
    section_patches::{columns::placed_cells_wide, floor_history::FloorRound},
};

#[test]
fn pressure_on_an_incident_round() -> Result<(), Box<dyn std::error::Error>> {
    let source = parse(include_str!(
        "../../../tests/regressions/rectangular_floor.export.json"
    ))?;
    let (built, _) = placed_cells_wide(&source, None)?;
    let history = parse(
        r#"{"steps":2,"script":{"commands":[
        {"command":"timeline.add","params":{"feature":{"type":"fillet","id":3,"turn":"auto","overflow":"keep_edges","edge_names":["F2:-x|F2:-z"],"edges":[[20,25,4]],"radius":"1 mm"}}},
        {"command":"timeline.add","params":{"feature":{"type":"fillet","id":4,"turn":"auto","overflow":"keep_edges","edge_names":["F2:+y|F2:-z"],"edges":[[40,35,4]],"radius":"1 mm"}}}
    ]}}"#,
    )?;
    let body = FloorRound::split(&history)?.unwrap().1.apply(&built.body)?;
    let geometry = Geometry::new(&body, 9)?;
    let select = |suffix: &str| {
        body.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| f.feature.ends_with(suffix).then_some(i))
            .collect()
    };
    let p = Problem {
        fixed: select("start"),
        loaded: select("/rolling-corner"),
        pressure: 1.,
        young: 70000.,
        poisson: 0.33,
        spacing: 80.,
        depth: 0,
        order: 9,
    };
    let area: f64 = p.loaded.iter().map(|&i| geometry.faces[i].area).sum();
    assert!((area - std::f64::consts::FRAC_PI_2).abs() < 1e-9);
    let s = solve(&body, &p)?;
    assert_eq!(s.singular_vertices.len(), 2);
    assert_eq!(s.parents, built.body.parents.len());
    assert!(s.degrees().iter().any(|d| d.contains(&4)));
    for (i, d) in [-1., 1., -1.].into_iter().enumerate() {
        let force = d * std::f64::consts::FRAC_PI_4;
        assert!((s.applied[i] - force).abs() < 1e-9);
        assert!((s.reaction[i] + force).abs() < 1e-9);
    }
    Ok(())
}
