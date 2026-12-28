//! The public histories are inputs only. For upright columns with all upward
//! caps equally loaded, bottom fixed and zero Poisson ratio the exact stress
//! is uniform, regardless of pocket depth, outside contour or partition.
use column_elasticity::parents::{solve, Problem};
use solidcraft_trivariate::{json::parse, section_patches::columns::placed_cells_wide};
use std::path::Path;

#[test]
fn parent_public_compression() -> Result<(), Box<dyn std::error::Error>> {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/regressions/closed_arc_columns/cases");
    let solidcraft_trivariate::json::Json::Object(cases) = parse(include_str!(
        "../../../tests/regressions/closed_arc_columns/expected.json"
    ))?
    else {
        return Err("invalid corpus manifest".into());
    };
    let mut admitted = 0;
    for (name, row) in cases {
        let file = source.join(format!("{name}.export.json"));
        let history = parse(&std::fs::read_to_string(&file)?)?;
        let result = placed_cells_wide(&history, None);
        if row.field("class")?.text()? == "horizontal" {
            assert!(result.is_err(), "review the newly supported source class");
            continue;
        }
        let (built, _) = result?;
        admitted += 1;
        let volume: f64 = row.field("volume_mm3")?.number()?;
        let b = &built.body;
        let select = |upper| {
            b.boundary_regions
                .iter()
                .enumerate()
                .filter_map(|(i, f)| (f.region.axis == 2 && f.region.upper == upper).then_some(i))
                .collect()
        };
        let p = Problem {
            fixed: select(false),
            loaded: select(true),
            pressure: 1.,
            young: 10000.,
            poisson: 0.,
            spacing: 40.,
            depth: 0,
            order: 8,
        };
        let field = solve(b, &p)?;
        assert_eq!(field.parents, b.parents.len());
        assert!((field.volume / volume - 1.).abs() < 1e-8, "{file:?} volume");
        let delta = 2. * field.energy * p.young / (volume * p.pressure.powi(2)) - 1.;
        assert!(delta.abs() < 1e-8, "{file:?} energy {delta}");
        for j in 0..field.parents {
            let s = field.sample(j, [0.316, 0.472, 0.64])?;
            for k in 0..3 {
                for l in 0..3 {
                    let target = if k == 2 && l == 2 { -p.pressure } else { 0. };
                    assert!(
                        (s.stress[k][l] - target).abs() < 1e-7,
                        "{file:?} parent {j}"
                    );
                }
            }
        }
        println!(
            "{}  parents {}  spans {}  free {}",
            file.display(),
            field.parents,
            field.spans,
            field.free
        );
    }
    assert!(admitted >= 19);
    Ok(())
}

#[test]
fn parent_curved_pressure_preserves_the_design_partition() -> Result<(), Box<dyn std::error::Error>>
{
    use solidcraft_trivariate::{
        constraint_system::Ratio, section_patches::floor_round::round_floor,
    };
    let raw = include_str!(
        "../../../tests/regressions/closed_arc_columns/cases/blind_obround_slot.export.json"
    );
    let (built, _) = placed_cells_wide(&parse(raw)?, None)?;
    let b = round_floor(
        &built.body,
        "composite/feature-2,feature-3,feature-4/end",
        "round",
        Ratio::new(1, 1)?,
    )?;
    let select = |role| {
        b.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                (f.lineage.field("role").and_then(|v| v.text()).ok() == Some(role)).then_some(i)
            })
            .collect()
    };
    let mut p = Problem {
        fixed: select("cap_start"),
        loaded: select("floor_round"),
        pressure: 1.,
        young: 70000.,
        poisson: 0.33,
        spacing: 30.,
        depth: 0,
        order: 8,
    };
    // On the whole round the sideways components cancel. The projected
    // area is the difference of the outer and inner stadium areas.
    let area = 2. * 30. + std::f64::consts::PI * (25. - 16.);
    let mut energy = None;
    for (axis, scale) in [(0, 1), (1, 3)] {
        let mut posed = b.clone();
        for v in &mut posed.parents {
            for h in &mut v.controls {
                for i in 0..3 {
                    h[i] = h[i] * scale + (7 - 2 * i as i128) * h[3]
                }
                h[..3].rotate_right(axis);
            }
        }
        let before = posed.to_json();
        p.spacing = 30. * scale as f64;
        let f = solve(&posed, &p)?;
        assert_eq!(f.parents, built.body.parents.len());
        assert_eq!(posed.to_json(), before);
        for i in 0..3 {
            let force = if i == (2 + axis) % 3 {
                -area * (scale * scale) as f64
            } else {
                0.
            };
            assert!((f.applied[i] - force).abs() < 1e-7);
            assert!((f.reaction[i] + force).abs() < 1e-7);
        }
        let normalized = f.energy / (scale as f64).powi(3);
        let reference = *energy.get_or_insert(normalized);
        assert!((normalized / reference - 1.).abs() < 1e-8);
    }
    Ok(())
}

#[test]
fn public_rounded_parent_queries() -> Result<(), Box<dyn std::error::Error>> {
    use column_elasticity::parents::Geometry;
    use solidcraft_trivariate::{
        constraint_system::Ratio, section_patches::floor_round::round_floor,
    };
    let raw = include_str!(
        "../../../tests/regressions/closed_arc_columns/cases/rounded_pocket_blind.export.json"
    );
    let (built, _) = placed_cells_wide(&parse(raw)?, None)?;
    let b = round_floor(
        &built.body,
        "composite/feature-2,feature-3,feature-4,feature-5,feature-6,feature-7/end",
        "test-round",
        Ratio::new(1, 1)?,
    )?;
    let map = Geometry::new(&b, 8)?;
    // Steiner's area formula integrated through the quarter-circle meridian.
    let pi = std::f64::consts::PI;
    let floor = 40. * 28. - (4. - pi) * 16.;
    let rim = 2. * (40. + 28. - 16.) + 8. * pi;
    let volume = 80. * 50. * 10. - 6. * floor + rim * (1. - pi / 4.) - pi * (5. / 3. - pi / 2.);
    assert!((map.volume - volume).abs() < 1e-7 * volume);
    assert_eq!(map.faces.len(), b.boundary_regions.len());
    for x in [
        [80., 0., 0.],
        [40., 25., 4.],
        [40., 11., 7.],
        [35., 12. - 0.5_f64.sqrt(), 5. - 0.5_f64.sqrt()],
    ] {
        assert!(map.locate(x, 1e-8).is_some(), "{x:?}");
    }
    for x in [
        [40., 25., 4.01],
        [20., 25., 12.],
        [40., 11.1, 5.],
        [f64::NAN, 0., 0.],
    ] {
        assert!(map.locate(x, 1e-8).is_none());
    }
    Ok(())
}

#[test]
fn partial_clamp_ends_inside_a_single_span() -> Result<(), Box<dyn std::error::Error>> {
    use column_elasticity::host::Volumes;
    use solidcraft_trivariate::constraint_system::Ratio;
    use std::collections::BTreeMap;
    let input = include_str!(
        "../../../tests/regressions/closed_arc_columns/cases/rect_sketch_plate.export.json"
    );
    let source = Volumes::build(input)?;
    let cut = Ratio::new(1, 3)?;
    assert_eq!(source.count(), 1);
    assert!(!source.body().parents[0].knots[0].contains(&cut));
    let design = source.body().parents.clone();
    let part = source.with_wall_cuts(BTreeMap::from([(0, vec![cut])]))?;
    let b = part.body();
    let support = &b.boundary_regions[0].region;
    assert_eq!((support.axis, support.upper), (1, false));
    let loaded = b
        .boundary_regions
        .iter()
        .position(|f| f.region.axis == 1 && f.region.upper)
        .unwrap();
    let p = Problem {
        fixed: [0].into(),
        loaded: [loaded].into(),
        pressure: 1.,
        young: 70000.,
        poisson: 0.33,
        spacing: 200.,
        depth: 1,
        order: 5,
    };
    let field = solve(b, &p)?;
    assert_eq!(field.parents, 1);
    assert_eq!(b.parents, design);
    assert_eq!(
        field.knots()[0][0]
            .iter()
            .filter(|&&t| t == 1. / 3.)
            .count(),
        3
    );
    for t in [0.1, 0.2, 1. / 3.] {
        assert!(field
            .sample(0, [t, 0., 0.5])?
            .displacement
            .iter()
            .all(|d| d.abs() < 1e-12));
    }
    assert!(field
        .sample(0, [0.8, 0., 0.5])?
        .displacement
        .iter()
        .any(|d| d.abs() > 1e-8));
    for d in 0..3 {
        assert!((field.applied[d] + field.reaction[d]).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn isolated_vertex_bulk_rule() -> Result<(), Box<dyn std::error::Error>> {
    use solidcraft_trivariate::{
        constraint_system::Ratio, section_patches::floor_round::round_floor,
    };
    let input = include_str!(
        "../../../tests/regressions/closed_arc_columns/cases/pocket_one_rounded_corner.export.json"
    );
    let (built, _) = placed_cells_wide(&parse(input)?, None)?;
    let body = round_floor(
        &built.body,
        "composite/feature-2,feature-3,feature-4/end",
        "finish",
        Ratio::new(1, 1)?,
    )?;
    let mut p = Problem {
        fixed: [14].into(),
        loaded: [8].into(),
        pressure: 1.,
        young: 70000.,
        poisson: 0.33,
        spacing: 30.,
        depth: 0,
        order: 8,
    };
    let a = solve(&body, &p)?;
    assert_eq!(a.singular_vertices.len(), 1);
    let (id, uvw) = a.singular_vertices[0];
    assert!(a.sample(id, uvw).is_err());
    p.order = 10;
    let b = solve(&body, &p)?;
    for f in [&a, &b] {
        assert!((f.applied[0] + 500.).abs() < 1e-5);
        for j in 0..3 {
            assert!((f.applied[j] + f.reaction[j]).abs() < 1e-5);
        }
        assert!(f.energy > 0.);
    }
    assert_eq!(a.free, b.free);
    assert!((a.volume / b.volume - 1.).abs() < 1e-6);
    assert!((a.energy / b.energy - 1.).abs() < 1e-4);
    Ok(())
}

// A constant strain patch cannot reveal a locked trace. This load bends
// the floor under a clamp ending on an internal contact.
#[test]
fn clamp_above_a_free_floor() -> Result<(), Box<dyn std::error::Error>> {
    let history = include_str!(
        "../../../tests/regressions/closed_arc_columns/cases/blind_obround_slot.export.json"
    );
    let (built, _) = placed_cells_wide(&parse(history)?, None)?;
    let b = &built.body;
    let p = Problem {
        fixed: [54, 55].into(),
        loaded: [40].into(),
        pressure: 1.,
        young: 70000.,
        poisson: 0.33,
        spacing: 12.,
        depth: 3,
        order: 8,
    };
    let a = solve(b, &p)?;
    let s = a.sample(20, [0.; 3])?;
    let norm = s.displacement.iter().map(|x| x * x).sum::<f64>().sqrt();
    println!(
        "{} free, energy {}, displacement {}",
        a.free, a.energy, norm
    );
    assert_eq!(s.position, [80., 0., 0.]);
    assert!((a.applied[0] + 500.).abs() < 1e-6);
    assert!((a.applied[0] + a.reaction[0]).abs() < 1e-5);
    assert!((0.392..0.395).contains(&a.energy), "energy {}", a.energy);
    assert!((0.0025..0.0028).contains(&norm));
    Ok(())
}

/// A pair of planar contacts has a nonconstant rational denominator ratio.
/// Uniform compression cannot catch the resulting loss of trace freedom.
#[test]
fn separated_bore_clamp_on_a_pocketed_plate() -> Result<(), Box<dyn std::error::Error>> {
    let recipe = parse(include_str!(
        "../../../tests/regressions/parent_weight_contact.json"
    ))?;
    let (built, _) = placed_cells_wide(&recipe, None)?;
    let b = built.body;
    let select = |op: &str, edge: Option<&str>| {
        b.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                let owner = f.lineage.field("operation_id").and_then(|v| v.text()).ok();
                let side = f
                    .lineage
                    .field("sketch_entity_id")
                    .and_then(|v| v.text())
                    .ok();
                (owner == Some(op) && (edge.is_none() || side == edge)).then_some(i)
            })
            .collect()
    };
    let p = Problem {
        fixed: select("feature-3", None),
        loaded: select("feature-1", Some("feature-1/3")),
        young: 70000.,
        poisson: 0.33,
        pressure: 1.,
        spacing: 6.,
        depth: 3,
        order: 8,
    };
    assert_eq!(p.fixed.len(), 4);
    assert_eq!(p.loaded.len(), 1);
    let before = b.to_json();
    let field = solve(&b, &p)?;
    assert_eq!(before, b.to_json());
    assert!((field.applied[0] - 500.).abs() < 1e-6);
    assert!((field.reaction[0] + 500.).abs() < 1e-6);
    assert!(
        (0.469..0.471).contains(&field.energy),
        "{} N mm",
        field.energy
    );
    println!("bore clamp: {} free, {} N mm", field.free, field.energy);
    Ok(())
}
