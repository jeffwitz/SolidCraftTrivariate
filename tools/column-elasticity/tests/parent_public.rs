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
