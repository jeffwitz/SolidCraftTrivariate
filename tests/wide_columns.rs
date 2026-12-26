//! Constructor regressions. Use exact physical corners as an independent
//! oracle for generated boxes, including coordinates beyond the i64 gauge.
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::{NurbsBody, WideNurbsBody},
    section_patches::columns::{placed_cells, placed_cells_wide},
};

fn brick(start: [i32; 3], size: [i32; 3], scale: i32) -> Json {
    let [x, y, z] = start;
    let [u, v, w] = size;
    parse(&format!(r#"{{"script":{{"commands":[{{"command":"timeline.add","params":{{"feature":{{"id":1,"type":"box","corner":[{x}e{scale},{y}e{scale},{z}e{scale}],"length":{u}e{scale},"width":{v}e{scale},"height":{w}e{scale},"operation":"new_body","suppressed":false}}}}}}]}}}}"#)).unwrap()
}

#[test]
fn seeded_exact_boxes_in_two_physical_frames() {
    let mut seed = 527u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed % 9) as i32 + 8
    };
    for _ in 0..50 {
        let [u, v, w] = [next(), next(), next()];
        let x = next();
        for (start, size, scale) in [([0; 3], [u, v, w], 0), ([-x - v, 7, 3], [v, u, w], -21)] {
            let history = brick(start, size, scale);
            let (section, contacts) = placed_cells_wide(&history, None).unwrap();
            assert!(contacts.is_empty());
            let encoded = section.body.to_json();
            let read = WideNurbsBody::from_json(&encoded).unwrap();
            assert_eq!(read, section.body);
            let step = read.export_step_wide().unwrap();
            assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
            assert_eq!(read.to_json(), encoded);
            if scale == 0 {
                assert_eq!(placed_cells(&history).unwrap().0.body.to_json(), encoded);
            } else {
                assert!(NurbsBody::from_json(&encoded).is_err());
                assert!(placed_cells(&history).is_err());
            }
            let denominator = BigInt::from(10).pow(scale.unsigned_abs());
            for d in 0..3 {
                let values: Vec<_> = read
                    .parents
                    .iter()
                    .flat_map(|p| &p.controls)
                    .map(|h| Q::new(h[d].into(), h[3].into()))
                    .collect();
                assert_eq!(
                    values.iter().min(),
                    Some(&Q::new(start[d].into(), denominator.clone()))
                );
                assert_eq!(
                    values.iter().max(),
                    Some(&Q::new((start[d] + size[d]).into(), denominator.clone()))
                );
            }
        }
    }
}

#[test]
fn two_flats_reproduce_the_checked_experiment() {
    let input = parse(include_str!(
        "regressions/material_cells/24_two_flats_on_round_stock.export.json"
    ))
    .unwrap();
    let saved = input.clone();
    assert!(placed_cells(&input).is_err());
    let (section, contacts) = placed_cells_wide(&input, None).unwrap();
    assert_eq!(contacts.len(), 4);
    let expected = parse(include_str!(
        "../tools/column-elasticity/references/gestures_24_two_flats_on_round_stock.body.json"
    ))
    .unwrap();
    assert_eq!(section.body.to_json(), expected);
    let mut invalid = section.body.clone();
    invalid.boundary_regions.pop();
    assert!(invalid.export_step_wide().is_err());
    let step = section.body.export_step_wide().unwrap();
    assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    assert_eq!(section.body.to_json(), expected);
    assert!(section
        .body
        .parents
        .iter()
        .flat_map(|p| p.controls.iter().flatten())
        .any(|&v| i64::try_from(v).is_err()));
    assert!(placed_cells_wide(&input, Some(&parse("0").unwrap())).is_err());
    assert_eq!(saved, input);
}

#[test]
fn physical_limits_and_near_misses() {
    for path in std::fs::read_dir(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/regressions/material_cell_limits"
    ))
    .unwrap()
    {
        let path = path.unwrap().path();
        if path.extension().and_then(|s| s.to_str()) != Some("json") {
            continue;
        }
        let source = parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        let (result, _) = placed_cells_wide(&source, None).unwrap();
        let saved = result.body.to_json();
        assert_eq!(WideNurbsBody::from_json(&saved).unwrap(), result.body);
        result.body.export_step_wide().unwrap();
    }
    let unsupported = parse(include_str!(
        "regressions/material_cells/20_horizontal_hole.export.json"
    ))
    .unwrap();
    let before = unsupported.clone();
    assert!(placed_cells_wide(&unsupported, None).is_err());
    assert_eq!(unsupported, before);
}
