//! Independent force, volume and affine field checks on the complete native revision.
use super::{fields, parse, reference::*, Json, NativeFeature};
use solidcraft_trivariate::{
    json::object,
    mechanical_job::{solve_certified_polynomial_native, SingularQuadrature},
};

fn traction(target: &str, plane: Option<i64>, force: [f64; 3]) -> Json {
    let mut selector = object([("feature", Json::String(target.into()))]);
    if let Some(z) = plane {
        fields(&mut selector).insert(
            "plane".into(),
            object([
                ("axis", Json::Number("2".into())),
                ("coordinate_mm", Json::Number(z.to_string())),
            ]),
        );
    }
    object([
        ("select", selector),
        (
            "vector_mpa",
            Json::Array(force.map(|t| Json::Number(t.to_string())).to_vec()),
        ),
    ])
}

fn job() -> Json {
    parse(include_str!("orthogonal_pressure.json")).unwrap()
}

fn solve(part: &Part, p: Placement, job: &Json, feature: &NativeFeature) -> Json {
    let result =
        solve_certified_polynomial_native(&feature.to_json(), job, SingularQuadrature::Auto, false)
            .unwrap();
    let volume = result
        .field("integrated_volume_mm3")
        .unwrap()
        .number::<f64>()
        .unwrap();
    let expected_volume = (part.volume() * p.scale.pow(3)) as f64;
    assert!(
        (volume - expected_volume).abs() <= 1e-10 * expected_volume,
        "{volume} vs {expected_volume}"
    );
    assert_eq!(result.field("engine").unwrap().text(), Ok("rust"));
    assert_eq!(
        result.field("parents").unwrap().number::<usize>(),
        Ok(feature.body().parents.len())
    );
    assert_eq!(
        result.field("cells").unwrap().number::<usize>(),
        Ok(feature.body().validate_structure().unwrap().spans)
    );
    result
}

// One MPa normal traction. Areas come from the sketch, not from summing
// selected regions. A missed or duplicate floor strip must fail.
fn check_load(part: &Part, p: Placement, job: &Json, direction: [f64; 3], area: i64) {
    let result = solve(part, p, job, &part.compile(p).unwrap());
    for (key, sign) in [("applied_force_n", 1.), ("reaction_force_n", -1.)] {
        let values = result.field(key).unwrap().items().unwrap();
        assert_eq!(values.len(), 3);
        for (c, &t) in direction.iter().enumerate() {
            let force = values[c].number::<f64>().unwrap();
            let expected = sign * t * (area * p.scale.pow(2)) as f64;
            assert!(
                (force - expected).abs() < 1e-7,
                "{} {p:?} {key}[{c}] {force} vs {expected}",
                part.name
            );
        }
    }
}

#[test]
fn polynomial_support_reaction() {
    for part in [twin(), series(), split_floor()] {
        for p in COPIES {
            check_load(&part, p, &job(), [0., 0., -1.], part.area());
        }
    }
}

#[test]
fn polynomial_blind_floor_reaction() {
    for part in [twin(), series(), split_floor()] {
        let [left, right, bottom, top] = part.side;
        let removed: i64 = part
            .wells
            .iter()
            .filter(|[_, _, y, v]| *y < part.depth && part.depth < *v)
            .map(|&[a, b, _, _]| (right.min(b) - left.max(a)).max(0))
            .sum();
        let area = (right - left - removed) * (top - bottom);
        let target = format!("feature/{}/floor", part.id("slot"));
        for p in COPIES {
            let [a, b, d] = p.frame.map(|n| n as f64);
            let direction = [-b / d, a / d, 0.];
            let mut j = job();
            fields(&mut j).insert(
                "loads".into(),
                Json::Array(vec![traction(&target, None, direction)]),
            );
            check_load(&part, p, &j, direction, area);
        }
    }
}

// With nu = 0 and the bottom fixed, sigma_zz = -1 is realized by
// u = (0,0,-z/E). Free vertical sides see zero traction. The two horizontal
// surfaces *inside* the blind cut require opposite applied tractions.
#[test]
fn affine_compression_across_openings() {
    for part in [twin(), series(), split_floor()] {
        for p in COPIES {
            let mut j = job();
            let mat = fields(&mut j).get_mut("material").unwrap();
            fields(mat).insert("poisson".into(), Json::Number("0".into()));
            let young = mat.field("young_mpa").unwrap().number::<f64>().unwrap();
            let Json::Array(loads) = fields(&mut j).get_mut("loads").unwrap() else {
                unreachable!()
            };
            let target = format!("feature/{}/wall", part.id("slot"));
            for (height, sign) in [(part.side[2], -1.), (part.side[3], 1.)] {
                loads.push(traction(&target, Some(height * p.scale), [0., 0., sign]));
            }
            let f = part.compile(p).unwrap();
            let result = solve(&part, p, &j, &f);
            let energy = result
                .field("strain_energy_n_mm")
                .unwrap()
                .number::<f64>()
                .unwrap();
            let expected = (part.volume() * p.scale.pow(3)) as f64 / (2. * young);
            assert!(
                (energy - expected).abs() < 1e-8 * expected,
                "{energy} vs {expected}"
            );
            check_coefficients(&result, &f, young, (part.size[2] * p.scale) as f64);
        }
    }
}

fn check_coefficients(result: &Json, f: &NativeFeature, young: f64, height: f64) {
    let mut seen = std::collections::BTreeSet::new();
    for cell in result.field("sampled_cells").unwrap().items().unwrap() {
        let i = cell.field("patch").unwrap().number::<usize>().unwrap();
        let parent = &f.body().parents[i];
        assert_eq!(
            cell.field("native_parent_id").unwrap().text().unwrap(),
            parent.id
        );
        let start = cell.field("domain").unwrap().items().unwrap()[2]
            .items()
            .unwrap()[0]
            .number::<f64>()
            .unwrap();
        let k = (start * (parent.shape[2] - 1) as f64).round() as usize;
        assert!(k + 1 < parent.shape[2] && seen.insert((i, k)));
        // Axial interpolation is linear between consecutive controls. Read
        // these directly, not through the solver's geometry evaluator.
        let z = [k, k + 1].map(|j| {
            let [_, _, v, w] = parent.controls[j];
            v as f64 / w as f64
        });
        let nodes = cell.field("u_mm").unwrap().items().unwrap();
        assert_eq!(nodes.len(), 27);
        for (n, u) in nodes.iter().enumerate() {
            let z = z[0] + (z[1] - z[0]) * (n % 3) as f64 / 2.;
            let components = u.items().unwrap();
            assert_eq!(components.len(), 3);
            for (a, value) in components.iter().zip([0., 0., -z / young]) {
                let got = a.number::<f64>().unwrap();
                assert!(
                    (got - value).abs() < 1e-8 * height / young,
                    "{got} vs {value}"
                );
            }
        }
    }
    assert_eq!(
        seen.len(),
        f.body()
            .parents
            .iter()
            .map(|p| p.shape[2] - 1)
            .sum::<usize>()
    );
}
