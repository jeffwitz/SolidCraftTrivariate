use solidcraft_trivariate::{
    json::{parse, Json},
    mechanical_job::{solve_certified_body, solve_composed_body},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
    volume_composition::{ComposedBody, Envelope},
    Evaluation,
};

const NM: i64 = 1_000_000;
const BOX: [[i64; 2]; 3] = [[-4 * NM, 16 * NM]; 3];

fn pocket() -> NurbsBody {
    NativeFeature::from_json(
        &parse(include_str!(
            "../docs/reviews/compact-pocket-fillet-rails/native-feature.json"
        ))
        .unwrap(),
    )
    .unwrap()
    .definition_body()
    .unwrap()
}

fn job() -> Json {
    parse(
        &include_str!("regressions/pocket_source_domain/mechanical_job.json")
            .replace("coordinate_mm\": 13", "coordinate_mm\": 8"),
    )
    .unwrap()
}

fn num(j: &Json, key: &str) -> f64 {
    j.field(key).unwrap().number().unwrap()
}
fn close(x: f64, y: f64, t: f64) {
    assert!((x - y).abs() <= t * y.abs().max(1.), "{x} vs {y}");
}

fn shear(sign: i64) -> Envelope {
    // x += sign * ((z+4)/20)^2 mm
    let controls = (0..12)
        .map(|i| [if i % 3 == 2 { sign * NM } else { 0 }, 0, 0])
        .collect::<Vec<_>>();
    Envelope::new(BOX, [1, 1, 2], &controls).unwrap()
}

#[test]
fn generated_translated_permuted_and_scaled_quadratic_maps() {
    let mut seed = 0x9fe0_a773_u32;
    let mut draw = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(seed % 101) - 50
    };
    for i in 0..60 {
        let a = i % 3;
        let b = (a + 1) % 3;
        let origin = [draw(), draw(), draw()];
        let length = 8 + (draw().abs() % 20);
        let bounds = origin.map(|x| [x * NM, (x + length) * NM]);
        let k = if i % 2 == 0 { 1 } else { -1 };
        let offsets = (0..27)
            .map(|j| {
                let mut v = [0; 3];
                if [j / 9, j / 3 % 3, j % 3][b] == 2 {
                    v[a] = k * length * NM / 4;
                }
                v
            })
            .collect::<Vec<_>>();
        let h = Envelope::new(bounds, [2; 3], &offsets).unwrap();
        let pos = origin.map(|x| x as f64 + length as f64 * (50 + draw()) as f64 / 100.);
        let t = (pos[b] - origin[b] as f64) / length as f64;
        let tangents = [[1., 2., -3.], [2., -1., 4.], [-1., 5., 1.]];
        let out = h
            .apply(Evaluation {
                position: pos,
                jacobian_columns: tangents,
            })
            .unwrap();
        for j in 0..3 {
            close(
                out.position[j],
                pos[j]
                    + if j == a {
                        (k * length) as f64 * t * t / 4.
                    } else {
                        0.
                    },
                1e-12,
            );
            for m in 0..3 {
                close(
                    out.jacobian_columns[m][j],
                    tangents[m][j]
                        + if j == a {
                            k as f64 * t * tangents[m][b] / 2.
                        } else {
                            0.
                        },
                    1e-12,
                );
            }
        }
    }
}

#[test]
fn native_fillet_and_oriented_trace_follow_the_same_envelope() {
    let body = pocket();
    let model = ComposedBody::new(&body, vec![shear(1)]).unwrap();
    let a = model.span(&body.parents[0].id, 2).unwrap();
    let b = model.span(&body.parents[3].id, 2).unwrap();
    for i in 0..=8 {
        let t = i as f64 / 8.;
        for r in [0., 0.5, 1.] {
            let u = a.evaluate([0., r, t]).unwrap();
            let v = b.evaluate([r, 0., t]).unwrap();
            for j in 0..3 {
                close(u.position[j], v.position[j], 1e-11);
                close(u.jacobian_columns[2][j], v.jacobian_columns[2][j], 1e-11);
            }
        }
    }
    assert!(a.evaluate([1.1, 0., 0.]).is_err());
}

#[test]
fn certified_fillet_solve_and_inverse() {
    let body = pocket();
    let before = body.to_json();
    let j = job();
    let base = solve_certified_body(&body, &j).unwrap();
    let energy = num(&base, "strain_energy_n_mm");
    for sign in [1, -1] {
        let chain = if sign == 1 {
            vec![shear(1)]
        } else {
            vec![shear(1), shear(-1)]
        };
        let model = ComposedBody::new(&body, chain).unwrap();
        let out = solve_composed_body(&model, &j).unwrap();
        eprintln!(
            "layers={} U={} V={} residual={}",
            num(&out, "envelope_count"),
            num(&out, "strain_energy_n_mm"),
            num(&out, "integrated_volume_mm3"),
            num(&out, "relative_residual")
        );
        for k in [
            "parents",
            "cells",
            "scalar_dofs",
            "free_dofs",
            "volume_quadrature_points",
        ] {
            assert_eq!(num(&base, k), num(&out, k))
        }
        assert_eq!(num(&out, "parents"), 5.);
        assert_eq!(num(&out, "cells"), 13.);
        assert!(num(&out, "relative_residual") < 1e-8);
        close(
            num(&out, "integrated_volume_mm3"),
            num(&base, "integrated_volume_mm3"),
            1e-10,
        );
        if sign == 1 {
            assert!((num(&out, "strain_energy_n_mm") - energy).abs() > 1e-8)
        } else {
            close(num(&out, "strain_energy_n_mm"), energy, 1e-10)
        }
    }
    assert_eq!(body.to_json(), before);
}

#[test]
fn stretch_matches_independent_materialized_parent_controls() {
    let body = pocket();
    let offsets = (0..8)
        .map(|i| [BOX[0][i / 4] / 4, 0, 0])
        .collect::<Vec<_>>();
    let model =
        ComposedBody::new(&body, vec![Envelope::new(BOX, [1; 3], &offsets).unwrap()]).unwrap();
    let mut explicit = body.clone();
    for p in &mut explicit.parents {
        for v in &mut p.controls {
            *v = [5 * v[0], 4 * v[1], 4 * v[2], 4 * v[3]];
        }
    }
    let j = job();
    let a = solve_certified_body(&explicit, &j).unwrap();
    let b = solve_composed_body(&model, &j).unwrap();
    for k in [
        "integrated_volume_mm3",
        "strain_energy_n_mm",
        "compliance_n_mm",
    ] {
        close(num(&a, k), num(&b, k), 1e-10)
    }
    for k in ["reaction_force_n", "applied_force_n"] {
        for (x, y) in a
            .field(k)
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .zip(b.field(k).unwrap().items().unwrap())
        {
            close(x.number().unwrap(), y.number().unwrap(), 1e-8);
        }
    }
}

#[test]
fn reject_fold_range_and_stale_physical_selector() {
    assert!(Envelope::new(BOX, [1; 3], &[[0; 3]; 7]).is_err());
    let mut offsets = [[0; 3]; 8];
    offsets[4][0] = -20 * NM;
    assert!(Envelope::new(BOX, [1; 3], &offsets).is_err());
    let body = pocket();
    let tiny = Envelope::new([[0, NM]; 3], [1; 3], &[[0; 3]; 8]).unwrap();
    assert!(ComposedBody::new(&body, vec![tiny]).is_err());
    let shift = Envelope::new(BOX, [1; 3], &[[0, 0, NM]; 8]).unwrap();
    let model = ComposedBody::new(&body, vec![shift]).unwrap();
    assert!(solve_composed_body(&model, &job())
        .unwrap_err()
        .contains("selector axis"));
}

// Displacement in mm: 1e-6 x(10-x)y(10-y)z(8-z) e_x.
// Each pair of exterior datum planes is pointwise fixed. Bernstein controls
// are written on the larger box that contains the rational control hull.
fn anchored() -> Envelope {
    let mut controls = Vec::new();
    for x in [-56, 124, -96] {
        for y in [-56, 124, -96] {
            for z in [-48, 112, -128] {
                controls.push([x * y * z, 0, 0]);
            }
        }
    }
    Envelope::new(BOX, [2; 3], &controls).unwrap()
}

fn section_radius(model: &ComposedBody, name: &str) -> f64 {
    let span = model.span(name, 2).unwrap();
    let [a, b, c] = [0., 0.5, 1.].map(|t| span.evaluate([0.5, 1., t]).unwrap().position);
    let distance = |x: [f64; 3], y: [f64; 3]| (x[0] - y[0]).hypot(x[2] - y[2]);
    for point in [a, b, c] {
        close(point[1], a[1], 1e-12);
    }
    let twice_area = ((b[0] - a[0]) * (c[2] - a[2]) - (c[0] - a[0]) * (b[2] - a[2])).abs();
    distance(a, b) * distance(b, c) * distance(c, a) / (2. * twice_area)
}

#[test]
fn anchored_warp_moves_material_without_preserving_the_design_radius() {
    let body = pocket();
    let h = anchored();
    for axis in 0..3 {
        for x in [0., [10., 10., 8.][axis]] {
            let mut p = [4., 5., 6.];
            p[axis] = x;
            let out = h
                .apply(Evaluation {
                    position: p,
                    jacobian_columns: [[0.; 3]; 3],
                })
                .unwrap();
            for k in 0..3 {
                close(out.position[k], p[k], 1e-12);
            }
        }
    }
    let base = ComposedBody::new(
        &body,
        vec![Envelope::new(BOX, [1; 3], &[[0; 3]; 8]).unwrap()],
    )
    .unwrap();
    let model = ComposedBody::new(&body, vec![h]).unwrap();
    let name = &body.parents[0].id;
    let r0 = section_radius(&base, name);
    let r1 = section_radius(&model, name);
    eprintln!("three-point section radius {r0} -> {r1}");
    close(r0, 0.125, 1e-10);
    assert!((r1 - r0).abs() > 1e-5);
    let solution = solve_composed_body(&model, &job()).unwrap();
    assert!(num(&solution, "relative_residual") < 1e-8);
    eprintln!(
        "anchored U={} V={}",
        num(&solution, "strain_energy_n_mm"),
        num(&solution, "integrated_volume_mm3")
    );
}

#[test]
fn metric_contracts_use_exact_control_differences() {
    use solidcraft_trivariate::volume_composition::MetricEffect;
    let body = pocket();
    let translation = Envelope::new(BOX, [1; 3], &[[NM, -NM, 0]; 8]).unwrap();
    assert_eq!(translation.metric(), &MetricEffect::Rigid);
    let translated = ComposedBody::new(&body, vec![translation]).unwrap();
    translated.require_rigid().unwrap();
    close(
        section_radius(&translated, &body.parents[0].id),
        0.125,
        1e-10,
    );
    let mut offsets = (0..8)
        .map(|i| [i / 4, i / 2 % 2, i % 2].map(|v| BOX[0][v] / 4))
        .collect::<Vec<_>>();
    let uniform = Envelope::new(BOX, [1; 3], &offsets).unwrap();
    assert_eq!(
        uniform.metric(),
        &MetricEffect::Similarity {
            squared_scale: num_rational::BigRational::new(25.into(), 16.into())
        }
    );
    let scaled = ComposedBody::new(&body, vec![uniform]).unwrap();
    assert!(scaled.require_rigid().is_err());
    close(
        section_radius(&scaled, &body.parents[0].id),
        0.125 * 1.25,
        1e-10,
    );
    for o in &mut offsets {
        o[1] = 0;
    }
    assert_eq!(
        Envelope::new(BOX, [1; 3], &offsets).unwrap().metric(),
        &MetricEffect::Affine
    );
    offsets[0][0] += 1;
    assert_eq!(
        Envelope::new(BOX, [1; 3], &offsets).unwrap().metric(),
        &MetricEffect::FreeForm
    );
    assert!(ComposedBody::new(&body, vec![anchored()])
        .unwrap()
        .require_rigid()
        .is_err());
}
