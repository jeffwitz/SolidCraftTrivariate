use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::parse,
    mechanical_job::solve_certified_body,
    revision_transport::RevisionTransport,
    section_patches::NativeFeature,
};
#[allow(dead_code)]
#[path = "references/edge_generality_corpus.rs"]
mod corpus;
fn measure(n: i128, d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: d,
    }
}
fn fillet(d: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: measure(1, d),
    }
}
fn chamfer(d: i128) -> EdgeOperation {
    EdgeOperation::Chamfer {
        setback_first_mm: measure(1, d),
        setback_second_mm: measure(1, d + 1),
    }
}
fn pocket() -> NativeFeature {
    NativeFeature::from_json(
        &parse(include_str!(
            "../docs/reviews/compact-pocket-fillet-rails/native-feature.json"
        ))
        .unwrap(),
    )
    .unwrap()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 2e-12, "{x} vs {y}")
}
#[test]
fn radius_edit() {
    let f = pocket();
    let original = f.to_json();
    let change = RevisionTransport::replace_cap(&f, "pocket-a", true, fillet(4), 13).unwrap();
    assert_eq!(change.common_variant(), None);
    assert_eq!(change.cells().len(), 13);
    assert_eq!(change.target().body().parents.len(), 5);
    let mut arcs = 0;
    for cell in change.cells() {
        let [src, dst] = cell.domains();
        if src[2][0].numerator() != 63 {
            continue;
        }
        assert_eq!(dst[2][0].numerator(), 31);
        let region = f
            .body()
            .boundary_regions
            .iter()
            .find(|r| {
                r.region.parent_id == cell.parent_id() && r.feature == "feature/pocket-a/wall"
            })
            .unwrap();
        arcs += 1;
        for i in 0..=20 {
            for j in 0..=100 {
                let mut uvw = [i as f64 / 20., i as f64 / 20., j as f64 / 100.];
                uvw[region.region.axis] = if region.region.upper { 1. } else { 0. };
                let s = cell.evaluate(uvw).unwrap();
                let [x, y, z] = s.source.position;
                let rho = (x - 5.).hypot(y - 5.);
                let dr = rho - 2.;
                close((dr - 0.125).hypot(z - 7.875), 0.125);
                // At fixed azimuth and section angle both offsets from the sharp corner double.
                for (k, v) in [dr * (x - 5.) / rho, dr * (y - 5.) / rho, z - 8.]
                    .into_iter()
                    .enumerate()
                {
                    close(s.difference.position[k], v);
                    close(s.target.position[k], s.source.position[k] + v);
                }
            }
        }
    }
    assert_eq!(arcs, 4);
    // Opposite local tangent axes on two adjacent parents, including the rail.
    let lip = |index: usize| {
        change
            .cells()
            .iter()
            .find(|c| {
                c.parent_id() == f.body().parents[index].id
                    && c.domains()[0][2][0].numerator() == 63
            })
            .unwrap()
    };
    let (a, b) = (lip(0), lip(3));
    for r in [0., 0.25, 0.5, 0.75, 1.] {
        for t in [0., 0.4, 1.] {
            let u = a.evaluate([0., r, t]).unwrap().difference;
            let v = b.evaluate([r, 0., t]).unwrap().difference;
            for k in 0..3 {
                close(u.position[k], v.position[k]);
                close(u.jacobian_columns[1][k], v.jacobian_columns[0][k]);
                close(u.jacobian_columns[2][k], v.jacobian_columns[2][k]);
            }
        }
    }
    let job = parse(
        &include_str!("regressions/pocket_source_domain/mechanical_job.json")
            .replace("coordinate_mm\": 13", "coordinate_mm\": 8"),
    )
    .unwrap();
    let sol = solve_certified_body(change.target().body(), &job).unwrap();
    eprintln!(
        "target energy={} residual={}",
        sol.field("strain_energy_n_mm").unwrap(),
        sol.field("relative_residual").unwrap()
    );
    assert!(
        sol.field("relative_residual")
            .unwrap()
            .number::<f64>()
            .unwrap()
            < 1e-8
    );
    let reloaded = NativeFeature::from_json(&change.into_target().to_json()).unwrap();
    let back = RevisionTransport::replace_cap(&reloaded, "pocket-a", true, fillet(8), 13).unwrap();
    assert_eq!(back.target().body(), f.body());
    assert_eq!(original, f.to_json());
}
#[test]
fn refusals() {
    let f = pocket();
    let snapshot = f.to_json();
    for (name, op, budget) in [
        ("pocket-a", chamfer(4), 13),
        ("pocket-a", fillet(4), 12),
        ("missing", fillet(4), 13),
        ("pocket-a", fillet(0), 13),
    ] {
        assert!(RevisionTransport::replace_cap(&f, name, true, op, budget).is_err());
        assert_eq!(f.to_json(), snapshot);
    }
}

#[test]
fn seeded_transport() {
    let mut rng = corpus::Prng::new(0xae13559);
    for case in 0..52 {
        let (w, h) = (10 + rng.next(12), 9 + rng.next(10));
        let (x, y) = (rng.next(30) - 15, rng.next(30) - 15);
        let k = 1 + rng.next(3);
        let v = [[0, 0], [w, 0], [w, h], [0, h]].map(|[a, b]| {
            let [a, b] = match case % 4 {
                0 => [a, b],
                1 => [-b, a],
                2 => [-a, -b],
                _ => [b, -a],
            };
            [x + k * a, y + k * b]
        });
        let recipe=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"base","outer":{{"id":"rim","vertices":{v:?},"entity_ids":["a","b","c","d"]}},"operations":[],"height_mm":{}}}"#,k*(6+rng.next(5)))).unwrap();
        let mut f = NativeFeature::new(format!("part{case}"), recipe).unwrap();
        let op = if case % 3 == 0 { chamfer } else { fillet };
        let upper = case % 2 == 0;
        f.cap_edit("rim", upper, op(8)).unwrap();
        let d = 3 + i128::from(rng.next(4));
        let change = RevisionTransport::replace_cap(&f, "rim", upper, op(d), 128).unwrap();
        let mut moved = false;
        for c in change.cells() {
            let p = [0.35, 0.64, 0.47];
            let s = c.evaluate(p).unwrap();
            moved |= s.difference.position.iter().any(|x| x.abs() > 1e-8);
            assert!(c.evaluate([-1., 0., 0.]).is_err());
            for axis in 0..3 {
                let mut hi = p;
                hi[axis] += 1e-5;
                let mut lo = p;
                lo[axis] -= 1e-5;
                let (a, b) = (c.evaluate(lo).unwrap(), c.evaluate(hi).unwrap());
                for j in 0..3 {
                    let fd = (b.difference.position[j] - a.difference.position[j]) / 2e-5;
                    assert!((fd - s.difference.jacobian_columns[axis][j]).abs() < 1e-7);
                }
            }
        }
        assert!(moved);
    }
}

#[path = "references/s4_plates.rs"]
mod plates;

#[test]
fn changed_plan() {
    for (case, hole, d0, d1) in [(6, true, 5, 2), (11, true, 5, 2), (22, false, 2, 1)] {
        let s = corpus::spec(case, 0x6e0d_2026_1204);
        let id = if hole {
            "hole0".into()
        } else {
            format!("{}-outline", s.id)
        };
        let mut f = NativeFeature::new(s.id.clone(), corpus::recipe(&s)).unwrap();
        f.cap_edit(&id, true, fillet(d0)).unwrap();
        let original = f.to_json();
        let t = RevisionTransport::replace_cap(&f, &id, true, fillet(d1), 4096).unwrap();
        println!(
            "case {case}: {:?} -> {:?} common {:?}, cells {}",
            f.edits()[0].engine,
            t.target().edits()[0].engine,
            t.common_variant(),
            t.cells().len()
        );
        assert!(t.common_variant().is_some());
        assert_ne!(&t.charts()[0], &f.body());
        assert!(RevisionTransport::replace_cap(&f, &id, true, fillet(d1), 1).is_err());
        assert_ne!(f.edits()[0].engine, t.target().edits()[0].engine);
        for (chart, actual) in t.charts().into_iter().zip([f.body(), t.target().body()]) {
            let a = plates::body_volume(chart);
            let b = plates::body_volume(actual);
            println!("vol {a} {b}");
            assert!((a - b).abs() < 1e-7 * b);
        }
        let back = RevisionTransport::replace_cap(t.target(), &id, true, fillet(d0), 4096).unwrap();
        assert_eq!(back.common_variant(), t.common_variant());
        assert_eq!(back.target().body(), f.body());
        assert_eq!(back.cells().len(), t.cells().len());
        for (c, b) in t.cells().iter().zip(back.cells()) {
            let x = c.evaluate([0.3, 0.6, 0.45]).unwrap();
            let y = b.evaluate([0.3, 0.6, 0.45]).unwrap();
            assert_eq!(x.source.position, y.target.position);
            assert_eq!(x.target.position, y.source.position);
        }
        assert_eq!(original, f.to_json());
    }
}

#[test]
#[ignore = "extended section replay sweep"]
fn seeded_repartitions() {
    use solidcraft_trivariate::json::Json;
    let mut rng = corpus::Prng::new(0x567249ef);
    let mut rebuilt = 0;
    for i in 0..52 {
        let mut s = corpus::spec(6, 0x6e0d_2026_1204);
        let scale = 1 + rng.next(3);
        s.height = (9 + rng.next(8)) * scale;
        s.pocket = Some(s.height - 4 * scale);
        s.unit *= scale;
        let mut recipe = corpus::recipe(&s);
        let (dx, dy) = (rng.next(30) - 15, rng.next(30) - 15);
        let pose = |shape: &mut Json| {
            let Json::Object(obj) = shape else {
                unreachable!()
            };
            let Some(Json::Array(points)) = obj.get_mut("vertices") else {
                unreachable!()
            };
            for p in points {
                let xy = p.items().unwrap();
                let (x, y) = (
                    xy[0].number::<i64>().unwrap(),
                    xy[1].number::<i64>().unwrap(),
                );
                let (u, v) = match i % 4 {
                    0 => (x, y),
                    1 => (-y, x),
                    2 => (-x, -y),
                    _ => (y, -x),
                };
                *p = Json::Array(vec![
                    Json::Number((u + dx).to_string()),
                    Json::Number((v + dy).to_string()),
                ]);
            }
        };
        if let Json::Object(obj) = &mut recipe {
            pose(obj.get_mut("outer").unwrap());
            if let Some(Json::Array(ops)) = obj.get_mut("operations") {
                ops.iter_mut().for_each(pose);
            }
        }
        let mut f = NativeFeature::new(format!("part{i}"), recipe).unwrap();
        let op = |d| EdgeOperation::Fillet {
            radius_mm: measure(scale.into(), d),
        };
        f.cap_edit("hole0", true, op(5)).unwrap();
        let t = RevisionTransport::replace_cap(&f, "hole0", true, op(2), 4096)
            .unwrap_or_else(|e| panic!("{i}: {e}"));
        rebuilt += usize::from(t.common_variant().is_some());
        assert!(t.cells().iter().any(|c| c
            .evaluate([0.3, 0.5, 0.6])
            .unwrap()
            .difference
            .position
            .iter()
            .any(|d| d.abs() > 1e-8)));
    }
    println!("{rebuilt} common plans");
    assert!(rebuilt > 0);
}
