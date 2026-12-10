use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::section_patches::{section_recipe_from_spans, NativeFeature};

fn stock() -> NativeFeature {
    let v = [[0., 0., 1.], [20., 0., 1.], [20., 20., 1.], [0., 20., 1.]];
    let spans = (0..4)
        .map(|i| vec![v[i], v[(i + 1) % 4]])
        .collect::<Vec<_>>();
    let recipe = section_recipe_from_spans(
        &spans,
        &["a", "b", "c", "d"].map(str::to_owned),
        10.,
        "plate",
    )
    .unwrap();
    NativeFeature::new("plate".into(), recipe).unwrap()
}

fn profile() -> Vec<Vec<[f64; 3]>> {
    vec![
        vec![[6., 7., 1.], [9., 5., 1.], [12., 6., 1.], [14., 7., 1.]],
        vec![
            [14., 7., 1.],
            [15., 10., 1.],
            [15., 11., 1.],
            [13., 14., 1.],
        ],
        vec![[13., 14., 1.], [11., 15., 1.], [8., 15., 1.], [6., 13., 1.]],
        vec![[6., 13., 1.], [5., 12., 1.], [5., 9., 1.], [6., 7., 1.]],
    ]
}

#[test]
fn same_rational_section_builds_a_blind_floor_or_a_through_wall() {
    let mut feature = stock();
    let ids = ["c1", "c2", "c3", "c4"].map(str::to_owned);
    feature
        .set_profile_cut("pocket", &profile(), &ids, 3., true)
        .unwrap();
    let role = |r: &solidcraft_trivariate::nurbs_body::DesignBoundaryRegion| {
        r.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
    };
    assert!(feature.body().boundary_regions.iter().any(role));
    assert!(feature
        .body()
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
    let persisted = feature.to_json();
    let mut restored = NativeFeature::from_json(&persisted).unwrap();
    restored
        .set_profile_cut("pocket", &profile(), &ids, 4., true)
        .unwrap();
    let mut direct = stock();
    direct
        .set_profile_cut("pocket", &profile(), &ids, 4., true)
        .unwrap();
    assert_eq!(direct.body(), restored.body());
    restored
        .set_profile_cut("pocket", &profile(), &ids, 10., true)
        .unwrap();
    assert!(!restored.body().boundary_regions.iter().any(role));
    assert!(restored.body().boundary_regions.iter().any(|r| r
        .lineage
        .field("role")
        .and_then(Json::text)
        == Ok("through_wall")));
}

#[test]
fn invalid_spline_requests_keep_the_entire_revision() {
    let ids = ["c1", "c2", "c3", "c4"].map(str::to_owned);
    let mut f = stock();
    let before = f.revision();
    let open = &profile()[..3];
    assert!(f.set_profile_cut("a", open, &ids[..3], 3., true).is_err());
    let mut outside = profile();
    for p in outside.iter_mut().flatten() {
        p[0] += 30. * p[2];
    }
    assert!(f.set_profile_cut("a", &outside, &ids, 3., true).is_err());
    let mut crossing = profile();
    crossing[0][1] = [22., 19., 1.];
    crossing[0][2] = [12., 18., 1.];
    assert!(f.set_profile_cut("a", &crossing, &ids, 3., true).is_err());
    assert!(f.set_profile_cut("a", &profile(), &ids, 0., true).is_err());
    assert_eq!(f.revision(), before);
}

#[test]
fn translated_scaled_and_rotated_curves_keep_the_floor_plane_at_fifty_depths() {
    let ids = ["c1", "c2", "c3", "c4"].map(str::to_owned);
    let model = stock();
    let mut state = 0x5a4f3d71_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state >> 32
    };
    for k in 0..50 {
        let scale = (4 + next() % 5) as f64 / 8.;
        let shift = [(next() % 7) as f64 / 8., (next() % 7) as f64 / 8.];
        let depth = (1 + next() % 70) as f64 / 8.;
        let upper = k % 2 == 0;
        let mut f = model.clone();
        let mut source = profile();
        for row in &mut source {
            for p in row.iter_mut() {
                let [x, y, w] = *p;
                let [a, b] = if k % 2 == 0 {
                    [x - 10. * w, y - 10. * w]
                } else {
                    [10. * w - y, x - 10. * w]
                };
                *p = [
                    (10. + shift[0]) * w + a * scale,
                    (10. + shift[1]) * w + b * scale,
                    w,
                ];
            }
        }
        f.set_profile_cut("pocket", &source, &ids, depth, upper)
            .unwrap_or_else(|e| panic!("case {k}: {e}"));
        let z = if upper { 10. - depth } else { depth };
        let floors: Vec<_> = f
            .body()
            .boundary_regions
            .iter()
            .filter(|r| r.lineage.field("role").and_then(Json::text) == Ok("pocket_floor"))
            .collect();
        assert!(!floors.is_empty(), "case {k}: no floor");
        for r in floors {
            let v = f.body().parent(&r.region.parent_id).unwrap();
            assert_eq!(r.region.axis, 2);
            let end = if r.region.upper { v.shape[2] - 1 } else { 0 };
            assert!(v
                .controls
                .iter()
                .skip(end)
                .step_by(v.shape[2])
                .all(|p| p[2] as f64 == z * p[3] as f64));
        }
    }
}

#[test]
fn positive_nonuniform_weights_are_preserved_on_the_pocket_wall() {
    let ids = ["w1", "w2", "w3", "w4"].map(str::to_owned);
    let mut profile = profile();
    for span in &mut profile {
        for h in &mut span[1..3] {
            *h = h.map(|x| x * 0.75);
        }
    }
    let mut feature = stock();
    feature
        .set_profile_cut("weighted", &profile, &ids, 2., true)
        .unwrap();
    let body = feature.body();
    assert!(body
        .boundary_regions
        .iter()
        .any(|r| r.feature == "feature/weighted/wall"));
    assert!(body.parents.iter().any(|p| {
        let w = p.controls[0][3];
        p.controls.iter().any(|q| q[3] != w)
    }));
}
