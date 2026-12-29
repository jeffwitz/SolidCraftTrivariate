use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::{parse, Json},
    section_patches::{
        mixed_sweep::{construct, Atlas, Kind},
        PocketFrame, TransverseProfileRequest,
    },
};

fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}

fn request(profile: Json, y: i64, depth: i64) -> TransverseProfileRequest {
    TransverseProfileRequest {
        contour: profile.field("id").unwrap().text().unwrap().to_string(),
        sketch_feature: "side".into(),
        host_entry_face: "attachment".into(),
        entry_face_identity: r#"["sketch1-op","lateral","l1"]"#.into(),
        frame: PocketFrame {
            origin: [0, y, 0].map(q),
            x_axis: [1, 0, 0].map(q),
            y_axis: [0, 0, 1].map(q),
            normal: [0, -1, 0].map(q),
        },
        depth: q(depth),
        profile,
    }
}

fn interpolate(controls: &[[Q; 3]], row: &[(usize, Q)]) -> [Q; 3] {
    assert!(row.iter().all(|(_, v)| v >= &q(0)));
    assert_eq!(row.iter().map(|(_, v)| v).sum::<Q>(), Q::one());
    std::array::from_fn(|k| row.iter().map(|(i, w)| w * &controls[*i][k]).sum())
}

fn verify(a: &Atlas) {
    let mut tips = [false; 2];
    let mut used = std::collections::BTreeSet::new();
    let mut support = vec![vec![]; a.controls.len()];
    for (i, cell) in a.cells.iter().enumerate() {
        let n = match cell.kind {
            Kind::Hex if cell.weights.iter().any(|w| !w.is_one()) => 48,
            Kind::Hex => 16,
            Kind::Prism { right } => {
                tips[right as usize] = true;
                20
            }
        };
        assert_eq!(cell.weights.len(), n);
        let mut ids = std::collections::BTreeSet::new();
        for group in a.basis.groups[i] {
            for j in 4 * group..4 * group + 4 {
                assert!(ids.insert(j));
                support[j].push(i);
                used.insert(j);
            }
        }
        // A vertex checks the local reference map, including the two
        // triangular tips. Interior prism samples exercise both rails.
        let shape = a.shape(i, &[q(0), q(0), q(0)]).unwrap();
        assert_eq!(shape.len(), 16);
        let p = a.net(cell);
        assert_eq!(interpolate(&a.controls, &shape), p[0]);
        if cell.kind != Kind::Hex {
            assert!(a.shape(i, &[q(1), q(1), q(0)]).is_err());
            // (1/3,1/3,1/2) has simplex multinomial weights /27.
            let weights = [1, 3, 3, 3, 6, 3, 1, 3, 3, 1];
            let centroid = std::array::from_fn(|k| {
                p.iter()
                    .enumerate()
                    .map(|(j, v)| &v[k] * q(weights[j / 2]) / q(54))
                    .sum()
            });
            let shape = a
                .shape(i, &[q(1) / q(3), q(1) / q(3), q(1) / q(2)])
                .unwrap();
            assert!(shape.iter().all(|(_, v)| v > &q(0)));
            assert_eq!(interpolate(&a.controls, &shape), centroid);
        }
    }
    for cells in &support {
        let span = |i: &usize| a.basis.strip[*i];
        let first = cells.iter().map(span).min().unwrap();
        assert!(cells.iter().all(|i| span(i) < first + 4));
    }
    for j in &a.joins {
        let [l, r] = j.cells;
        let g = &a.basis.groups;
        if j.axis == 0 {
            assert_eq!(g[l][1..], g[r][..3]);
        } else {
            assert_eq!(g[l], g[r]);
        }
    }
    assert_eq!(used.len(), a.controls.len());
    assert_eq!(tips, [true; 2]);
    assert!(a.joins.iter().any(|j| j.partial));
    for (i, c) in a.cells.iter().enumerate() {
        if c.kind != Kind::Hex {
            // The chord and both curved rails are shared. The two
            // triangular end faces are stock and pocket-floor boundaries.
            let mut sides = a
                .joins
                .iter()
                .filter(|j| j.cells.contains(&i))
                .map(|j| j.axis)
                .collect::<Vec<_>>();
            sides.sort();
            assert_eq!(sides, vec![0, 1, 1]);
        }
    }
}

#[test]
fn original_sketch_crossing() {
    let doc = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let mut r = request(doc.field("side").unwrap().clone(), -25, 40);
    let a = construct(base, &r).unwrap();
    verify(&a);
    // Independent Green integral from tests/references/crossed_sweep_volume.py.
    assert!((a.volume.to_f64().unwrap() - 167146.48387703078).abs() < 1.0);
    r.depth = q(41);
    let b = construct(base, &r).unwrap();
    // Increasing a blind depth beyond the far wall removes one full profile.
    assert!(((a.volume - b.volume).to_f64().unwrap() - 343.6892570018766).abs() < 0.1);
}

fn diamond(
    cx: i64,
    cy: i64,
    r: i64,
    half: i64,
    transform: impl Fn(i64, i64) -> [i64; 2],
) -> String {
    let v = [(cx - r, cy), (cx, cy + half), (cx + r, cy), (cx, cy - half)]
        .map(|(x, y)| transform(x, y));
    edges(v, "d")
}

fn edges(v: [[i64; 2]; 4], name: &str) -> String {
    (0..4).map(|k|{
        let [x,y]=v[k]; let [a,b]=v[(k+1)%4];
        format!(r#"{{"id":"{name}{}","degree":1,"knots":[0,0,1,1],"controls":[[{x},{y},1],[{a},{b},1]]}}"#,k+1)
    }).collect::<Vec<_>>().join(",")
}

fn fixture(
    seed: u32,
    scale: i64,
    rot: bool,
    shift: i64,
    circle: bool,
) -> (Json, TransverseProfileRequest, Q) {
    let r = (3 + i64::from(seed % 6)) * scale;
    let a = scale * (2 + i64::from((seed >> 5) % 8));
    let b = scale * (3 + i64::from((seed >> 13) % 9));
    let h = 40 * scale;
    let d = 32 * scale;
    let c = h / 2;
    let f = |x: i64, y: i64| {
        if rot {
            [shift - y, x + shift]
        } else {
            [x + shift, y + shift]
        }
    };
    let outer = edges([f(0, 0), f(h, 0), f(h, h), f(0, h)], "l");
    let (bore, side) = if circle {
        (arc(c, c, r, f), arc(c, c, r, |x, y| [x, y]))
    } else {
        (diamond(c, c, r, a, f), diamond(c, c, r, b, |x, y| [x, y]))
    };
    let base=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"sketch1-op","height_mm":{h},
        "outer":{{"id":"outer","nurbs_entities":[{outer}]}},
        "operations":[{{"id":"through","operation_id":"through-op","operation":"remove","z_interval_mm":[0,{h}],"nurbs_entities":[{bore}]}}]}}"#)).unwrap();
    let mut req = request(
        parse(&format!(r#"{{"id":"side","nurbs_entities":[{side}]}}"#)).unwrap(),
        0,
        d,
    );
    req.frame.origin = [shift, shift, 0].map(q);
    if rot {
        req.frame.x_axis = [0, 1, 0].map(q);
        req.frame.normal = [1, 0, 0].map(q);
    }
    // Diamond half-widths a*(1-|x|/r), b*(1-|x|/r).
    let exact = q(h * h * h - 2 * r * (a * h + b * d)) + Q::new((8 * r * a * b).into(), 3.into());
    (base, req, exact)
}

fn arc(cx: i64, cy: i64, r: i64, f: impl Fn(i64, i64) -> [i64; 2]) -> String {
    let p = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| {
        let [u, v] = f(cx + r * x / w, cy + r * y / w);
        format!("[{},{},{w}]", u * w, v * w)
    })
    .join(",");
    format!(r#"{{"id":"arc","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{p}]}}"#)
}
fn diamond_check(seed: u32, scale: i64, rot: bool, shift: i64) {
    let (base, req, exact) = fixture(seed, scale, rot, shift, false);
    let a = construct(&base, &req).unwrap();
    let rounded = round(&base, &req, scale).unwrap();
    verify(&rounded);
    let loss = (a.volume.clone() - rounded.volume).to_f64().unwrap()
        - std::f64::consts::PI * rounded.volume_pi.to_f64().unwrap();
    let pi = std::f64::consts::PI;
    assert!(
        (loss - (160. * (1. - pi / 4.) - 4. * (5. / 3. - pi / 2.)) * (scale as f64).powi(3)).abs()
            < 1e-8
    );
    verify(&a);
    assert!((a.volume - exact).to_f64().unwrap().abs() < 0.1 * (scale as f64).powi(3));
}

#[test]
fn transformed_bores() {
    for turn in [false, true] {
        diamond_check(45, 2, turn, -17);
        let (base, req, _) = fixture(1, 2, turn, 31, true);
        let a = construct(&base, &req).unwrap();
        verify(&a);
        let r = 8_f64;
        // Two perpendicular circular cylinders, the blind floor beyond
        // their entire overlap. The common Steinmetz volume is 16r³/3.
        let expected =
            80_f64.powi(3) - std::f64::consts::PI * r * r * (80. + 64.) + 16. * r.powi(3) / 3.;
        assert!((a.volume.to_f64().unwrap() - expected).abs() < 2.);
    }
}

#[test]
fn unsupported_cuts_fail_closed() {
    let (base, mut req, _) = fixture(42, 1, false, 0, false);
    let before = base.to_string();
    req.depth = q(20);
    assert!(construct(&base, &req).is_err());
    req.depth = q(40);
    assert!(construct(&base, &req).is_err());
    req.depth = q(32);
    req.frame.normal[1] = Q::zero();
    assert!(construct(&base, &req).is_err());
    req.frame.normal[1] = q(-1);
    req.entry_face_identity.push('x');
    assert!(construct(&base, &req).is_err());
    assert_eq!(before, base.to_string());
}

#[test]
#[ignore = "T3 mixed sweep generator"]
fn seeded_crossings() {
    let mut seed = 0x9322_d107u32;
    for i in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        diamond_check(seed, 1 + (i % 3), i % 2 == 0, i * 3 - 41);
    }
}

fn round(base: &Json, req: &TransverseProfileRequest, radius: i64) -> Result<Atlas, &'static str> {
    let vec = |xs: &[Q; 3]| {
        xs.iter()
            .map(|x| {
                format!(
                    r#"{{"numerator":"{}","denominator":"{}"}}"#,
                    x.numer(),
                    x.denom()
                )
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    let frame = &req.frame;
    let outer = base.field("outer")?.field("id")?.text()?;
    let request = format!(
        r#"{{"profile":{},"sketch_feature":"side","host_entry_face":"attachment","entry_face_identity":{},"direction":"into_material",
        "depth":{{"numerator":"{}","denominator":"1"}},
        "frame":{{"origin":[{}],"x_axis":[{}],"y_axis":[{}],"normal":[{}]}}}}"#,
        req.profile,
        Json::String(req.entry_face_identity.clone()),
        req.depth,
        vec(&frame.origin),
        vec(&frame.x_axis),
        vec(&frame.y_axis),
        vec(&frame.normal)
    );
    let input = parse(&format!(
        r#"{{"section":{{"base":{base},"caps":[],"treatments":[]}},
        "edits":[{{"kind":"transverse_profile_cut","engine":{{"kind":"native_topology_edit"}},"partition_change":"repartitioned","changed":[],"deleted":[],"request":{request}}},
        {{"kind":"cap_treatment","cap":"end","wall_feature":"outer/{outer}",
        "operation":{{"kind":"fillet","radius_mm":[{radius},1]}},
        "engine":{{"kind":"native_topology_edit"}},"partition_change":"local_replacement","changed":[],"deleted":[]}}]}}"#
    ))?;
    solidcraft_trivariate::section_patches::mixed_sweep::from_operations(&input)
}

#[test]
fn rounded_original() {
    let doc = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let r = request(doc.field("side").unwrap().clone(), -25, 40);
    let a = round(base, &r, 2).unwrap();
    verify(&a);
    check_control_move(&a);
    let volume = a.volume.to_f64().unwrap() + a.volume_pi.to_f64().unwrap() * std::f64::consts::PI;
    assert!((volume - 166928.94103987925).abs() < 1.0);
    assert!(round(base, &r, 5).is_err());
    // At every point of the front meridian the rational arc has radius
    // two about y=-23,z=48. Evaluate in exact homogeneous coordinates.
    let mut count = 0;
    for c in &a.cells {
        if c.weights.len() != 48 {
            continue;
        }
        let net = a.net(c);
        if net[2][1] != q(-25) {
            continue;
        }
        for i in 0..4 {
            let polygon = std::array::from_fn::<_, 4, _>(|j| {
                let k = i * 12 + 3 * j + 2;
                let w = &c.weights[k];
                [&net[k][1] * w, &net[k][2] * w, w.clone()]
            });
            for n in 0..=7 {
                let [y, z, w] = solidcraft_trivariate::exact::bezier::evaluate(
                    &polygon,
                    &Q::new(n.into(), 7.into()),
                );
                let u = y + q(23) * &w;
                let v = z - q(48) * &w;
                assert_eq!(&u * &u + &v * &v, q(4) * &w * &w);
            }
            count += 1;
        }
    }
    assert!(count > 0);
}

// Apply an actual one-control perturbation to the most extensive mode.
// Its value must be positive in every supported cell interior and exactly
// zero everywhere else, including the opposite side of a void.
fn check_control_move(a: &Atlas) {
    let mut support = vec![0; a.controls.len() / 4];
    for gs in &a.basis.groups {
        for g in gs {
            support[*g] += 1;
        }
    }
    let g = (0..support.len()).max_by_key(|&i| support[i]).unwrap();
    // The test part has at most thirteen cells in any single interval.
    // The four-interval bound above also applies to the generated corpus.
    assert_eq!(support[g], 49);
    // Find components separated by a void at the same projection.
    let mut slices = std::collections::BTreeMap::<usize, std::collections::BTreeSet<usize>>::new();
    for (i, gs) in a.basis.groups.iter().enumerate() {
        for (k, &id) in gs.iter().enumerate() {
            slices.entry(a.basis.strip[i] + k).or_default().insert(id);
        }
    }
    assert!(slices.values().any(|ids| ids.len() > 1));
    for id in 0..support.len() {
        let mut todo = vec![a.basis.groups.iter().position(|v| v.contains(&id)).unwrap()];
        let mut seen = std::collections::BTreeSet::new();
        while let Some(c) = todo.pop() {
            if !seen.insert(c) {
                continue;
            }
            for j in a.joins.iter().filter(|j| j.cells.contains(&c)) {
                todo.extend(
                    j.cells
                        .into_iter()
                        .filter(|&other| a.basis.groups[other].contains(&id)),
                );
            }
        }
        assert_eq!(seen.len(), support[id]);
    }
    let mut trial = a.controls.clone();
    trial[4 * g][1] += q(1) / q(10);
    let mut changed = 0;
    for (i, c) in a.cells.iter().enumerate() {
        let t = if c.kind == Kind::Hex {
            q(1) / q(2)
        } else {
            q(1) / q(3)
        };
        let row = a.shape(i, &[t.clone(), t, q(1) / q(2)]).unwrap();
        let old = interpolate(&a.controls, &row);
        let new = interpolate(&trial, &row);
        assert_eq!(
            (old[0].clone(), old[2].clone()),
            (new[0].clone(), new[2].clone())
        );
        if a.basis.groups[i].contains(&g) {
            assert!(new[1] > old[1]);
            changed += 1;
        } else {
            assert_eq!(old, new);
        }
    }
    assert_eq!(changed, support[g]);
}

#[path = "references/post_uspline.rs"]
mod post;

#[path = "references/mixed_moments.rs"]
mod moments;

#[path = "regressions/mixed_affine_rails.rs"]
mod affine_rails;

#[path = "references/mixed_local_strips.rs"]
mod local_strips;

#[test]
fn through_rounded_profile_has_two_openings_and_no_backing_strip() {
    let doc = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let mut req = request(doc.field("side").unwrap().clone(), -25, 48);
    let a = round(base, &req, 2).unwrap();
    let volume = a.volume.to_f64().unwrap() + a.volume_pi.to_f64().unwrap() * std::f64::consts::PI;
    assert!((volume - (166928.94103987925 - 8. * 343.6892570018766)).abs() < 1.);
    assert!(a.cells.iter().all(|c| c.kind == Kind::Hex));
    req.depth = q(49);
    assert!(construct(base, &req).is_err());
    assert!(round(base, &req, 2).is_err());
}
