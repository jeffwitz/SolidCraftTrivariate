//! Independent boundary integral and retained-material checks.
use solidcraft_trivariate::{
    constraint_system::Ratio, edge_ops::trihedral::chamfer, exact::bezier::Q, json::parse,
    nurbs_body::WideNurbsBody, section_patches::columns::placed_cells_wide,
};
fn r(x: i64) -> Ratio {
    Ratio::new(x.into(), 1).unwrap()
}
fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}
fn stock(d: [i64; 3]) -> WideNurbsBody {
    let [a, b, c] = d;
    let j=parse(&format!(r#"{{"omitted":[],"path":null,"script":{{"commands":[{{"command":"timeline.add","params":{{"feature":{{"type":"box","corner":[0,0,0],"length":"{a}","width":"{b}","height":"{c}","operation":"new_body","id":1,"suppressed":false,"name":"stock","body_names":["stock"]}}}}}}]}}}}"#)).unwrap();
    placed_cells_wide(&j, None).unwrap().0.body
}
fn triple(a: &[Q; 3], b: &[Q; 3], c: &[Q; 3]) -> Q {
    (0..3)
        .map(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            &a[i] * (&b[j] * &c[k] - &b[k] * &c[j])
        })
        .sum()
}
fn volume(b: &WideNurbsBody) -> Q {
    let mut v = q(0);
    for f in &b.boundary_regions {
        let p = b.parent(&f.region.parent_id).unwrap();
        let k = f.region.axis;
        let points = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[a, b]| {
            let mut x = [0; 3];
            x[k] = usize::from(f.region.upper);
            x[(k + 1) % 3] = a;
            x[(k + 2) % 3] = b;
            let h = p.controls[4 * x[0] + 2 * x[1] + x[2]];
            std::array::from_fn(|i| Q::new(h[i].into(), h[3].into()))
        });
        let [a, b, c, d] = points;
        let w = triple(&a, &b, &c) + triple(&a, &c, &d);
        if f.region.upper {
            v += w;
        } else {
            v -= w;
        }
    }
    v / q(6)
}
fn check(b: &WideNurbsBody, s: [i64; 3], corner: [bool; 3]) -> WideNurbsBody {
    let p = &b.parents[0];
    let lengths: [Q; 3] = std::array::from_fn(|i| {
        let a = p.controls[0];
        let z = p.controls[1 << (2 - i)];
        let squared: Q = (0..3)
            .map(|k| {
                let t = Q::new(z[k].into(), z[3].into()) - Q::new(a[k].into(), a[3].into());
                &t * &t
            })
            .sum();
        let l = Q::from_integer(squared.to_integer().sqrt());
        assert_eq!(&l * &l, squared);
        l
    });
    let old = b.to_json();
    let result = chamfer(b, &p.id, corner, s.map(r), "cut").unwrap();
    assert_eq!(b.to_json(), old);
    let loss = q(5) * s.map(q).into_iter().product::<Q>() / q(6)
        + (0..3)
            .map(|i| (&lengths[i] - q(s[i])) * q(s[(i + 1) % 3]) * q(s[(i + 2) % 3]) / q(2))
            .sum::<Q>();
    assert_eq!(lengths.into_iter().product::<Q>() - loss, volume(&result));
    assert_eq!(result.parents.len(), 20);
    assert_eq!(
        result.interfaces.len() * 2 + result.boundary_regions.len(),
        result.parents.len() * 6
    );
    assert_eq!(
        result
            .boundary_regions
            .iter()
            .filter(|x| x.feature == "cut/vertex")
            .count(),
        3
    );
    result.validate_interface_orientation().unwrap();
    result.validate_structure().unwrap();
    result
}
#[test]
fn seeded_vertices_and_similarity_copies() {
    let mut seed = 7301_u32;
    for i in 0..50 {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i64::from(seed >> 22)
        };
        let d = std::array::from_fn(|_| 15 + next() % 30);
        let s: [i64; 3] = std::array::from_fn(|_| 1 + next() % 9);
        let corner = std::array::from_fn(|k| i & (1 << k) != 0);
        let mut b = stock(d);
        let original = check(&b, s, corner);
        let scale = 2 + i % 4;
        for v in &mut b.parents {
            for p in &mut v.controls {
                let [x, y, z, w] = *p;
                let k = i128::from(scale);
                *p = [k * z + 3 * w, k * x - 31 * w, k * y + 21 * w, w];
            }
        }
        let copy = check(&b, s.map(|x| x * scale), corner);
        assert_eq!(original.interfaces, copy.interfaces);
        assert_eq!(original.boundary_regions, copy.boundary_regions);
        for (u, v) in original.parents.iter().zip(&copy.parents) {
            for (&[x, y, z, w], &[a, b, c, d]) in u.controls.iter().zip(&v.controls) {
                let k = i128::from(scale);
                assert_eq!(
                    [a * w, b * w, c * w],
                    [
                        (k * z + 3 * w) * d,
                        (k * x - 31 * w) * d,
                        (k * y + 21 * w) * d
                    ]
                );
            }
        }
    }
}
#[test]
fn restore_export_and_fail_closed() {
    let b = stock([38, 44, 26]);
    let v = &b.parents[0];
    let result = check(&b, [3, 4, 5], [false; 3]);
    let text = result.to_json().to_string();
    let copy = WideNurbsBody::from_json(&parse(&text).unwrap()).unwrap();
    assert_eq!(result, copy);
    let step = copy.export_step_wide().unwrap();
    assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    let before = b.to_json();
    for s in [[0, 1, 1], [-1, 1, 1], [1, 1, 100], [100, 100, 100]] {
        assert!(chamfer(&b, &v.id, [false; 3], s.map(r), "cut").is_err());
    }
    assert!(chamfer(&b, &v.id, [false; 3], [r(1); 3], "feature-1").is_err());
    assert!(chamfer(&b, "unknown", [false; 3], [r(1); 3], "cut").is_err());
    assert_eq!(b.to_json(), before);
    assert!(chamfer(
        &result,
        &result.parents[0].id,
        [false; 3],
        [r(1); 3],
        "twice"
    )
    .is_err());
    let mut skew = b.clone();
    for c in &mut skew.parents[0].controls {
        c[0] += c[2];
    }
    assert!(chamfer(&skew, &v.id, [false; 3], [r(1); 3], "cut").is_err());
}

#[test]
fn parent_seam_is_not_a_design_edge() {
    use solidcraft_trivariate::{
        incidence::Orientation,
        nurbs_interface::{BoundaryRegion, VolumeInterface},
    };
    let original = stock([38, 44, 26]);
    let mut b = original.clone();
    b.parents.clear();
    b.boundary_regions.clear();
    let p = &original.parents[0];
    for right in [false, true] {
        let mut v = p.clone();
        if right {
            v.id.push_str("-half");
        }
        for u in 0..4 {
            let i = if right { u } else { u + 4 };
            v.controls[i] = std::array::from_fn(|k| (p.controls[u][k] + p.controls[u + 4][k]) / 2);
        }
        for f in &original.boundary_regions {
            if f.region.axis != 0 || f.region.upper == right {
                let mut part = f.clone();
                part.region.parent_id = v.id.clone();
                b.boundary_regions.push(part);
            }
        }
        b.parents.push(v);
    }
    b.interfaces.push(VolumeInterface {
        first: BoundaryRegion::whole(&b.parents[0], 0, true).unwrap(),
        second: BoundaryRegion::whole(&b.parents[1], 0, false).unwrap(),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    });
    b.validate_structure().unwrap();
    let go = |body: &WideNurbsBody| {
        chamfer(
            body,
            &p.id,
            [false; 3],
            [Ratio::new(1, 4).unwrap(); 3],
            "finish",
        )
    };
    assert_eq!(go(&b).unwrap(), go(&original).unwrap());
    b.boundary_regions
        .iter_mut()
        .find(|f| f.region.axis == 1 && f.region.parent_id != p.id)
        .unwrap()
        .feature
        .push_str("/split");
    assert!(go(&b).is_err());
}

#[test]
fn oblique_frame_and_nonaffine_opposite_vertex() {
    let mut b = stock([38, 44, 26]);
    for c in &mut b.parents[0].controls {
        let [x, y, z, w] = *c;
        *c = [3 * x - 4 * y, 4 * x + 3 * y, 5 * z, 5 * w];
    }
    check(&b, [3, 4, 5], [false; 3]);
    // The three selected rays still span the original orthogonal frame.
    // Looking only at that frame would silently replace the warped stock.
    b.parents[0].controls[7][0] += 1;
    let before = b.to_json();
    assert!(chamfer(&b, &b.parents[0].id, [false; 3], [r(1); 3], "cut").is_err());
    assert_eq!(b.to_json(), before);
}
