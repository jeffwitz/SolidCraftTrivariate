use solidcraft_trivariate::{
    constraint_system::Ratio as T,
    exact::bezier::Q,
    incidence::Orientation,
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};
fn rat(n: i128, d: i128) -> T {
    T::new(n, d).unwrap()
}
fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
// Axis-permuted boxes with a rational transverse parameter and two different
// homogeneous gauges. Along the sweep each cubic is strictly increasing.
fn pair(axis: usize, length: i64, width: i64, seed: u64) -> NurbsBody {
    let mut parents = vec![];
    let mut boundary_regions = vec![];
    for high in [false, true] {
        let mut degrees = [2; 3];
        degrees[axis] = 3;
        let shape = degrees.map(|d| d + 1);
        let knots = degrees.map(|d| [vec![T::zero(); d + 1], vec![T::one(); d + 1]].concat());
        let mut controls = vec![];
        for i in 0..shape[0] {
            for j in 0..shape[1] {
                for k in 0..shape[2] {
                    let mut v = [i as i64, j as i64, k as i64];
                    let w = if high { 5 } else { 3 } * if v[(axis + 1) % 3] == 1 { 2 } else { 1 };
                    let h = v[axis] as usize;
                    v[axis] = if high {
                        [
                            length,
                            length + width,
                            length + 2 * width,
                            length + 3 * width,
                        ][h]
                    } else {
                        [0, length / 3, length - 1, length][h]
                    };
                    controls.push([v[0] * w, v[1] * w, v[2] * w, w]);
                }
            }
        }
        let p = NurbsVolume {
            id: format!("box-{seed}-{high}"),
            degrees,
            shape,
            knots,
            controls,
        };
        for normal in 0..3 {
            for upper in [false, true] {
                if normal == axis && high != upper {
                    continue;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region: BoundaryRegion::whole(&p, normal, upper).unwrap(),
                    feature: format!("side-{normal}-{upper}"),
                    lineage: Json::String(p.id.clone()),
                    metadata: object([]),
                });
            }
        }
        parents.push(p);
    }
    let link = VolumeInterface {
        first: BoundaryRegion::whole(&parents[0], axis, true).unwrap(),
        second: BoundaryRegion::whole(&parents[1], axis, false).unwrap(),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    NurbsBody {
        parents,
        boundary_regions,
        interfaces: vec![link],
        embedded_edges: vec![],
    }
}
fn transformed(b: &NurbsBody) -> NurbsBody {
    let mut moved = b.clone();
    for p in &mut moved.parents {
        for v in &mut p.controls {
            let [x, y, z, w] = *v;
            *v = [3 * z - 8 * w, 3 * x + 4 * w, 3 * y + w, w];
        }
    }
    moved
}
fn check(b: &NurbsBody, axis: usize, l: i64, w: i64, trans: bool) {
    let (out, ops) = b.retile_compressed(100, 2).unwrap();
    assert_eq!(
        (out.parents.len(), out.interfaces.len(), ops[0].moved_rows),
        (1, 0, 1)
    );
    let p = &out.parents[0];
    // At the center of the common cross-section the middle control has
    // rational basis value 2/3 times 1/2. All boundary controls remain at l.
    let mut x = [q(1, 1), q(1, 1), q(1, 1)];
    x[axis] = q(l, 1) + q(3 * w - l, 6);
    if trans {
        let [x0, x1, x2] = x;
        x = [
            x2 * q(3, 1) - q(8, 1),
            x0 * q(3, 1) + q(4, 1),
            x1 * q(3, 1) + q(1, 1),
        ];
    }
    assert_eq!(p.evaluate([rat(1, 2); 3]).unwrap().point, x);
    assert_eq!(out.boundary_regions.len(), b.boundary_regions.len());
    for (old, new) in b.boundary_regions.iter().zip(&out.boundary_regions) {
        assert_eq!(old.feature, new.feature);
        assert_eq!(old.lineage, new.lineage);
        let r = &old.region;
        let mut v = [rat(1, 3); 3];
        v[r.axis] = rat(r.upper as i128, 1);
        let a = b.parent(&r.parent_id).unwrap().evaluate(v).unwrap();
        let mut pos = [rat(1, 3); 3];
        pos[r.axis] = v[r.axis];
        for (i, k) in (0..3).filter(|k| *k != r.axis).enumerate() {
            let [lo, hi] = new.region.domain[i];
            pos[k] = match (lo, hi) {
                (a, b) if a == T::zero() && b == T::one() => rat(1, 3),
                (a, _) if a == T::zero() => rat(1, 6),
                _ => rat(2, 3),
            };
        }
        assert_eq!(a.point, p.evaluate(pos).unwrap().point);
    }
}
#[test]
fn seeded_cavities() {
    let mut seed = 1667_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let l = 110 + (seed % 60) as i64;
        let w = 70 + ((seed >> 9) % 40) as i64;
        let mut b = pair(i % 3, l, w, seed);
        if i % 2 == 0 {
            let r = &mut b.interfaces[0];
            std::mem::swap(&mut r.first, &mut r.second);
        }
        check(&b, i % 3, l, w, false);
        check(&transformed(&b), i % 3, l, w, true);
    }
}
#[test]
fn refusal_preserves_input() {
    let mut b = pair(0, 120, 70, 21);
    for (factor, budget) in [(3, 2), (100, 1), (200, 2)] {
        let before = b.to_json().to_string();
        assert!(b.retile_compressed(factor, budget).is_err());
        assert_eq!(before, b.to_json().to_string());
    }
    b.interfaces[0].orientation.flip_first = true;
    assert!(b.retile_compressed(100, 2).is_err());
    b.interfaces[0].orientation.flip_first = false;
    let link = b.interfaces.remove(0);
    for region in [link.first, link.second] {
        b.boundary_regions.push(DesignBoundaryRegion {
            region,
            feature: "independent".into(),
            metadata: object([]),
            lineage: Json::Null,
        });
    }
    for h in &mut b.parents[1].controls {
        h[0] += h[3];
    }
    b.validate_structure().unwrap();
    assert!(b.retile_compressed(100, 2).is_err());
}
