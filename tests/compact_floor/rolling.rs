use super::*;
use num_rational::BigRational as Q;

fn integer(i: i32) -> Q {
    Q::from_integer(i.into())
}
fn sq(x: Q) -> Q {
    &x * &x
}

fn check_round_pair(
    b: &WideNurbsBody,
    scale: i32,
    axis: usize,
    offset: [i32; 3],
    a: i32,
    d: i32,
    bevel: bool,
) {
    let pose = |p: [i32; 3]| {
        let mut x = offset;
        for i in 0..3 {
            x[(i + axis) % 3] += scale * p[i];
        }
        x
    };
    let mut body = b.clone();
    for p in &mut body.parents {
        for h in &mut p.controls {
            let g = *h;
            for i in 0..3 {
                let j = (i + axis) % 3;
                h[j] = i128::from(scale) * g[i] + i128::from(offset[j]) * g[3];
            }
        }
    }
    body.parents.reverse();
    body.boundary_regions.reverse();
    let names = ["x", "y", "z"];
    let left = format!("F2:-{}|F2:-{}", names[axis], names[(axis + 2) % 3]);
    let back = format!(
        "F2:+{}|F2:-{}",
        names[(axis + 1) % 3],
        names[(axis + 2) % 3]
    );
    let out = suffix(&[
        op(
            7,
            false,
            &(a * scale).to_string(),
            &[(&left, pose([20, 25, 4]))],
        ),
        op(
            12,
            bevel,
            &(d * scale).to_string(),
            &[(&back, pose([40, 35, 4]))],
        ),
    ])
    .apply(&body)
    .unwrap();
    assert_eq!(out.interfaces, b.interfaces);
    assert_eq!(out.parents.len(), b.parents.len());
    let mut seen = [false; 3];
    for f in &out.boundary_regions {
        let role = f
            .lineage
            .field("role")
            .and_then(Json::text)
            .unwrap_or_default();
        let k = match role {
            "rolling_corner" => 0,
            "upright_round" | "upright_chamfer" => 1,
            "floor_round" | "floor_chamfer" => 2,
            _ => continue,
        };
        seen[k] = true;
        let r = &f.region;
        let p = out.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let samples = |u: [Ratio; 2]| [u[0], mean([u[0], mean(u)]), mean(u), u[1]];
        for t in samples(r.domain[0]) {
            for z in samples(r.domain[1]) {
                let mut varying = [t, z].into_iter();
                let u = std::array::from_fn(|i| {
                    if i == r.axis {
                        rat(i128::from(r.upper), 1)
                    } else {
                        varying.next().unwrap()
                    }
                });
                let x = p.evaluate(u).unwrap().point;
                let [x, y, z]: [Q; 3] = std::array::from_fn(|i| {
                    let j = (i + axis) % 3;
                    (&x[j] - integer(offset[j])) / integer(scale)
                });
                let (x, y, z) = (x - integer(20), integer(35) - y, z - integer(4));
                let (big, small) = (integer(a), integer(d));
                let rho2 = sq(&x - &big) + sq(&z - &big);
                let first = f.lineage.field("operation_id").and_then(Json::text) == Ok("feature-7");
                match k {
                    0 if bevel => assert_eq!(rho2, sq(big - small + y)),
                    0 if a == d => assert_eq!(rho2 + sq(y - &small), sq(small)),
                    0 => {
                        let major = sq(big - &small);
                        let term = &rho2 + sq(y - &small) + &major - sq(small);
                        assert!(term >= integer(0));
                        assert_eq!(sq(term), integer(4) * major * rho2);
                    }
                    1 if bevel => assert_eq!(x + y, small),
                    1 => assert_eq!(sq(x - &small) + sq(y - &small), sq(small)),
                    _ if first => assert_eq!(rho2, sq(big)),
                    _ if bevel => assert_eq!(y + z, small),
                    _ => assert_eq!(sq(y - &small) + sq(z - &small), sq(small)),
                }
            }
        }
    }
    assert!(seen.into_iter().all(|v| v));
}

#[test]
fn public_rolling_corner() {
    let b = built(RECT);
    for (a, d, bevel) in [(1, 1, false), (2, 1, false), (2, 1, true)] {
        check_round_pair(&b, 1, 0, [0; 3], a, d, bevel);
        check_round_pair(&b, 3, 2, [-2, 5, 7], a, d, bevel);
    }
    let before = b.to_json();
    for (bevel, size) in [(true, "2"), (true, "3"), (false, "3")] {
        assert!(suffix(&[
            op(7, false, "2", &[("F2:-x|F2:-z", [20, 25, 4])]),
            op(12, bevel, size, &[("F2:+y|F2:-z", [40, 35, 4])])
        ])
        .apply(&b)
        .is_err());
    }
    assert_eq!(before, b.to_json());
}
#[test]
fn generated_rolling_corner() {
    let b = built(RECT);
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as u32
    };
    for _ in 0..50 {
        let a = 1 + (next() % 4) as i32;
        let d = 1 + (next() % a as u32) as i32;
        check_round_pair(
            &b,
            1 + (next() % 5) as i32,
            (next() % 3) as usize,
            std::array::from_fn(|_| (next() % 40) as i32 - 20),
            a,
            d,
            a > d && next() % 2 == 0,
        );
    }
}
