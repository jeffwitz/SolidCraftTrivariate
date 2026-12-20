use solidcraft_trivariate::{
    analysis_round::{plan, Request},
    exact::bezier::Q,
};
fn q(n: usize) -> Q {
    Q::from_integer(n.into())
}
fn input() -> Request<'static> {
    Request {
        stock: "base",
        treatment: "round",
        walls: ["a", "b", "c", "d"],
        lengths: [q(9), q(10), q(11)],
        radius: q(2),
        max_elements: 12000,
        max_kappa: q(50),
    }
}
#[test]
fn generated_miters_in_moved_frames() {
    let mut seed = 13481u32;
    for _ in 0..50 {
        let mut req = input();
        let r = &req.radius;
        req.lengths = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            r * q(16 + (seed % 13) as usize) / q(4)
        });
        let m = plan(&req).unwrap();
        req.lengths = req.lengths.map(|x| x * q(3));
        req.radius *= q(3);
        let n = plan(&req).unwrap();
        assert_eq!(m.counts, n.counts);
        assert_eq!(m.cells.len(), n.cells.len());
        for ((key, a), (other, b)) in m.cells.iter().zip(&n.cells) {
            assert_eq!(key, other);
            assert_eq!(a.proof.kappa2_squared_upper, b.proof.kappa2_squared_upper);
            assert_eq!(&a.proof.det_lower * q(27), b.proof.det_lower);
            assert!(a.proof.det_lower > q(0));
            for (p, t) in a.net.iter().zip(&b.net) {
                assert!(p[3] > q(0));
                assert_eq!(p[3], t[3]);
                for axis in [1, 2, 0] {
                    assert_eq!(
                        &p[axis] * q(3) + q(axis) * &p[3],
                        &t[axis] + q(axis) * &t[3]
                    );
                }
            }
        }
    }
}
#[test]
fn rejections() {
    for fault in 0..7 {
        let mut r = input();
        match fault {
            0 => r.radius = q(0),
            1 => r.lengths[0] = q(4),
            2 => r.lengths[2] = q(2),
            3 => r.max_elements = 1,
            4 => r.max_kappa = q(2),
            5 => r.walls[0] = r.walls[2],
            _ => r.lengths[1] = q(401) / q(100),
        };
        let original = r.lengths.clone();
        assert!(plan(&r).is_err());
        assert_eq!(r.lengths, original);
    }
}
