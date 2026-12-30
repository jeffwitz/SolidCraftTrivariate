//! Signed pyramid sum over outward, planar bilinear quads.
use solidcraft_trivariate::{exact::bezier::Q, nurbs_body::WideNurbsBody};
fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}
fn triple(a: &[Q; 3], b: &[Q; 3], c: &[Q; 3]) -> Q {
    (0..3)
        .map(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            &a[i] * (&b[j] * &c[k] - &b[k] * &c[j])
        })
        .sum()
}
pub(super) fn volume(b: &WideNurbsBody) -> Q {
    let mut v = q(0);
    for f in &b.boundary_regions {
        let p = b.parent(&f.region.parent_id).unwrap();
        assert_eq!(p.degrees, [1; 3]);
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
