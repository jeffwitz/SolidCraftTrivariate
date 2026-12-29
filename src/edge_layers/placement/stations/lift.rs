use super::*;
use crate::{
    exact::{spline_tensor, vector::encode_controls},
    nurbs_volume::WideNurbsVolume,
};

// In the reference triangle x+y<=1 the radial sides are linear.
// On x+y=1 the homogeneous point is (1-y/2)*(1-y²,2y,1+y²).
fn disk(x: &Q, y: &Q) -> ([Q; 2], Q) {
    (
        [
            x * (Q::one() + y * (Q::one() - y) * fraction(1, 2)),
            y * (Q::one() + x),
        ],
        Q::one() - x * x * y * fraction(1, 2),
    )
}

fn boundary_sum([x, y, z]: [&Q; 3]) -> H {
    let ([a, b], k) = disk(x, y);
    let ([i, j], l) = disk(y, z);
    let ([p, q], m) = disk(x, z);
    [a + p - x, b + i - y, j + q - z, &k + l + m - fraction(2, 1)].map(|c| c * &k)
}

// On the simplex cap x+y+z=1, map to the quarter disk first,
// then invert stereographic projection. The positive gauge makes
// this trace equal to the sum on each of its three straight rims.
fn octant([x, y, z]: [&Q; 3]) -> H {
    let ([a, b], w) = disk(x, y);
    let c = w + z;
    let scale = Q::one() - z * fraction(1, 2);
    stereographic(a, b, c).map(|h| h * &scale)
}

// A dual ruling needs only the sphere itself, with no extension to
// the coordinate faces of the inner tetrahedron. On x+y+z=1 use a
// quadratic projector. Its three rims have the same rational *maps*
// as disk, up to a positive homogeneous factor. A fixed outer point
// above each inner point needs the same weight on that ruling only.
// The lifted surface has degree four and the ruled cell at most five.
fn spherical_face([x, y, z]: [&Q; 3]) -> H {
    let two = fraction(2, 1);
    let a = x * (&two - x);
    let b = y * &two;
    let c = Q::one() + &two * z + (y + z).pow(2);
    stereographic(a, b, c)
}

fn stereographic(a: Q, b: Q, c: Q) -> H {
    let r = &a * &a + &b * &b;
    let half = fraction(1, 2);
    [
        &a * &c,
        &b * &c,
        (&c * &c - &r) * &half,
        (&c * &c + r) * &half,
    ]
}

// Homogenize the face residual to total degree seven. It vanishes
// on every coordinate plane so adjacent disk sectors are unchanged.
fn ball(p: [&Q; 3]) -> H {
    let mut h = boundary_sum(p);
    let t: Q = p.iter().copied().sum();
    if !t.is_zero() {
        let q = p.map(|x| x / &t);
        let rim = q.each_ref();
        let delta = octant(rim);
        let base = boundary_sum(rim);
        let scale = t.pow(7);
        for j in 0..4 {
            h[j] += &scale * (&delta[j] - &base[j]);
        }
    }
    h
}

impl Lift {
    fn value(self, p: &Point3, shell: bool) -> H {
        match self {
            Lift::Plane => lift(p),
            Lift::Sphere(order) => {
                let args = order.map(|i| &p[i]);
                let [x, y, z, w] = if shell {
                    spherical_face(args)
                } else {
                    ball(args)
                };
                let mut h = [x, y, z, w];
                let src = h.clone();
                for i in 0..3 {
                    h[order[i]] = src[i].clone();
                }
                h
            }
            Lift::Arc([i, j], duplicate) => {
                let ([a, b], w) = disk(&p[i], &p[j]);
                let k = 3 - i - j;
                let mut h = lift(p);
                h[i] = a;
                h[j] = b;
                // Scale the unused coordinate by the same factor as
                // the larger one across the internal mitre bisector.
                h[k] = match duplicate {
                    Some(d) if d == i => {
                        &p[k] * (Q::one() + &p[j] * (Q::one() - &p[j]) * fraction(1, 2))
                    }
                    Some(_) => &p[k] * (Q::one() + &p[i]),
                    None => &p[k] * &w,
                };
                h[3] = w;
                h
            }
        }
    }
}

impl Piece {
    pub fn parent(&self, frame: &Frame, id: usize, shell: bool) -> Result<WideNurbsVolume> {
        let degrees = match self.lift {
            Lift::Plane => [1; 3],
            Lift::Sphere(_) => [7; 3],
            Lift::Arc([i, j], None)
                if self.q[0][i] == self.q[1][i]
                    && self.q[0][j] == self.q[1][j]
                    && (0..4).all(|n| {
                        [i, j]
                            .iter()
                            .all(|&a| self.q[2 * n][a] == self.q[2 * n + 1][a])
                    }) =>
            {
                [1, 3, 3]
            }
            Lift::Arc(_, None) => [4; 3],
            Lift::Arc(_, Some(_)) => [3; 3],
        };
        let degrees = if shell {
            let d = match self.lift {
                Lift::Plane => 1,
                Lift::Arc(_, _) => 4,
                Lift::Sphere(_) => 5,
            };
            [d, d, 1]
        } else {
            degrees
        };
        let eval = |p: &Point3, outer: Option<Point3>| {
            let mut h = self.lift.value(p, shell);
            if let Some(q) = outer {
                for j in 0..3 {
                    h[j] = &h[3] * &q[j];
                }
            }
            let mut xyz = mul(&frame.origin, &h[3]);
            for i in 0..3 {
                xyz = add(&xyz, &mul(&frame.vector[i], &h[i]));
            }
            let [x, y, z] = xyz;
            [x, y, z, h[3].clone()]
        };
        let breaks = from_fn(|_| vec![Q::zero(), Q::one()]);
        let (shape, net) = if degrees == [1; 3] {
            (
                [2; 3],
                spline_tensor::coordinates([2; 3])
                    .map(|[a, b, c]| eval(&self.q[a + 2 * b + 4 * c], None))
                    .collect(),
            )
        } else {
            spline_tensor::interpolate_pieces(degrees, &breaks, |uvw| {
                let mut p = uvw.clone();
                if shell {
                    p[2] = Q::zero();
                }
                let outer = (shell && !uvw[2].is_zero())
                    .then(|| spline_tensor::trilinear(&self.q, uvw.each_ref()));
                Ok(eval(
                    &spline_tensor::trilinear(&self.q, p.each_ref()),
                    outer,
                ))
            })?
        };
        let controls = encode_controls(&net, [0; 3]).map_err(|e| e.message())?;
        let knots =
            degrees.map(|d| [vec![Ratio::zero(); d + 1], vec![Ratio::one(); d + 1]].concat());
        Ok(WideNurbsVolume {
            id: format!("layer_view_{id}"),
            degrees,
            shape,
            knots,
            controls,
        })
    }
}
