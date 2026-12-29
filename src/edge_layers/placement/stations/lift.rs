use super::*;
use crate::{
    exact::{spline_tensor, vector::ReferenceNet},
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
    fn degrees(&self, shell: bool) -> [usize; 3] {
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
        if shell {
            let d = match self.lift {
                Lift::Plane => 1,
                Lift::Arc(_, _) => 4,
                Lift::Sphere(_) => 5,
            };
            [d, d, 1]
        } else {
            degrees
        }
    }

    fn reference(&self, degrees: [usize; 3], shell: bool) -> Result<ReferenceNet> {
        let eval = |p: &Point3, outer: Option<Point3>| {
            let mut h = self.lift.value(p, shell);
            if let Some(q) = outer {
                for j in 0..3 {
                    h[j] = &h[3] * &q[j];
                }
            }
            h
        };
        let breaks = from_fn(|_| vec![Q::zero(), Q::one()]);
        let (_, net) = if degrees == [1; 3] {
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
        ReferenceNet::new(&net).map_err(|e| e.message())
    }
}

/// Local to one placement. The key contains the full rational guide cell,
/// the analytic map and its extraction degrees, never just corner valence.
pub(super) type Charts = Map<(Piece, bool, [usize; 3]), ReferenceNet>;

impl Piece {
    fn chart(&self, shell: bool) -> (Piece, [usize; 3], [usize; 3], usize) {
        let (world, lift) = match self.lift {
            Lift::Plane => ([0, 1, 2], Lift::Plane),
            Lift::Sphere(order) => (order, Lift::Sphere([0, 1, 2])),
            Lift::Arc([i, j], other) => (
                [i, j, 3 - i - j],
                Lift::Arc([0, 1], other.map(|a| usize::from(a != i))),
            ),
        };
        let local = self.q.each_ref().map(|p| world.map(|i| p[i].clone()));
        // Use the same parameter cube for reflected or permuted copies.
        // On ruled cells the final axis already has fixed inner/outer ends.
        let mut start = 0;
        let mut axes = [0, 1, 2];
        if !shell {
            start = (0..8).min_by_key(|&b| &local[b]).unwrap();
            axes.sort_by_key(|&a| &local[start ^ (1 << a)]);
        }
        let q = from_fn(|i| {
            let bits = axes
                .iter()
                .enumerate()
                .fold(start, |b, (k, a)| b ^ (((i >> k) & 1) << a));
            local[bits].clone()
        });
        (Piece { q, lift }, world, axes, start)
    }

    pub(super) fn parent(
        &self,
        frame: &Frame,
        id: usize,
        shell: bool,
        charts: &mut Charts,
    ) -> Result<WideNurbsVolume> {
        let degrees = self.degrees(shell);
        let shape = degrees.map(|d| d + 1);
        let (guide, world, axes, start) = self.chart(shell);
        let orders = axes.map(|a| degrees[a]);
        let net = match charts.entry((guide, shell, orders)) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => {
                let poles = e.key().0.reference(orders, shell)?;
                e.insert(poles)
            }
        };
        let local = net
            .place(&frame.origin, world.map(|j| &frame.vector[j]))
            .map_err(|e| e.message())?;
        let controls = spline_tensor::coordinates(shape)
            .map(|p| {
                let q = axes.map(|a| {
                    if start & (1 << a) == 0 {
                        p[a]
                    } else {
                        degrees[a] - p[a]
                    }
                });
                local[spline_tensor::index(orders.map(|d| d + 1), q)]
            })
            .collect();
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
