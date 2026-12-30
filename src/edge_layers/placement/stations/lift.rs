use super::*;
use crate::{
    exact::{spline_tensor, vector::ReferenceNet},
    nurbs_volume::WideNurbsVolume,
};

// A quadratic extension of the stereographic rim. On x+y=1 the
// homogeneous point is (1-y²,2y,1+y²), with no extra linear factor.
// On either coordinate axis the projected radius stays unchanged.
fn disk(x: &Q, y: &Q) -> ([Q; 2], Q) {
    (
        [x * (Q::one() + y), y * (Q::one() + x + y)],
        Q::one() + y - x * y,
    )
}

// Extend the three disk faces to the tetrahedron. Choose their gauges
// to agree as homogeneous polynomials on the common axes AND the
// spherical rim. Inclusion-exclusion removes each repeated axis.
fn boundary_sum([x, y, z]: [&Q; 3]) -> H {
    let ([a, b], u) = disk(x, y);
    let ([c, d], v) = disk(x, z);
    let ([e, f], w) = disk(y, z);
    let h = (Q::one() + z).pow(2);
    let k = (Q::one() + y + z).pow(2);
    let gy = (Q::one() + y).pow(2);
    let gz = (Q::one() + z) * &h;
    [
        a * &u + c * &h - x,
        b * &u + e * &k - y * &gy,
        d * &h + f * &k - z * &gz,
        u.pow(2) + v * h + w * k - gy - gz,
    ]
}

// The quartic spherical face has rim gauges 1+y², (1+z)² and 4
// on z=0, y=0 and x=0, respectively. A dual ruling to a bilinear
// exterior multiplies its weight by one more linear factor per axis.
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

// Homogenize the face residual to total degree four. It vanishes
// on every coordinate plane so adjacent disk sectors are unchanged.
fn ball(p: [&Q; 3]) -> H {
    let mut h = boundary_sum(p);
    let t: Q = p.iter().copied().sum();
    if !t.is_zero() {
        let q = p.map(|x| x / &t);
        let rim = q.each_ref();
        let delta = spherical_face(rim);
        let base = boundary_sum(rim);
        let scale = t.pow(4);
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
                    Some(d) if d == i => &p[k] * (Q::one() + &p[j]),
                    Some(_) => &p[k] * (Q::one() + &p[i] + &p[j]),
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
            Lift::Sphere(_) => [4; 3],
            Lift::Arc([i, j], None)
                if self.q[0][i] == self.q[1][i]
                    && self.q[0][j] == self.q[1][j]
                    && (0..4).all(|n| {
                        [i, j]
                            .iter()
                            .all(|&a| self.q[2 * n][a] == self.q[2 * n + 1][a])
                    }) =>
            {
                [1, 2, 2]
            }
            Lift::Arc(_, None) => [3; 3],
            Lift::Arc(_, Some(_)) => [2; 3],
        };
        if shell {
            let d = match self.lift {
                Lift::Plane => 1,
                Lift::Arc(_, _) => 3,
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
