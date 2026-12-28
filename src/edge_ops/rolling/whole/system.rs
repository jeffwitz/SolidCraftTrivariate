//! Intersect the inward rolling arc with one original station surface.
//! All positions are relative to the moving sharp edge. The two support
//! stations can differ, and both can pass an end of the source.
use super::*;
use std::ops::{Add, Mul, Sub};

pub(super) trait Real:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    fn c(x: f64) -> Self;
}
impl Real for f64 {
    fn c(x: f64) -> Self {
        x
    }
}
impl Real for B {
    fn c(x: f64) -> Self {
        B::point(x)
    }
}
#[derive(Clone, Copy)]
struct D<T> {
    v: T,
    d: X<T>,
}
impl<T: Real> Real for D<T> {
    fn c(x: f64) -> Self {
        Self::fixed(T::c(x))
    }
}
impl<T: Real> D<T> {
    fn fixed(v: T) -> Self {
        Self {
            v,
            d: [T::c(0.); N],
        }
    }
}
impl<T: Real> Add for D<T> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        Self {
            v: self.v + r.v,
            d: from_fn(|i| self.d[i] + r.d[i]),
        }
    }
}
impl<T: Real> Sub for D<T> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        Self {
            v: self.v - r.v,
            d: from_fn(|i| self.d[i] - r.d[i]),
        }
    }
}
impl<T: Real> Mul for D<T> {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        Self {
            v: self.v * r.v,
            d: from_fn(|i| self.v * r.d[i] + self.d[i] * r.v),
        }
    }
}

impl<T: Real> Map<T> {
    pub fn dot(&self, a: P<T>, b: P<T>) -> T {
        (0..3).fold(T::c(0.), |s, k| s + a[k] * b[k] * self.metric[k])
    }
    pub fn tangent(&self, i: usize, p: P<T>) -> P<T> {
        from_fn(|k| (0..3).fold(self.line[i][k], |v, j| v + self.hess[i][j][k] * p[j]))
    }
    fn relative(&self, u: T, d: P<T>) -> P<T> {
        let mut mid = d.map(|x| x * T::c(0.5));
        mid[0] = mid[0] + u;
        let mut p = [T::c(0.); 3];
        for i in 0..3 {
            let t = self.tangent(i, mid);
            p = from_fn(|k| p[k] + t[k] * d[i]);
        }
        p
    }
    pub fn equations(&self, u: T, z: T, x: X<T>) -> X<T> {
        let [l, v, r, t, c0, c1, c2, w, a, b] = x;
        let c = [c0, c1, c2];
        let zero = T::c(0.);
        let one = T::c(1.);
        let half = T::c(0.5);
        let delta = |d| {
            let p = self.relative(u, d);
            from_fn(|k| p[k] - c[k])
        };
        let da = delta([l, v, zero]);
        let db = delta([r, zero, t]);
        let e = delta([zero, a, b]);
        let m = from_fn(|i| (da[i] + db[i]) * half);
        let p = [u + l, v, zero];
        let q = [u + r, zero, t];
        let h = one - z;
        let den = w * (one + T::c(2.) * h * z * (w - one));
        let arc = |k: usize| den * e[k] - h * (h * w + z) * da[k] - z * (z * w + h) * db[k];
        [
            self.dot(da, self.tangent(0, p)),
            self.dot(da, self.tangent(1, p)),
            (self.dot(da, da) - one) * half,
            self.dot(db, self.tangent(0, q)),
            self.dot(db, self.tangent(2, q)),
            (self.dot(db, db) - one) * half,
            w * w - self.dot(m, m),
            arc(0),
            arc(1),
            arc(2),
        ]
    }
    pub fn jac(&self, u: T, z: T, x: X<T>) -> (X<T>, X<X<T>>) {
        let e = self.cast(D::fixed).equations(
            D::fixed(u),
            D::fixed(z),
            from_fn(|i| {
                let mut y = D::fixed(x[i]);
                y.d[i] = T::c(1.);
                y
            }),
        );
        (e.map(|r| r.v), e.map(|r| r.d))
    }
    pub fn inward(&self, u: T, x: X<T>) -> [T; 2] {
        let zero = T::c(0.);
        let c = [x[4], x[5], x[6]];
        let d = |p| {
            let y = self.relative(u, p);
            from_fn(|k| c[k] - y[k])
        };
        [
            self.dot(
                d([x[0], x[1], zero]),
                self.tangent(2, [u + x[0], x[1], zero]),
            ),
            self.dot(
                d([x[2], zero, x[3]]),
                self.tangent(1, [u + x[2], zero, x[3]]),
            ),
        ]
    }
}

// This inverse proposes a preconditioner only. Its full defect is
// certified over an interval box before any geometry can be returned.
pub(super) fn inverse(mut a: X<X<f64>>) -> Result<X<X<f64>>> {
    let mut m: X<X<_>> = from_fn(|i| from_fn(|j| f64::from(i == j)));
    for i in 0..N {
        let k = (i..N)
            .max_by(|&j, &k| a[j][i].abs().total_cmp(&a[k][i].abs()))
            .unwrap();
        a.swap(i, k);
        m.swap(i, k);
        let p = a[i][i];
        if !p.is_finite() || p == 0. {
            return Err("singular rolling predictor");
        }
        for j in 0..N {
            a[i][j] /= p;
            m[i][j] /= p
        }
        for j in 0..N {
            if j == i {
                continue;
            }
            let x = a[j][i];
            for k in 0..N {
                a[j][k] -= x * a[i][k];
                m[j][k] -= x * m[i][k]
            }
        }
    }
    Ok(m)
}

impl Map<f64> {
    fn sample(&self, u: f64, z: f64) -> Result<X<f64>> {
        let dir: [_; 2] = from_fn(|i| {
            let v = self.tangent(i + 1, [u, 0., 0.]);
            let len = self.dot(v, v).sqrt();
            v.map(|x| x / len)
        });
        let unit = |i| {
            let d = self.tangent(i, [u, 0., 0.]);
            self.dot(d, d).sqrt().recip()
        };
        let mut x = [
            0.,
            unit(1),
            0.,
            unit(2),
            0.,
            0.,
            0.,
            std::f64::consts::FRAC_1_SQRT_2,
            unit(1) * (1. - z),
            unit(2) * z,
        ];
        for k in 0..3 {
            x[k + 4] = dir[0][k] + dir[1][k]
        }
        for _ in 0..9 {
            let (f, j) = self.jac(u, z, x);
            let m = inverse(j)?;
            x = from_fn(|i| x[i] - (0..N).map(|k| m[i][k] * f[k]).sum::<f64>());
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite rolling predictor");
        }
        Ok(x)
    }

    // One Hermite jet per grid vertex. Numerical differences only propose
    // coefficients. Every coefficient is covered by the residual check.
    fn jet(&self, u: f64, z: f64, nu: usize, nz: usize) -> Result<[X<f64>; 4]> {
        let h = 1. / 4096.;
        let mut samples = [[[0.; N]; 3]; 3];
        for (i, row) in samples.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = self.sample(u + (i as f64 - 1.) * h, z + (j as f64 - 1.) * h)?
            }
        }
        let du = 6. * h * nu as f64;
        let dz = 6. * h * nz as f64;
        let dx = |i: usize, k: usize| (samples[2][i][k] - samples[0][i][k]) / du;
        let mut p = [
            samples[1][1],
            from_fn(|k| dx(1, k)),
            from_fn(|k| (samples[1][2][k] - samples[1][0][k]) / dz),
            from_fn(|k| (dx(2, k) - dx(0, k)) / dz),
        ];
        if z == 0. || z == 1. {
            let k = if z == 0. { 9 } else { 8 };
            for row in &mut p {
                row[k] = 0.
            }
        }
        Ok(p.map(|row| row.map(|x| (x * GRID).round() / GRID)))
    }
    pub fn fit(&self, nu: usize, nz: usize) -> Result<Vec<Net>> {
        let mut jets = vec![];
        for i in 0..=nu {
            for j in 0..=nz {
                jets.push(self.jet(i as f64 / nu as f64, j as f64 / nz as f64, nu, nz)?);
            }
        }
        let mut nets = vec![];
        let d = [0., 1., -1., 0.];
        for i in 0..nu {
            for j in 0..nz {
                let net = from_fn(|r| {
                    let (a, b) = (r / 4, r % 4);
                    let p = jets[(i + a / 2) * (nz + 1) + j + b / 2];
                    from_fn(|k| p[0][k] + d[a] * p[1][k] + d[b] * p[2][k] + d[a] * d[b] * p[3][k])
                });
                nets.push(net)
            }
        }
        Ok(nets)
    }
}
