//! Closed-unit-span test for orthogonal extrusion. Sharp for a bilinear
//! map. The trace/determinant test is convex minus affine. So is the upper
//! norm test; the inverse lies in the convex hull of its corner values
//! (affine adjugate, positive affine determinant). No grid sampling.
mod rational;
use crate::exact::{bezier::Q, planar};
use num_bigint::BigInt as Z;
use num_traits::{Signed, Zero};

#[derive(Debug)]
struct Gram {
    a: Z,
    b: Z,
    dot: Z,
    det: Z,
    axial: Z,
}

impl Gram {
    fn fits(&self, [u, v, z]: [usize; 3], k: usize) -> bool {
        // Clear all dyadic denominators by scaling J by u*v*z.
        let kk = k * k;
        let a = &self.a * (v * v);
        let b = &self.b * (u * u);
        if (&a + &b) * k > &self.det * ((kk + 1) * u * v) {
            return false;
        }
        let (a, b) = (a * (z * z), b * (z * z));
        let h = &self.axial * (u * u * v * v);
        let s = &self.dot * (u * v * z * z);
        // The two symmetric differences must both be positive semidefinite.
        let psd = |x: Z, y: Z, t: Z| !x.is_negative() && !y.is_negative() && x * y >= &t * &t;
        psd(&h * kk - &a, &h * kk - &b, s.clone()) && psd(a * kk - &h, b * kk - h, s * kk)
    }
}

#[derive(Debug)]
pub(crate) struct Prism {
    bounds: Vec<Gram>,
    pub points: [planar::Point; 4],
    /// Maximum absolute cotangent. Monotone in angular condition.
    pub skew: Q,
}

impl Prism {
    /// `axial_ratio` is squared physical Z scale divided by squared XY
    /// scale. Multiply the entire Gram matrix by its denominator. No
    /// square root is needed even for an oblique primitive lattice.
    pub fn from_controls<C: crate::exact::vector::Coefficient + Copy>(
        c: &[[C; 4]],
        axial_ratio: &Q,
    ) -> Result<Self, &'static str> {
        if c.len() != 8 || c[0][3] <= C::zero() || !axial_ratio.is_positive() {
            return Err("expected a trilinear span");
        }
        let (w, low, high) = (c[0][3], c[0][2], c[1][2]);
        if high <= low
            || c.chunks_exact(2).any(|p| {
                let [x, y, z, t] = p[0];
                t != w || z != low || p[1] != [x, y, high, w]
            })
        {
            return Err("expected an equal-weight orthogonal extrusion");
        }
        let xy = [0, 2, 4, 6].map(|i| [c[i][0], c[i][1]].map(|x| Q::from_integer(x.into())));
        let mut corners = Vec::new();
        let mut skew = Q::zero();
        for i in 0..4 {
            let (j, l) = (i % 2, i / 2 * 2);
            let a = planar::sub(&xy[j + 2], &xy[j]);
            let b = planar::sub(&xy[l + 1], &xy[l]);
            let det = planar::cross2(&a, &b).to_integer();
            if !det.is_positive() {
                return Err("nonpositive prism corner");
            }
            let dot = planar::dot(&a, &b).abs().to_integer();
            skew = skew.max(Q::new(dot.clone(), det.clone()));
            let planar_scale = axial_ratio.denom();
            corners.push(Gram {
                a: planar::dot(&a, &a).to_integer() * planar_scale,
                b: planar::dot(&b, &b).to_integer() * planar_scale,
                dot: dot * planar_scale,
                det: det * planar_scale,
                axial: (Into::<Z>::into(high) - Into::<Z>::into(low)).pow(2) * axial_ratio.numer(),
            });
        }
        let points = xy.map(|p| p.map(|x| x / Into::<Z>::into(w)));
        Ok(Self {
            bounds: corners,
            points,
            skew,
        })
    }

    pub fn fits(&self, grid: [usize; 3], k: usize) -> bool {
        self.bounds.iter().all(|c| c.fits(grid, k))
    }
}

/// k_angle <= k iff 2 k |dot| <= (k^2 - 1) det.
pub(crate) fn angle_within(skew: &Q, k: usize) -> bool {
    skew.numer() * (2 * k) <= skew.denom() * (k * k - 1)
}
