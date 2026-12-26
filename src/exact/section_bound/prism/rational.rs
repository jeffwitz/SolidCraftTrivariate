//! Convex inner certificate, not a four-corner test. In one Bernstein
//! basis, test the two symmetric matrix inequalities coefficientwise.
//! Nonnegative basis functions and convexity of the PSD cone carry both
//! inequalities to every point. Keep the signed mixed term in the net
//! until after subdivision. No proof split changes the map or its clock.
use super::super::{columns, metrics, weight_fourth, Net, Result, B};
use super::{Gram, Prism, Q, Z};
use num_integer::Integer;
use num_traits::{One, Signed};

impl Prism {
    pub(crate) fn from_span<C: crate::exact::vector::Coefficient + Copy>(
        degrees: [usize; 3],
        c: &[[C; 4]],
        axial_ratio: &Q,
    ) -> Result<Self> {
        if degrees == [1; 3] && c.iter().all(|p| p[3] == c[0][3]) {
            return Self::from_controls(c, axial_ratio);
        }
        let [a, b, 1] = degrees else {
            return Err("expected a linear height");
        };
        if a == 0 || b == 0 || c.len() != 2 * (a + 1) * (b + 1) || !axial_ratio.is_positive() {
            return Err("invalid prism dimensions");
        }
        let (w, low, high) = (c[0][3], c[0][2], c[1][2]);
        if high <= low
            || c.chunks_exact(2).any(|p| {
                let [x, y, z, t] = p[0];
                t <= C::zero()
                    || Into::<Z>::into(z) * Into::<Z>::into(w)
                        != Into::<Z>::into(t) * Into::<Z>::into(low)
                    || p[1] != [x, y, p[1][2], t]
                    || Into::<Z>::into(p[1][2]) * Into::<Z>::into(w)
                        != Into::<Z>::into(t) * Into::<Z>::into(high)
            })
        {
            return Err("expected a positive orthogonal prism");
        }
        let h: Vec<_> = c.iter().step_by(2).copied().collect();
        let points = [0, b, a * (b + 1), h.len() - 1].map(|i| {
            let [x, y, _, t] = h[i];
            [x, y].map(|n| Q::new(n.into(), t.into()))
        });
        let height2 =
            Q::new(Into::<Z>::into(high) - Into::<Z>::into(low), w.into()).pow(2) * axial_ratio;
        let nets = polynomials([a, b], &h)?;
        let mut bounds = vec![];
        enclose(nets, &height2, 12, &mut 256, &mut bounds)?;
        let skew = bounds
            .iter()
            .map(|g| Q::new(g.dot.abs(), g.det.clone()))
            .max()
            .ok_or("empty prism enclosure")?;
        Ok(Self {
            bounds,
            points,
            skew,
        })
    }
}

fn polynomials<C: crate::exact::vector::Coefficient + Copy>(
    [a, b]: [usize; 2],
    h: &[[C; 4]],
) -> Result<[Net; 5]> {
    let xy = columns([a, b], h)?;
    let [f, g, d] = metrics(&xy)?;
    let [x, y, u, v] = xy;
    let mut s = x.product(&u)?;
    s.add_signed(&y.product(&v)?, 1)?;
    let s = s.product(&B::new([1, 1, 0], vec![Q::one(); 4])?)?;
    let net = |p: B| Net::from(([4 * a, 4 * b, 0], p.values));
    Ok([net(f), net(g), net(s), net(d), weight_fourth([a, b], h)?])
}

// A and B bound the squared lengths, S the dot product, D the
// determinant, W4 the common denominator. Use *one* scale for all five.
fn enclose(
    nets: [Net; 5],
    h2: &Q,
    depth: usize,
    fuel: &mut usize,
    out: &mut Vec<Gram>,
) -> Result<()> {
    let denominator = nets.iter().fold(Z::one(), |s, n| s.lcm(&n.scale));
    let scale = nets.each_ref().map(|n| &denominator / &n.scale);
    let start = out.len();
    for i in 0..nets[0].coeff.len() {
        let [a, b, dot, det, w4]: [Z; 5] = std::array::from_fn(|j| &nets[j].coeff[i] * &scale[j]);
        // A regular map need not have definite Gram coefficients in its
        // original basis. Restrict all five fields together if necessary.
        if !det.is_positive() || !a.is_positive() || &a * &b <= &dot * &dot {
            out.truncate(start);
            if depth == 0 || *fuel == 0 {
                return Err("indeterminate rational prism enclosure");
            }
            *fuel -= 1;
            // Splitting a constant direction would just duplicate the
            // same inequality and consume the shared proof budget twice.
            let mut axis = depth % 2;
            if !nets.iter().any(|net| net.varies(axis)) {
                axis = 1 - axis;
                if !nets.iter().any(|net| net.varies(axis)) {
                    return Err("nonpositive constant prism metric");
                }
            }
            let [a, b, s, d, w] = nets;
            let (a, l) = a.half(axis)?;
            let (b, m) = b.half(axis)?;
            let (s, n) = s.half(axis)?;
            let (d, o) = d.half(axis)?;
            let (w, p) = w.half(axis)?;
            enclose([a, b, s, d, w], h2, depth - 1, fuel, out)?;
            return enclose([l, m, n, o, p], h2, depth - 1, fuel, out);
        }
        out.push(Gram {
            a: a * h2.denom(),
            b: b * h2.denom(),
            dot: dot * h2.denom(),
            det: det * h2.denom(),
            axial: w4 * h2.numer(),
        });
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::section_bound::prism::angle_within;

    #[test]
    fn inclusive_physical_limit_for_a_mobius_clock() {
        // F=(s/(2-s), t, h z). The first derivative ranges over [1/2,2].
        let controls = |h: i64| {
            (0..8)
                .map(|i| {
                    let a = i / 4;
                    let w = 2 - a;
                    [a, i / 2 % 2 * w, i % 2 * w * h, w]
                })
                .collect::<Vec<_>>()
        };
        let prism = |h, ratio| Prism::from_span([1, 1, 1], &controls(h), &ratio).unwrap();
        let a = prism(25, Q::one());
        assert!(a.fits([1; 3], 50));
        assert!(!a.fits([1; 3], 49));
        assert!(angle_within(&a.skew, 1));
        let b = prism(26, Q::one());
        assert!(!b.fits([1; 3], 50));
        assert!(b.fits([1, 1, 2], 26));
        assert!(!b.fits([2, 1, 2], 50));
        assert!(prism(50, Q::new(1.into(), 4.into())).fits([1; 3], 50));
        for (i, k) in [(0, 3), (3, 2), (4, 2), (5, 0), (7, 3)] {
            let mut c = controls(1);
            c[i][k] += 1;
            assert!(Prism::from_span([1, 1, 1], &c, &Q::one()).is_err());
        }
    }

    #[test]
    fn unit_corners_cannot_hide_a_bad_interior_angle() {
        // F=(u+160 v²(1-v)²,v,z) is injective and has identity derivative
        // at all four corners. At v=1/4 its shear is 30, so k_angle>60.
        let c = (0..20)
            .map(|i| {
                let (u, v, z) = (i / 10, i / 2 % 5, i % 2);
                [12 * u + 320 * i64::from(v == 2), 3 * v, 12 * z, 12]
            })
            .collect::<Vec<_>>();
        let g = Prism::from_span([1, 4, 1], &c, &Q::one()).unwrap();
        assert!(!angle_within(&g.skew, 60));
        assert!(!g.fits([1; 3], 50));
    }

    #[test]
    fn orthogonal_columns_cannot_hide_a_slow_midspan() {
        // F=(u,y(v),z) with y'=(2v-1)²+1/100. Endpoint conditions
        // are 1.01; the true interior maximum is 100 at v=1/2.
        let c = (0..16)
            .map(|i| {
                [
                    300 * (i / 8),
                    [0, 101, 2, 103][(i / 2 % 4) as usize],
                    300 * (i % 2),
                    300,
                ]
            })
            .collect::<Vec<_>>();
        let g = Prism::from_span([1, 3, 1], &c, &Q::one()).unwrap();
        assert!(angle_within(&g.skew, 1));
        assert!(!g.fits([1; 3], 99));
        assert!(g.fits([1; 3], 100));
        assert!(g.fits([2, 1, 2], 50));
    }
}
