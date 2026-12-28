//! Rolling a smaller tool along an existing round. At fixed y its
//! cross section is concentric with the first meridian. A bevel uses a
//! linear inset and a second round uses a circular one.
use super::*;

pub(super) struct Sweep {
    pub size: [Q; 2],
    pub bevel: bool,
}
impl Sweep {
    pub fn spherical(&self) -> bool {
        !self.bevel && self.size[0] == self.size[1]
    }
    fn fraction(&self, x: &XY, i: usize) -> Q {
        (q(1) - &x[i] / &self.size[i]).max(q(0))
    }
    fn map(&self, x: &XY, u: &Q, v: &Q) -> Point {
        let [r, b] = &self.size;
        let (w, h) = if self.bevel {
            (q(1), v.clone())
        } else {
            (q(1) + v * v, q(2) * v * v)
        };
        let d = q(1) + u * u;
        let radius = r * &w - b * &h;
        let weight = &w * &d;
        let ax = std::cmp::max(&x[0], r);
        let ay = std::cmp::max(&x[1], b);
        [
            ax * &weight - q(2) * u * &radius,
            ay * &weight - b * if self.bevel { v.clone() } else { q(2) * v } * &d,
            r * &weight - radius * (q(1) - u * u),
            weight,
        ]
    }
    pub fn bottom(&self, x: &XY) -> Point {
        if self.spherical() {
            return bottom(x, &self.size[0]);
        }
        self.map(
            x,
            &(self.fraction(x, 0) / q(3)),
            &(self.fraction(x, 1) / q(3)),
        )
    }
    fn active(&self, x: &XY, i: usize, s: &Q) -> Point {
        let t = self.fraction(x, 1 - i);
        let third = q(1) / q(3);
        let a = q(1) - s;
        if i == 0 {
            self.map(x, &(&third * &a + s), &(t * &third * (q(1) + s)))
        } else {
            // The upper return consists of an arc on the surviving
            // plane and the new upright continuation. Their break is
            // also an interior knot on this parent's tangent axis.
            let u = &a * &t * &third + s * (q(2) * &t).min(q(1));
            let v = &a * &third + s * (q(1) - (q(2) * t - q(1)).max(q(0)) * third);
            self.map(x, &u, &v)
        }
    }
    pub fn band(&self, x: &XY, wall: Option<usize>, s: &Q) -> Point {
        if self.spherical() {
            return band(x, &self.size[0], wall, s);
        }
        if let Some(i) = wall {
            return self.active(x, i, s);
        }
        let r = &self.size[0];
        let Some(i) = (0..2).find(|&i| x[i] < self.size[i]) else {
            return [x[0].clone(), x[1].clone(), s * r, q(1)];
        };
        let mut end = x.clone();
        end[i] = q(0);
        let a = self.bottom(&end);
        let b = self.active(&end, i, &q(1));
        let h = self.active(&end, i, &(q(1) / q(2)));
        let mid: Point = std::array::from_fn(|d| q(2) * &h[d] - (&a[d] + &b[d]) / q(2));
        let mut last = [x[0].clone(), x[1].clone(), r.clone(), q(1)];
        last[i] = self.size[i].clone();
        let t = &x[i] / &self.size[i];
        let top = mix(&b, &last, &t);
        last[2] /= q(2);
        let mid = mix(&mid, &last, &t);
        mix(&mix(&self.bottom(x), &mid, s), &mix(&mid, &top, s), s)
    }
    pub fn top(&self, x: &XY, wall: Option<usize>, height: &Q) -> Point {
        let mut p = self.band(x, wall, &q(1));
        if !self.spherical() && wall == Some(1) && self.fraction(x, 0) <= q(1) / q(2) {
            let t = q(2) * self.fraction(x, 0);
            let weight = if self.bevel { q(1) } else { q(2) };
            p[0] = &weight
                * ((q(1) - &t) * std::cmp::max(&x[0], &self.size[0]) + q(2) * &t * &self.size[1]);
            p[3] = weight * (q(1) + t);
        }
        p[2] = height * &p[3];
        p
    }
}
