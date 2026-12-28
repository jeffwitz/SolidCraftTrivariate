//! Attach all interval boxes to the part. The rational axes are exactly
//! orthogonal. Their squared norms remain in the metric, even when the
//! lengths of the original chords are irrational.
use super::*;
use crate::exact::{
    polynomial::sqrt_enclosure,
    vector::{cross3_q, dot3_q},
};

type Point = [Q; 3];
pub(super) struct Frame {
    pub(super) origin: Point,
    pub(super) axes: [Point; 3],
    pub metric: Point,
    pub radius: Q,
}
impl Frame {
    pub fn new(v: &WideNurbsVolume, radius: Q) -> Result<Self> {
        let h = v.controls[0];
        let origin = from_fn(|i| Q::new(h[i].into(), h[3].into()));
        let axis = |k| super::super::trihedral::origin_chord(v, k).map(|d| d / &radius);
        let x = axis(0);
        let z = cross3_q(&x, &axis(1));
        let y = cross3_q(&z, &x);
        let mut axes = [x, y, z];
        for a in &mut axes {
            let length = sqrt_enclosure(&dot3_q(a, a), 32)?.1;
            if length.is_zero() {
                return Err("degenerate rolling frame");
            }
            for d in a {
                *d /= &length;
            }
        }
        let metric = from_fn(|k| dot3_q(&axes[k], &axes[k]));
        Ok(Self {
            origin,
            axes,
            metric,
            radius,
        })
    }
    pub fn local(&self, h: [i128; 4]) -> [Q; 4] {
        let w = Q::from_integer(h[3].into());
        let delta =
            from_fn(|k| (Q::from_integer(h[k].into()) - &w * &self.origin[k]) / &self.radius);
        from_fn(|k| {
            if k == 3 {
                w.clone()
            } else {
                dot3_q(&delta, &self.axes[k]) / &self.metric[k]
            }
        })
    }
    pub fn world(&self, p: &V) -> [[Q; 2]; 3] {
        from_fn(|i| {
            let x = I::sum((0..3).map(|k| p[k].scale(&self.axes[k][i])));
            [x.0, x.1].map(|t| &self.origin[i] + t * &self.radius)
        })
    }
}
