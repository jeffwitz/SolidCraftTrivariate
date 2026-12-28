//! Two-jet enclosures and global clearance of the ball in radius units.
use super::*;
use crate::exact::{enclosure::patch_hull, spline_tensor::index, tensor_jacobian::TensorBernstein};

pub(super) struct Net {
    pub(super) shape: [usize; 2],
    pub(super) points: Vec<[Q; 4]>,
}
impl Net {
    // The last axis is fixed to one of the two ends of the parent.
    pub fn face(v: &WideNurbsVolume, axes: [usize; 3], upper: bool, frame: &Frame) -> Self {
        let [a, b, c] = axes;
        let shape = [v.shape[a], v.shape[b]];
        let mut points = vec![];
        for i in 0..shape[0] {
            for j in 0..shape[1] {
                let mut at = [0; 3];
                at[a] = i;
                at[b] = j;
                at[c] = if upper { v.shape[c] - 1 } else { 0 };
                let p = frame.local(v.controls[index(v.shape, at)]);
                points.push(p);
            }
        }
        Self { shape, points }
    }
    fn derivative(&self, axis: usize) -> Result<Self> {
        if self.shape[axis] == 1 {
            return Ok(Self {
                shape: [1, 1],
                points: vec![from_fn(|_| Q::zero())],
            });
        }
        let mut shape = self.shape;
        let d = [shape[0] - 1, shape[1] - 1, 0];
        shape[axis] -= 1;
        let mut points = vec![from_fn(|_| Q::zero()); shape[0] * shape[1]];
        for k in 0..4 {
            let field =
                TensorBernstein::new(d, self.points.iter().map(|p| p[k].clone()).collect())?;
            for (p, value) in points.iter_mut().zip(field.derivative(axis)?.values) {
                p[k] = value;
            }
        }
        Ok(Self { shape, points })
    }
    fn bound(&self, uv: [&I; 2]) -> Result<[I; 4]> {
        patch_hull(&self.points, self.shape, uv)
    }

    // The positive-weight surface lies inside the Cartesian control hull.
    pub fn clear(&self, center: &V, g: &[Q; 3]) -> bool {
        let dist: Q = (0..3)
            .map(|k| {
                let x: Vec<_> = self.points.iter().map(|p| &p[k] / &p[3]).collect();
                I::hull(x.iter()).sub(&center[k]).square().0 * &g[k]
            })
            .sum();
        dist > Q::one()
    }
}

pub(super) struct Face {
    metric: [Q; 3],
    pub(super) net: Net,
    pub(super) du: Net,
    pub(super) dv: Net,
    second: [Net; 3],
}
pub(super) struct Jet {
    pub metric: [Q; 3],
    pub p: V,
    pub u: V,
    pub v: V,
    pub second: [V; 3],
}

impl Face {
    pub fn new(net: Net, metric: &[Q; 3]) -> Result<Self> {
        let du = net.derivative(0)?;
        let dv = net.derivative(1)?;
        let second = [du.derivative(0)?, du.derivative(1)?, dv.derivative(1)?];
        Ok(Self {
            metric: metric.clone(),
            net,
            du,
            dv,
            second,
        })
    }
    pub fn jet(&self, uv: [&I; 2]) -> Result<Jet> {
        if uv
            .iter()
            .any(|a| a.0.is_negative() || a.1 > Q::one() || a.0 > a.1)
        {
            return Err("contact leaves a support face");
        }
        let h = self.net.bound(uv)?;
        let a = self.du.bound(uv)?;
        let b = self.dv.bound(uv)?;
        if !h[3].0.is_positive() {
            return Err("nonpositive weight enclosure");
        }
        let inv = I(h[3].1.recip(), h[3].0.recip());
        let p: V = from_fn(|k| h[k].mul(&inv));
        let first = |d: &[I; 4]| -> V { from_fn(|k| d[k].sub(&d[3].mul(&p[k])).mul(&inv)) };
        let u = first(&a);
        let v = first(&b);
        let mixed = |n: usize, x: &V, y: &V, wx: &I, wy: &I| -> Result<V> {
            let c = self.second[n].bound(uv)?;
            Ok(from_fn(|k| {
                c[k].sub(&c[3].mul(&p[k]))
                    .sub(&wx.mul(&y[k]))
                    .sub(&wy.mul(&x[k]))
                    .mul(&inv)
            }))
        };
        let second = [
            mixed(0, &u, &u, &a[3], &a[3])?,
            mixed(1, &u, &v, &a[3], &b[3])?,
            mixed(2, &v, &v, &b[3], &b[3])?,
        ];
        Ok(Jet {
            metric: self.metric.clone(),
            p,
            u,
            v,
            second,
        })
    }

    // Global strict convexity of half the squared distance to every
    // enclosed center rules out any competing minimum on this support.
    pub fn clearance(&self, c: &V, box_uv: [I; 2], depth: usize) -> Result<()> {
        let j = self.jet(box_uv.each_ref())?;
        let [a, b, d] = j.hessian(&j.delta(c));
        if a.0.is_positive() && a.mul(&d).sub(&b.square()).0.is_positive() {
            return Ok(());
        }
        if depth == 0 {
            return Err("cannot exclude another contact on the support");
        }
        for child in bisect(box_uv) {
            self.clearance(c, child, depth - 1)?;
        }
        Ok(())
    }
}
fn bisect(b: [I; 2]) -> [[I; 2]; 2] {
    let i = usize::from(&b[0].1 - &b[0].0 < &b[1].1 - &b[1].0);
    let mid = (&b[i].0 + &b[i].1) / Q::from_integer(2.into());
    let mut lo = b.clone();
    let mut hi = b;
    lo[i].1 = mid.clone();
    hi[i].0 = mid;
    [lo, hi]
}
impl Jet {
    pub fn dot(&self, a: &V, b: &V) -> I {
        I::sum((0..3).map(|k| a[k].mul(&b[k]).scale(&self.metric[k])))
    }
    pub fn norm2(&self, a: &V) -> I {
        I::sum((0..3).map(|k| a[k].square().scale(&self.metric[k])))
    }
    pub fn delta(&self, c: &V) -> V {
        from_fn(|i| c[i].sub(&self.p[i]))
    }
    pub fn hessian(&self, d: &V) -> [I; 3] {
        [
            self.norm2(&self.u).sub(&self.dot(d, &self.second[0])),
            self.dot(&self.u, &self.v)
                .sub(&self.dot(d, &self.second[1])),
            self.norm2(&self.v).sub(&self.dot(d, &self.second[2])),
        ]
    }
    pub fn inward(&self, c: &V, positive: bool) -> bool {
        let normal: V = from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            self.u[j].mul(&self.v[k]).sub(&self.u[k].mul(&self.v[j]))
        });
        let delta = self.delta(c);
        let sign = I::sum((0..3).map(|k| normal[k].mul(&delta[k])));
        if positive {
            sign.0.is_positive()
        } else {
            sign.1.is_negative()
        }
    }
}
