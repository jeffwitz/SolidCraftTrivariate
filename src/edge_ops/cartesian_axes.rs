//! Correspondence of the parameter axes of rectangular layers with signed world axes.
use crate::{bracket::BracketBlock, exact::spline_tensor::index};

pub(crate) struct CartesianAxes {
    /// World coordinate corresponding to each parameter.
    pub world: [usize; 3],
    pub sign: [i64; 3],
}

impl CartesianAxes {
    /// Two transverse edges must follow different Cartesian axes. The axial
    /// edge may tilt as a layer tapers. Callers verify the full rectangular net.
    pub fn layer(b: &BracketBlock, axial_param: usize, axial_world: usize) -> Option<Self> {
        let d = b.degrees;
        let shape = [
            d[0].checked_add(1)?,
            d[1].checked_add(1)?,
            d[2].checked_add(1)?,
        ];
        if d.contains(&0)
            || shape[0].checked_mul(shape[1])?.checked_mul(shape[2])? != b.controls.len()
        {
            return None;
        }
        let base = b.controls[0].map(i128::from);
        let mut world = [axial_world; 3];
        let mut sign = [0; 3];
        let mut seen = [false; 3];
        for p in 0..3 {
            let mut end = [0; 3];
            end[p] = d[p];
            let h = b.controls[index(shape, end)].map(i128::from);
            if h[3] <= 0 || base[3] <= 0 {
                return None;
            }
            let delta = |j: usize| (h[j] * base[3]).cmp(&(base[j] * h[3]));
            if p != axial_param {
                let mut dirs = (0..3).filter(|&j| !delta(j).is_eq());
                world[p] = dirs.next()?;
                if dirs.next().is_some() || world[p] == axial_world {
                    return None;
                }
            }
            if seen[world[p]] {
                return None;
            }
            seen[world[p]] = true;
            sign[p] = match delta(world[p]) {
                std::cmp::Ordering::Less => -1,
                std::cmp::Ordering::Greater => 1,
                std::cmp::Ordering::Equal => return None,
            };
        }
        Some(Self { world, sign })
    }

    pub fn source_side(&self, world: usize, upper: bool) -> (usize, bool) {
        let p = self
            .world
            .iter()
            .position(|&w| w == world)
            .expect("axis permutation");
        (p, upper == (self.sign[p] > 0))
    }

    pub fn local_point(&self, h: [i64; 4]) -> Option<[i64; 4]> {
        let mut l = h;
        for (p, w) in self.world.iter().copied().enumerate() {
            l[p] = h[w].checked_mul(self.sign[p])?;
        }
        Some(l)
    }
    pub fn world_point(&self, l: [i64; 4]) -> Option<[i64; 4]> {
        let mut h = l;
        for (p, w) in self.world.iter().copied().enumerate() {
            h[w] = l[p].checked_mul(self.sign[p])?;
        }
        Some(h)
    }
}
