//! Exact round support of a regular single-span face. The rational
//! trim curves and oriented loops stay in the shared edge table.
use super::{cartesian, coord, number, Writer};
use crate::{
    boundary_shell::ShellFace,
    exact::{
        bezier::Q,
        frame::{difference, normal_center, Point3},
        polynomial::rational_sqrt,
        tensor_jacobian::unit_sphere_identity,
        vector::{cross3_q, dot3_q},
    },
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};

mod cone;

struct Round {
    taper: Option<(Point3, Q)>,
    center: Point3,
    radius: Q,
    reference: Point3,
    agrees: bool,
}

fn point(h: [i128; 4]) -> Point3 {
    std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()))
}

fn supported_net(face: &ShellFace<i128>) -> bool {
    let [u, v] = face.degrees;
    u.min(v) > 0
        && u.max(v) >= 2
        && face.knots.is_none()
        && u.max(v) <= crate::exact::spline::MAX_DEGREE
        && face.controls.len() == (u + 1) * (v + 1)
        && face.controls.iter().all(|h| h[3] > 0)
}

fn support(face: &ShellFace<i128>) -> Option<Round> {
    let [u, v] = face.degrees;
    if u.min(v) < 2 || !supported_net(face) {
        return None;
    }
    let point = |i: usize| point(face.controls[i]);
    let p = point(0);
    let far = point(face.controls.len() - 1);
    let n = cross3_q(&difference(&point(v + 1), &p), &difference(&point(1), &p));
    // The centre must lie both on the normal line through p and on
    // the perpendicular bisector of the chord joining opposite corners.
    let chord = difference(&far, &p);
    let (center, agrees) = normal_center(&p, &n, &chord)?;
    let radial = difference(&p, &center);
    let r2 = dot3_q(&radial, &radial);
    let extent = difference(&far, &center);
    let reference = std::array::from_fn(|i| &radial[i] + &extent[i]);
    let radius = rational_sqrt(&r2)?;
    let sphere = Round {
        taper: None,
        center,
        radius,
        reference,
        agrees,
    };
    sphere.proves(face).then_some(sphere)
}

impl Round {
    fn proves(&self, face: &ShellFace<i128>) -> bool {
        // Scale all four components once. Individually normalising poles
        // changes the surface. The projected control hull must lie ahead
        // of a plane at half the radius. This excludes both chart poles
        // and the branch cut even after the STEP frame is rounded.
        let scale = self
            .center
            .iter()
            .chain([&self.radius])
            .chain(&self.reference)
            .chain(
                self.taper
                    .iter()
                    .flat_map(|(axis, slope)| axis.iter().chain([slope])),
            )
            .fold(BigInt::one(), |s, q| s.lcm(q.denom()));
        let z = |v: &Q| v.numer() * (&scale / v.denom());
        let c = self.center.each_ref().map(z);
        let r = z(&self.radius);
        let direction = self.reference.each_ref().map(z);
        let len2: BigInt = direction.iter().map(|t| t * t).sum();
        let taper = self
            .taper
            .as_ref()
            .map(|(a, s)| (a.each_ref().map(z), z(s), &scale * &scale));
        let mut net = Vec::with_capacity(face.controls.len());
        for h in &face.controls {
            let mut q: [BigInt; 4] = std::array::from_fn(|i| {
                if i == 3 {
                    &r * h[3]
                } else {
                    &scale * h[i] - &c[i] * h[3]
                }
            });
            if let Some((axis, slope, s2)) = &taper {
                // In the cone frame replace the point by its orthogonal
                // projection and R by R + height * tan(alpha). One scale
                // cubed applies to the whole homogeneous net.
                let height: BigInt = (0..3).map(|i| &q[i] * &axis[i]).sum();
                for i in 0..3 {
                    q[i] = &q[i] * s2 - &height * &axis[i];
                }
                q[3] = &q[3] * s2 + height * slope;
                if !q[3].is_positive() {
                    return false;
                }
            }
            let projection: BigInt = (0..3).map(|i| &direction[i] * &q[i]).sum();
            if !projection.is_positive() || (&projection * &projection) << 2 < &len2 * &q[3] * &q[3]
            {
                return false;
            }
            net.push(q);
        }
        let [u, v] = face.degrees;
        unit_sphere_identity([u, v, 0], &net).unwrap_or(false)
    }

    fn emit(&self, w: &mut Writer) -> Option<usize> {
        let dir = &self.reference;
        // A nonparallel vector defines the polar axis, perpendicular to dir.
        let k = (0..3).min_by_key(|&i| dir[i].abs())?;
        let mut base = std::array::from_fn(|_| Q::zero());
        base[k] = Q::one();
        let (normal, angle) = if let Some((axis, slope)) = &self.taper {
            let angle = slope.to_f64()?.atan();
            if !(angle > 0. && angle < std::f64::consts::FRAC_PI_2) {
                return None;
            }
            (axis.clone(), Some(angle))
        } else {
            (cross3_q(&base, dir), None)
        };
        let xyz = |v: &Point3| -> Option<[f64; 3]> {
            let p = [v[0].to_f64()?, v[1].to_f64()?, v[2].to_f64()?];
            p.iter().all(|x| x.is_finite()).then_some(p)
        };
        let direction = |v: &Point3| {
            let p = xyz(v)?;
            let length = p[0].hypot(p[1]).hypot(p[2]);
            (length > 0. && length.is_finite()).then(|| coord(p.map(|x| x / length)))
        };
        let axis = direction(&normal)?;
        let radial = direction(dir)?;
        let r = self.radius.to_f64()?;
        if !r.is_finite() || r <= 0. {
            return None;
        }
        let origin = cartesian(w, xyz(&self.center)?);
        let z = w.entity(format!("DIRECTION('',{axis})"));
        let x = w.entity(format!("DIRECTION('',{radial})"));
        let frame = w.entity(format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"));
        if let Some(a) = angle {
            return Some(w.entity(format!(
                "CONICAL_SURFACE('',#{frame},{},{})",
                number(r),
                number(a)
            )));
        }
        Some(w.entity(format!("SPHERICAL_SURFACE('',#{frame},{})", number(r))))
    }
}

pub(super) fn write(w: &mut Writer, face: &ShellFace<i128>) -> Result<(usize, bool), &'static str> {
    if let Some(s) = support(face).or_else(|| cone::support(face)) {
        if let Some(id) = s.emit(w) {
            return Ok((id, s.agrees));
        }
    }
    super::spline_surface(w, face).map(|id| (id, true))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Inverse stereographic mapping of the square [-1/n, 1/n]^2.
    // The Bernstein coefficients of n²u² and n²v² are (1,-1,1).
    fn square(n: i128, c: [i128; 3], r: i128, shift: usize, transpose: bool) -> ShellFace<i128> {
        let mut controls = vec![];
        for i in -1..=1 {
            for j in -1..=1 {
                let (u, v) = if transpose { (j, i) } else { (i, j) };
                let e = 2 * (u * u + v * v - 1);
                let mut h = [2 * n * u, 2 * n * v, n * n - e, n * n + e];
                h[..3].rotate_left(shift);
                for k in 0..3 {
                    h[k] = h[k] * r + c[k] * h[3];
                }
                controls.push(h);
            }
        }
        ShellFace {
            feature: String::new(),
            block: String::new(),
            side: String::new(),
            degrees: [2; 2],
            controls,
            loop_edges: vec![],
            loop_sides: vec![],
            same_sense: true,
            knots: None,
        }
    }

    #[test]
    fn exact_spheres_preserve_both_patch_orientations() {
        let mut seed = 0x5ca1ed_u32;
        for i in 0..50 {
            let mut draw = || {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                i128::from(seed)
            };
            let c = std::array::from_fn(|_| draw() % 421 - 210);
            let r = 1 + draw() % 43;
            let reverse = i % 2 == 1;
            let mut face = square(4 + draw() % 13, c, r, i % 3, reverse);
            let s = support(&face).unwrap();
            assert_eq!(s.center, c.map(|x| Q::from_integer(x.into())));
            assert_eq!(s.radius, Q::from_integer(r.into()));
            assert_eq!(s.agrees, !reverse);
            // Same corners, boundary, normal and candidate centre. A change
            // confined to the interior invalidates the polynomial identity.
            face.controls[4][i % 3] += 1;
            assert!(support(&face).is_none());
        }
    }

    #[test]
    fn unresolved_axes_weights_and_poles_keep_the_original_spline() {
        assert!(support(&square(1, [0; 3], 2, 0, false)).is_none());
        let mut f = square(6, [3, 0, -1], 1, 2, true);
        f.controls[1] = f.controls[0];
        assert!(support(&f).is_none());
        let mut f = square(6, [3, 0, -1], 1, 2, true);
        f.controls[4][3] = 0;
        assert!(support(&f).is_none());
    }
}
