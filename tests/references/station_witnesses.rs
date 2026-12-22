//! Numerical source-space checks for the prospective station draw. No
//! curve, volume, pose or point-location functions from the kernel.
use super::data::{oracle::swept, Elbow, Profile};
use solidcraft_trivariate::json::Json;
use std::f64::consts::{FRAC_PI_2, PI};

type P = [f64; 3];
const EPS: f64 = 0.001; // Probe distance (mm), not a geometry acceptance tolerance.

#[derive(Clone, Copy)]
struct Ring {
    xy: [f64; 2],
    rect: [f64; 2],
    r: f64,
}
impl Ring {
    fn parse(j: &Json) -> Self {
        let at = |v: &Json, i: usize, k: usize| {
            v.items().unwrap()[i].items().unwrap()[k]
                .number::<f64>()
                .unwrap()
        };
        if let Ok(v) = j.field("vertices") {
            let (a, b) = ([0, 1].map(|k| at(v, 0, k)), [0, 1].map(|k| at(v, 2, k)));
            Self {
                xy: [0, 1].map(|k| (a[k] + b[k]) / 2.),
                rect: [0, 1].map(|k| (b[k] - a[k]) / 2.),
                r: 0.,
            }
        } else {
            let v = j.field("nurbs_entities").unwrap().items().unwrap()[0]
                .field("controls")
                .unwrap();
            let x = at(v, 2, 0) / at(v, 2, 2);
            Self {
                xy: [x, at(v, 0, 1) / at(v, 0, 2)],
                rect: [0.; 2],
                r: at(v, 0, 0) / at(v, 0, 2) - x,
            }
        }
    }
    fn mix(self, b: Self, t: f64) -> Self {
        let m = |p, q| (1. - t) * p + t * q;
        Self {
            xy: [0, 1].map(|k| m(self.xy[k], b.xy[k])),
            rect: [0, 1].map(|k| m(self.rect[k], b.rect[k])),
            r: m(self.r, b.r),
        }
    }
    fn area(self) -> f64 {
        // Green integral of the affine edge plus the prescribed circular rail.
        let [a, b] = self.rect;
        let mean = (20. * (FRAC_PI_2 - 1.) + 21. * 2_f64.ln()) / 29.;
        4. * a * b + PI * self.r * self.r + 4. * (a + b) * self.r * mean
    }
    fn rail(self, side: usize, t: f64) -> [f64; 2] {
        let q = 2. * t - 1.;
        let [x, y] = match side {
            0 => [q, -1.],
            1 => [1., q],
            2 => [-q, 1.],
            _ => [-1., -q],
        };
        let angle = (-20_f64).atan2(-21.) + side as f64 * FRAC_PI_2 + 2. * t.atan();
        [
            x * self.rect[0] + self.r * angle.cos(),
            y * self.rect[1] + self.r * angle.sin(),
        ]
    }
    fn contains(self, [x, y]: [f64; 2]) -> bool {
        let (x, y) = (x - self.xy[0], y - self.xy[1]);
        if self.r == 0. {
            return x.abs() < self.rect[0] && y.abs() < self.rect[1];
        }
        if self.rect[0] == 0. {
            return x.hypot(y) < self.r;
        }
        if x == 0. && y == 0. {
            return true;
        }
        // Mixed, centred convex rails: bracket the ray between consecutive
        // corner directions and invert its polar angle by monotone bisection.
        let cross = |[a, b]: [f64; 2]| a * y - b * x;
        for side in 0..4 {
            if cross(self.rail(side, 0.)) < 0. || cross(self.rail((side + 1) % 4, 0.)) > 0. {
                continue;
            }
            let (mut lo, mut hi) = (0., 1.);
            for _ in 0..52 {
                let m = (lo + hi) / 2.;
                if cross(self.rail(side, m)) > 0. {
                    lo = m
                } else {
                    hi = m
                }
            }
            let [a, b] = self.rail(side, lo);
            return x.hypot(y) < a.hypot(b);
        }
        false
    }
}

fn rings(j: &Json) -> Vec<Ring> {
    std::iter::once(j.field("outer").unwrap())
        .chain(j.field("operations").unwrap().items().unwrap())
        .map(Ring::parse)
        .collect()
}

pub enum Motion {
    Straight(f64),
    Turn(f64, u16),
    Blend(f64),
    Path(Profile, Vec<Elbow>),
}
use Motion::*;

pub struct Source {
    loops: Vec<(Ring, Ring)>,
    motion: Motion,
}
impl Source {
    pub fn new(a: &Json, b: &Json, motion: Motion) -> Self {
        let (a, b) = (rings(a), rings(b));
        assert_eq!(a.len(), b.len());
        Self {
            loops: a.into_iter().zip(b).collect(),
            motion,
        }
    }
    fn closed(&self) -> bool {
        matches!(self.motion, Turn(_, 4))
    }
    pub fn volumes(&self) -> Vec<f64> {
        let mut v = vec![];
        for (i, &(a, b)) in self.loops.iter().enumerate() {
            let value = match &self.motion {
                Straight(h) => a.area() * h,
                Turn(r, q) => a.area() * (r + a.xy[0]) * FRAC_PI_2 * f64::from(*q),
                Blend(h) => h * (a.area() + 4. * a.mix(b, 0.5).area() + b.area()) / 6.,
                Path(p, c) => {
                    a.area()
                        * (p.height as f64
                            + c.iter()
                                .map(|&(l, r, _, _)| l as f64 + FRAC_PI_2 * r as f64)
                                .sum::<f64>())
                }
            };
            v.push(if i == 0 { value } else { -value });
        }
        if !self.closed() {
            v = vec![v.iter().sum()]
        }
        v
    }
    pub fn contains(&self, point: P) -> bool {
        let [x, y, z] = point;
        let (xy, t) = match &self.motion {
            Straight(h) | Blend(h) => ([x, y], z / h),
            Turn(r, q) => (
                [(r + x).hypot(z) - r, y],
                z.atan2(r + x).rem_euclid(2. * PI) / (f64::from(*q) * FRAC_PI_2),
            ),
            Path(p, c) => return swept(p, c, point),
        };
        (0.0..=1.).contains(&t)
            && self
                .loops
                .iter()
                .enumerate()
                .all(|(i, &(a, b))| a.mix(b, t).contains(xy) == (i == 0))
    }
    pub fn probes(&self) -> Vec<(P, i32)> {
        let mut out = vec![];
        for (pose, t) in self.poses() {
            for (i, &(a, b)) in self.loops.iter().enumerate() {
                let ring = a.mix(b, t);
                let void = if self.closed() && i > 0 { i as i32 } else { -1 };
                let at = |[x, y]: [f64; 2]| pose.place([x, y, 0.]);
                if i > 0 {
                    out.push((at(ring.xy), void))
                }
                for side in 0..4 {
                    let d = ring.rail(side, 0.413);
                    for sign in [-1., 1.] {
                        let k = 1. + sign * EPS / d[0].hypot(d[1]);
                        let xy = [0, 1].map(|j| ring.xy[j] + k * d[j]);
                        let tag = if (sign < 0.) == (i == 0) { 0 } else { void };
                        out.push((at(xy), tag));
                    }
                }
            }
        }
        if !self.closed() {
            let (a, b) = self.loops[0];
            for (end, pose, ring) in [(-1., Pose::default(), a), (1., self.end(), b)] {
                let d = ring.rail(0, 0.413);
                let [x, y] = [0, 1].map(|k| ring.xy[k] + 0.98 * d[k]);
                out.push((pose.place([x, y, EPS * end]), -1));
                out.push((pose.place([x, y, -EPS * end]), 0));
            }
        }
        out
    }
    fn poses(&self) -> Vec<(Pose, f64)> {
        match &self.motion {
            Straight(h) | Blend(h) => [0.17, 0.47, 0.83]
                .map(|t| (Pose::default().line(t * h), t))
                .into(),
            Turn(r, q) => (0..*q)
                .map(|k| (Pose::turn(*r, (f64::from(k) + 0.43) * FRAC_PI_2), 0.))
                .collect(),
            Path(p, c) => path_poses(p, c).0.into_iter().map(|p| (p, 0.)).collect(),
        }
    }
    fn end(&self) -> Pose {
        match &self.motion {
            Straight(h) | Blend(h) => Pose::default().line(*h),
            Turn(r, q) => Pose::turn(*r, f64::from(*q) * FRAC_PI_2),
            Path(p, c) => path_poses(p, c).1,
        }
    }
}

#[derive(Clone, Copy)]
struct Pose {
    origin: P,
    axes: [P; 3],
}
impl Default for Pose {
    fn default() -> Self {
        Self {
            origin: [0.; 3],
            axes: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        }
    }
}
impl Pose {
    fn place(self, [a, b, c]: P) -> P {
        let [x, y, z] = self.axes;
        [0, 1, 2].map(|i| self.origin[i] + a * x[i] + b * y[i] + c * z[i])
    }
    fn line(self, l: f64) -> Self {
        Self {
            origin: self.place([0., 0., l]),
            ..self
        }
    }
    fn turn(r: f64, t: f64) -> Self {
        Self::default().arc(r, -1, t)
    }
    fn arc(self, r: f64, axis: i64, t: f64) -> Self {
        let i = axis.unsigned_abs() as usize - 1;
        let d = axis.signum() as f64;
        let mut axes = self.axes;
        let (s, c) = t.sin_cos();
        let (a, z) = (axes[i], axes[2]);
        axes[i] = [0, 1, 2].map(|j| c * a[j] - d * s * z[j]);
        axes[2] = [0, 1, 2].map(|j| c * z[j] + d * s * a[j]);
        let origin = [0, 1, 2].map(|j| self.origin[j] + d * r * (a[j] - axes[i][j]));
        Self { origin, axes }
    }
}
fn path_poses(p: &Profile, c: &[Elbow]) -> (Vec<Pose>, Pose) {
    let mut pose = Pose::default();
    let mut probes = vec![];
    for &(l, r, n, d) in c {
        assert_eq!(n, 1);
        probes.push(pose.line(0.47 * l as f64));
        pose = pose.line(l as f64);
        probes.push(pose.arc(r as f64, d, 0.43 * FRAC_PI_2));
        pose = pose.arc(r as f64, d, FRAC_PI_2);
    }
    probes.push(pose.line(0.47 * p.height as f64));
    (probes, pose.line(p.height as f64))
}
