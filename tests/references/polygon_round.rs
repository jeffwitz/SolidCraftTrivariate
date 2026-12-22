//! Boundary-only reference for convex polygon -> circle generators. Does not
//! inspect production charts, their controls, quadrangulation or interfaces.
use super::P;
use std::f64::consts::PI;

fn angle([x, y]: [f64; 2], edges: usize) -> f64 {
    // Reference clock by quadrant and slope, with no rational map arithmetic.
    let (a, b, base) = match (x >= 0., y >= 0.) {
        (true, true) => (x, y, 0.),
        (false, true) => (y, -x, PI / 2.),
        (false, false) => (-x, -y, PI),
        (true, false) => (-y, x, 3. * PI / 2.),
    };
    let grid = (2 * edges.next_power_of_two()) as f64;
    let slope = if a >= b {
        2. * b / (4. * a + b)
    } else {
        2. * b / (3. * a + 2. * b)
    };
    base + 2. * ((slope * grid).round() / grid).atan()
}
// Integrate (1-t)P+tC around the contour by Green's theorem, then
// integrate the three quadratic terms in t exactly. The mixed integral
// is integral(C cross dP); its two components use atan and log.
pub(super) fn analytic(v: &[P], r: f64, h: f64) -> f64 {
    let sum: P = std::array::from_fn(|i| v.iter().map(|p| p[i]).sum());
    let ray = |p: P| {
        angle(
            std::array::from_fn(|i| (p[i] * v.len() as i64 - sum[i]) as f64),
            v.len(),
        )
    };
    let (mut ap, mut mixed) = (0., 0.);
    for (&a, &b) in v.iter().zip(v.iter().cycle().skip(1)) {
        ap += (a[0] * b[1] - a[1] * b[0]) as f64 / 2.;
        let phi = ray(a);
        let half = (ray(b) - phi).rem_euclid(2. * PI) / 2.;
        let s = half.tan();
        let (x, y) = (2. * half / s - 1., s.powi(2).ln_1p() / s);
        let (sn, cs) = phi.sin_cos();
        mixed += r
            * ((cs * x - sn * y) * (b[1] - a[1]) as f64 - (sn * x + cs * y) * (b[0] - a[0]) as f64);
    }
    h * ((ap + PI * r * r) / 3. + mixed / 6.)
}

// At fixed height cast a ray from the interpolated centre. Locate the
// bracketing pair of generators then bisect on the line/arc correspondence,
// not on a NURBS map. This is a numerical falsifier, not the winding proof.
pub(super) fn classifier(v: &[P], r: f64, h: f64) -> impl Fn([f64; 3]) -> bool {
    let n = v.len();
    let sum: P = std::array::from_fn(|i| v.iter().map(|p| p[i]).sum());
    let centre = sum.map(|x| x as f64 / n as f64);
    let ends = v
        .iter()
        .map(|p| {
            let d = std::array::from_fn(|k| (p[k] * n as i64 - sum[k]) as f64);
            let phi = angle(d, n);
            (d.map(|x| x / n as f64), phi, [r * phi.cos(), r * phi.sin()])
        })
        .collect::<Vec<_>>();
    move |[x, y, z]| {
        let t = z / h;
        let dx = x - (1. - t) * centre[0];
        let dy = y - (1. - t) * centre[1];
        let cross = |[u, v]: [f64; 2]| dx * v - dy * u;
        let corner = |i: usize| std::array::from_fn(|k| (1. - t) * ends[i].0[k] + t * ends[i].2[k]);
        if !(0. ..=1.).contains(&t) {
            return false;
        }
        if dx == 0. && dy == 0. {
            return true;
        }
        for i in 0..n {
            let j = (i + 1) % n;
            if cross(corner(i)) > 0. || cross(corner(j)) < 0. {
                continue;
            }
            let (a, phi, _) = ends[i];
            let (b, beta, _) = ends[j];
            let speed = ((beta - phi).rem_euclid(2. * PI) / 2.).tan();
            let at = |s: f64| {
                let (sn, cs) = (phi + 2. * (speed * s).atan()).sin_cos();
                std::array::from_fn(|k| (1. - t) * (a[k] + s * (b[k] - a[k])) + t * r * [cs, sn][k])
            };
            let (mut lo, mut hi) = (0., 1.);
            for _ in 0..40 {
                let m = (lo + hi) / 2.;
                if cross(at(m)) < 0. {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let [u, w] = at((lo + hi) / 2.);
            return dx * dx + dy * dy <= u * u + w * w;
        }
        false
    }
}
