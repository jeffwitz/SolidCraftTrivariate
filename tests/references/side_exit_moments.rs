//! Independent moment check. Integrate the *source* perimeter by Green's
//! theorem, and the *stored* three-dimensional map by tensor quadrature.
//! Neither numerical integral replaces the constructor's closed-cell proof.
use super::source::*;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{bracket::BracketBlock, nurbs_body::NurbsBody};

// Gauss-Legendre on [0,1], symmetric pairs from the positive half on [-1,1].
fn rule() -> impl Iterator<Item = (f64, f64)> {
    [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.4580167776572274, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657673),
        (0.755404408355003, 0.12462897125553387),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.06225352393864789),
        (0.9894009349916499, 0.027152459411754096),
    ]
    .into_iter()
    .flat_map(|(x, w)| [(0.5 - 0.5 * x, 0.5 * w), (0.5 + 0.5 * x, 0.5 * w)])
}

// Reference basis and its derivative, no spline library calls.
fn basis(n: usize, t: f64) -> Vec<[f64; 2]> {
    let mut b = (1. - t).powi(n as i32);
    (0..=n)
        .map(|i| {
            let db = b * (i as f64 / t - (n - i) as f64 / (1. - t));
            let pair = [b, db];
            b *= t / (1. - t) * (n - i) as f64 / (i + 1) as f64;
            pair
        })
        .collect()
}

/// Green's theorem in the sketch plane. A column has depth s*l, with
/// l = min(x,H/s), and midpoint (x-l/2,y,s*l/2). Integrate its moments
/// in x *before* walking the contour. No intersection parameters or mesh
/// information are used. Composite panels resolve the change in curvature.
pub fn source_moments(part: &Sketch, p: Placement) -> [f64; 4] {
    let mut m = [0.; 4];
    let s = part.slope.to_f64().unwrap();
    let panels = if part
        .arcs
        .iter()
        .flat_map(|a| &a.controls)
        .all(|[x, _, w]| s * (*x as f64) < 60. * (*w as f64))
    {
        1
    } else {
        128
    };
    for curve in &part.arcs {
        for (t, w) in (0..panels).flat_map(|i| {
            rule().map(move |(t, w)| ((i as f64 + t) / panels as f64, w / panels as f64))
        }) {
            let mut h = [0.; 3];
            let mut d = [0.; 3];
            for (c, [b, db]) in curve.controls.iter().zip(basis(curve.degree, t)) {
                for k in 0..3 {
                    h[k] += b * c[k] as f64;
                    d[k] += db * c[k] as f64;
                }
            }
            let x = h[0] / h[2];
            let y = h[1] / h[2];
            let dy = w * (d[1] - y * d[2]) / h[2];
            let l = x.min(60. / s);
            let v = s * l * (x - l / 2.);
            for (value, f) in m.iter_mut().zip([
                v,
                s * l * (l * l / 6. + x * (x - l) / 2.),
                y * v,
                s * s * l * l * (x - 2. * l / 3.) / 2.,
            ]) {
                *value += dy * f;
            }
        }
    }
    let [v, x, y, z] = m.map(|v| v * m[0].signum());
    let stock = 60_f64.powi(3);
    let volume = stock - v;
    let c = [x, y, z].map(|v| (stock * 30. - v) / volume);
    let mut out = [volume * (p.scale as f64).powi(3), 0., 0., 0.];
    for i in 0..3 {
        out[1 + i] = p.o[i] as f64
            + c.iter()
                .zip(p.axes)
                .map(|(x, a)| x * (p.scale * a[i]) as f64 / p.divisor as f64)
                .sum::<f64>();
    }
    out
}

fn jacobian(c: &BracketBlock, u: f64, middle: &[[f64; 2]], w: f64) -> [f64; 4] {
    let mut a = [[0.; 4]; 4];
    let mut controls = c.controls.iter();
    for (x, dx) in [(1. - u, -1.), (u, 1.)] {
        for &[y, dy] in middle {
            for (z, dz) in [(1. - w, -1.), (w, 1.)] {
                let c = controls.next().unwrap();
                for (r, b) in a
                    .iter_mut()
                    .zip([x * y * z, dx * y * z, x * dy * z, x * y * dz])
                {
                    for i in 0..4 {
                        r[i] += b * c[i] as f64;
                    }
                }
            }
        }
    }
    assert!(controls.next().is_none());
    let point = a[0].map(|v| v / a[0][3]);
    let [_, x, y, z] =
        a.map(|row| std::array::from_fn::<_, 3, _>(|i| (row[i] - point[i] * row[3]) / a[0][3]));
    let det = x[0] * (y[1] * z[2] - y[2] * z[1])
        + x[1] * (y[2] * z[0] - y[0] * z[2])
        + x[2] * (y[0] * z[1] - y[1] * z[0]);
    assert!(det > 0.);
    [det, det * point[0], det * point[1], det * point[2]]
}

pub fn check_moments(got: [f64; 4], reference: [f64; 4]) {
    for (a, b) in got.into_iter().zip(reference) {
        assert!((a - b).abs() <= 1e-9 * b.abs().max(1.), "{a} vs {b}");
    }
}

pub fn check_body(body: &NurbsBody, reference: [f64; 4]) {
    check_moments(body_moments(body), reference);
}

pub fn body_moments(body: &NurbsBody) -> [f64; 4] {
    let mut moments = [0.; 4];
    let h = 0.5 / 3_f64.sqrt();
    for parent in &body.parents {
        for view in parent.extract_bezier().unwrap() {
            let [a, n, b] = view.block.degrees;
            assert_eq!([a, b], [1, 1]);
            for (t, weight) in rule() {
                let middle = basis(n, t);
                for u in [0.5 - h, 0.5 + h] {
                    for w in [0.5 - h, 0.5 + h] {
                        let v = jacobian(&view.block, u, &middle, w);
                        for k in 0..4 {
                            moments[k] += weight * 0.25 * v[k];
                        }
                    }
                }
            }
        }
    }
    let [v, x, y, z] = moments;
    [v, x / v, y / v, z / v]
}

#[allow(dead_code)]
/// At matched sketch parameters y is unchanged and |dx| <= error. A
/// horizontal slice moves by at most error per boundary crossing. An arc
/// of degree p has at most p crossings for almost every y. Integrate the
/// symmetric difference in the sketch, then use the maximum column depth.
pub fn check_approximation(part: &Sketch, p: Placement, b: &NurbsBody, error: f64) {
    let [v, x, y, z] = source_moments(part, p);
    let [actual, a, c, d] = body_moments(b);
    let scale = p.scale as f64;
    let variation: f64 = part
        .arcs
        .iter()
        .map(|curve| {
            let ys = curve.controls.iter().map(|[_, y, w]| *y as f64 / *w as f64);
            let (lo, hi) = ys.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), y| {
                (a.min(y), b.max(y))
            });
            curve.degree as f64 * (hi - lo)
        })
        .sum();
    let side = 60. * scale;
    let dv = error * variation * scale * side;
    let dc = side * 3_f64.sqrt() * dv / v.min(actual);
    assert!((actual - v).abs() <= dv + 1e-9 * v, "{actual} vs {v}, {dv}");
    for (u, r) in [(a, x), (c, y), (d, z)] {
        assert!(
            (u - r).abs() <= dc + 1e-9 * r.abs().max(1.),
            "{u} vs {r}, {dc}"
        );
    }
}

#[allow(dead_code)]
/// Integrate over polar triangles from the ideal vertex preimage. The
/// active depth along each radius is affine with the same intercept H.
/// Only sample original Bézier curves, never use builder cuts or clocks.
pub fn vertex_moments(
    part: &Sketch,
    p: Placement,
    size: [i64; 3],
    direction: [i64; 3],
) -> [f64; 4] {
    let [dx, dy, dz] = direction.map(|k| k as f64);
    let [a, b] = [dx / dz, dy / dz];
    let [width, length, h] = size.map(|n| n as f64);
    let target = |d: f64, l: f64| if d > 0. { l } else { 0. };
    let [cx, cy] = [target(a, width) - h * a, target(b, length) - h * b];
    let mut m = [0.; 4];
    let panels = 1024;
    for curve in &part.arcs {
        for (t, w) in (0..panels).flat_map(|i| {
            rule().map(move |(u, w)| ((i as f64 + u) / panels as f64, w / panels as f64))
        }) {
            let mut v = [0.; 3];
            let mut d = [0.; 3];
            for (c, [b, db]) in curve.controls.iter().zip(basis(curve.degree, t)) {
                for k in 0..3 {
                    v[k] += b * c[k] as f64;
                    d[k] += db * c[k] as f64;
                }
            }
            let x = v[0] / v[2];
            let y = v[1] / v[2];
            let r = x - cx;
            let s = y - cy;
            let jac = w * (r * (d[1] - y * d[2]) - s * (d[0] - x * d[2])) / v[2];
            let slope = ((target(a, width) - x) / a)
                .min((target(b, length) - y) / b)
                .min(h)
                - h;
            let l = h / 2. + slope / 3.;
            let k = h / 3. + slope / 4.;
            let z = h * h / 4. + h * slope / 3. + slope * slope / 8.;
            for (value, f) in
                m.iter_mut()
                    .zip([l, cx * l + r * k + a * z, cy * l + s * k + b * z, z])
            {
                *value += jac * f;
            }
        }
    }
    stock_minus(m, p, size)
}

/// Independent first moments by Green's theorem. Integrate the depth
/// with respect to x starting at the downstream x wall. A column with
/// x travel time s has height min(s, ty, H); the three primitives below
/// integrate height, s*height, and half its square. Neither intersections
/// with the sketch nor the planned face set enter this reference.
#[allow(dead_code)]
pub fn diagram_moments(
    part: &Sketch,
    p: Placement,
    size: [i64; 3],
    direction: [i64; 3],
) -> [f64; 4] {
    let [dx, dy, dz] = direction.map(|v| v as f64);
    let (a, b) = (dx / dz, dy / dz);
    let [w, l, h] = size.map(|n| n as f64);
    let u = if a > 0. { w } else { 0. };
    let v = if b > 0. { l } else { 0. };
    let mut m = [0.; 4];
    let panels = 1024;
    for curve in &part.arcs {
        for (t, weight) in (0..panels).flat_map(|i| {
            rule().map(move |(t, w)| ((i as f64 + t) / panels as f64, w / panels as f64))
        }) {
            let mut c = [0.; 3];
            let mut d = [0.; 3];
            for (p, [f, g]) in curve.controls.iter().zip(basis(curve.degree, t)) {
                for i in 0..3 {
                    c[i] += p[i] as f64 * f;
                    d[i] += p[i] as f64 * g;
                }
            }
            let x = c[0] / c[2];
            let y = c[1] / c[2];
            let dy = weight * (d[1] - y * d[2]) / c[2];
            let r = (u - x) / a;
            let cut = r.min((v - y) / b).min(h);
            let area = cut * (r - cut / 2.);
            let first = cut * (r * r / 2. - cut * cut / 6.);
            let depth = cut * cut * (r / 2. - cut / 3.);
            for (s, value) in m.iter_mut().zip([
                area,
                u * area + a * (depth - first),
                y * area + b * depth,
                depth,
            ]) {
                *s -= a * dy * value;
            }
        }
    }
    stock_minus(m, p, size)
}

fn stock_minus(m: [f64; 4], p: Placement, size: [i64; 3]) -> [f64; 4] {
    let [width, length, h] = size.map(|n| n as f64);
    let [v, x, y, z] = m.map(|x| x * m[0].signum());
    let stock = width * length * h;
    let volume = stock - v;
    let centroid = [
        width * stock / 2. - x,
        length * stock / 2. - y,
        h * stock / 2. - z,
    ]
    .map(|u| u / volume);
    let mut out = [volume * (p.scale as f64).powi(3), 0., 0., 0.];
    for i in 0..3 {
        out[1 + i] = p.o[i] as f64
            + centroid
                .iter()
                .zip(p.axes)
                .map(|(x, a)| x * (p.scale * a[i]) as f64 / p.divisor as f64)
                .sum::<f64>();
    }
    out
}
