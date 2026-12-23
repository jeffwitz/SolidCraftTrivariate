//! Independent numerical falsifiers, not regularity certificates.
use super::*;
use solidcraft_trivariate::nurbs_body::NurbsBody;
use std::f64::consts::PI;
fn polygon(j: &Json) -> Vec<[f64; 2]> {
    j.field("vertices")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|p| std::array::from_fn(|k| p.items().unwrap()[k].number().unwrap()))
        .collect()
}
fn radius(j: &Json) -> [f64; 3] {
    let p = j.field("nurbs_entities").unwrap().items().unwrap()[0]
        .field("controls")
        .unwrap()
        .items()
        .unwrap();
    let x = |i: usize, d: usize| {
        p[i].items().unwrap()[d].number::<f64>().unwrap()
            / p[i].items().unwrap()[2].number::<f64>().unwrap()
    };
    [x(2, 0), x(0, 1), x(0, 0) - x(2, 0)]
}
fn loop_area(j: &Json) -> f64 {
    if j.field("vertices").is_err() {
        return PI * radius(j)[2].powi(2);
    }
    let v = polygon(j);
    v.iter()
        .zip(v.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
        .abs()
        / 2.
}
pub fn area(j: &Json) -> f64 {
    loop_area(j.field("outer").unwrap())
        - j.field("operations")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(loop_area)
            .sum::<f64>()
}
fn inside(j: &Json, [x, y]: [f64; 2]) -> bool {
    if j.field("vertices").is_err() {
        let [a, b, r] = radius(j);
        return (x - a).hypot(y - b) < r;
    }
    let v = polygon(j);
    v.iter()
        .zip(v.iter().cycle().skip(1))
        .filter(|(a, b)| {
            (a[1] > y) != (b[1] > y) && x < a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1])
        })
        .count()
        % 2
        == 1
}
pub fn material(j: &Json, p: [f64; 2]) -> bool {
    inside(j.field("outer").unwrap(), p)
        && !j
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .any(|q| inside(q, p))
}
// Twelve point Gauss rule on [0,1].
fn rule() -> Vec<(f64, f64)> {
    [
        (0.125233408511469, 0.249147045813403),
        (0.36783149899818, 0.233492536538355),
        (0.587317954286617, 0.203167426723066),
        (0.769902674194305, 0.160078328543346),
        (0.904117256370475, 0.106939325995318),
        (0.981560634246719, 0.047175336386512),
    ]
    .into_iter()
    .flat_map(|(x, w)| [((1. - x) / 2., w / 2.), ((1. + x) / 2., w / 2.)])
    .collect()
}
fn basis(d: usize, t: f64) -> Vec<(f64, f64)> {
    let mut c = 1.;
    (0..=d)
        .map(|i| {
            let v = c * t.powi(i as i32) * (1. - t).powi((d - i) as i32);
            c *= (d - i) as f64 / (i + 1) as f64;
            (v, v * (i as f64 / t - (d - i) as f64 / (1. - t)))
        })
        .collect()
}
pub fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 2e-7 * b.abs().max(1.)
}
pub fn integrate(body: &NurbsBody, section: Option<&Json>) -> Result<[f64; 4], String> {
    checked_moments(body, section.is_some(), |[x, y, _]| {
        section.is_none_or(|j| material(j, [x, y]))
    })
}
pub fn checked_moments(
    body: &NurbsBody,
    prism: bool,
    contains: impl Fn([f64; 3]) -> bool,
) -> Result<[f64; 4], String> {
    let mut m = [0.; 4];
    for p in &body.parents {
        for e in p.extract_bezier().map_err(|_| "extraction")? {
            let d = e.block.degrees;
            let grid = d.map(|n| {
                rule()
                    .into_iter()
                    .map(|(x, w)| (basis(n, x), w))
                    .collect::<Vec<_>>()
            });
            let line = vec![(basis(1, 0.5), 1.)];
            let z = if prism && d[2] == 1 { &line } else { &grid[2] };
            for (a, u) in &grid[0] {
                for (b, v) in &grid[1] {
                    for (c, w) in z {
                        let mut h = [[0.; 4]; 4];
                        let mut controls = e.block.controls.iter();
                        for &(x, dx) in a {
                            for &(y, dy) in b {
                                for &(t, dt) in c {
                                    let q = controls.next().unwrap();
                                    for (row, s) in h.iter_mut().zip([
                                        x * y * t,
                                        dx * y * t,
                                        x * dy * t,
                                        x * y * dt,
                                    ]) {
                                        for k in 0..4 {
                                            row[k] += s * q[k] as f64;
                                        }
                                    }
                                }
                            }
                        }
                        let p = h[0].map(|x| x / h[0][3]);
                        if !contains([p[0], p[1], p[2]]) {
                            return Err("outside source".into());
                        }
                        let [a, b, c] = [1, 2, 3]
                            .map(|i| [0, 1, 2].map(|k| (h[i][k] - p[k] * h[i][3]) / h[0][3]));
                        let det = a[0] * (b[1] * c[2] - b[2] * c[1])
                            + a[1] * (b[2] * c[0] - b[0] * c[2])
                            + a[2] * (b[0] * c[1] - b[1] * c[0]);
                        if !(det > 0.) {
                            return Err("nonpositive determinant".into());
                        }
                        for k in 0..4 {
                            m[k] += p[k] * det * u * v * w;
                        }
                    }
                }
            }
        }
    }
    let volume = m[3];
    Ok([volume, m[0] / volume, m[1] / volume, m[2] / volume])
}
pub fn guldin(p: &Profile, chain: &[Elbow]) -> f64 {
    p.area()
        * (p.height as f64
            + chain
                .iter()
                .map(|&(l, r, n, _)| l as f64 + PI * 0.5 * (n * r) as f64)
                .sum::<f64>())
}
pub fn revolution(p: &Profile) -> f64 {
    p.area() * p.offset as f64 * PI * 0.5 * p.quarters as f64
}
pub fn compare(a: [f64; 4], b: [f64; 4]) -> bool {
    a.into_iter().zip(b).all(|(x, y)| close(x, y))
}
// Two tests in one process can have independent readers in flight. Keep
// each input intact, including after a failure, even in a reused directory.
pub fn stage_step(dir: &std::path::Path, step: &str) -> std::io::Result<std::path::PathBuf> {
    use std::{
        io::{ErrorKind, Write},
        sync::atomic::{AtomicUsize, Ordering},
    };
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    loop {
        let sequence = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = dir.join(format!("check-{}-{sequence}.step", std::process::id()));
        match std::fs::File::create_new(&path) {
            Ok(mut file) => {
                file.write_all(step.as_bytes())?;
                return Ok(path);
            }
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
}
pub fn readback(step: &str) -> Result<[f64; 4], String> {
    let dir = std::env::var("STATION_OUT").map_err(|_| "need STATION_OUT")?;
    let file = stage_step(dir.as_ref(), step).map_err(|e| e.to_string())?;
    let out = std::process::Command::new(std::env::var("STATION_OCCT").map_err(|_| "need OCCT")?)
        .arg(file)
        .output()
        .map_err(|e| e.to_string())?;
    if !out.status.success() {
        return Err(format!("OCCT {:?}", out.status.code()));
    }
    String::from_utf8_lossy(&out.stdout)
        .lines()
        .last()
        .unwrap_or("")
        .split_whitespace()
        .map(|x| x.parse::<f64>().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "STEP measures".into())
}
// Inverse geometry in physical coordinates only, no production maps or topology.
fn cross_section(p: &Profile, x: f64, y: f64) -> bool {
    let r = p.hole as f64;
    x.abs() < p.a as f64
        && y.abs() < p.b as f64
        && (p.hole == 0
            || if p.round {
                x.hypot(y) > r
            } else {
                x.abs().max(y.abs()) > r
            })
}
pub fn turned(p: &Profile, [x, y, z]: [f64; 3]) -> bool {
    let dx = x + p.offset as f64;
    z.atan2(dx).rem_euclid(2. * PI) <= p.quarters as f64 * PI / 2.
        && cross_section(p, dx.hypot(z) - p.offset as f64, y)
}
pub fn swept(p: &Profile, chain: &[Elbow], point: [f64; 3]) -> bool {
    // Successively undo the axis-aligned incoming leg and local quarter-circle.
    let mut q = point;
    for &(length, radius, n, axis) in chain {
        assert_eq!(n, 1);
        if q[2] >= 0. && q[2] <= length as f64 && cross_section(p, q[0], q[1]) {
            return true;
        }
        q[2] -= length as f64;
        let i = axis.unsigned_abs() as usize - 1;
        let sign = axis.signum() as f64;
        let r = radius as f64;
        let along = r - sign * q[i];
        if along >= 0. && q[2] >= 0. {
            let mut a = q;
            a[i] = sign * (r - along.hypot(q[2]));
            if cross_section(p, a[0], a[1]) {
                return true;
            }
        }
        q[i] = sign * (r - q[2]);
        q[2] = -along;
    }
    (0.0..=p.height as f64).contains(&q[2]) && cross_section(p, q[0], q[1])
}
pub fn moving_slots(a: &Json, b: &Json, t: f64, [x, y]: [f64; 2]) -> bool {
    let mix = |a: f64, b: f64| a + (b - a) * t;
    let outside = |a: &Json, b: &Json| {
        if a.field("vertices").is_err() {
            let [u, v, r] = radius(a);
            let [f, g, s] = radius(b);
            return (x - mix(u, f)).hypot(y - mix(v, g)) >= mix(r, s);
        }
        let (a, b) = (polygon(a), polygon(b));
        x <= mix(a[0][0], b[0][0])
            || x >= mix(a[2][0], b[2][0])
            || y <= mix(a[0][1], b[0][1])
            || y >= mix(a[2][1], b[2][1])
    };
    !outside(a.field("outer").unwrap(), b.field("outer").unwrap())
        && a.field("operations")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .zip(b.field("operations").unwrap().items().unwrap())
            .all(|(a, b)| outside(a, b))
}
