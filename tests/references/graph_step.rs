//! Independent exchange oracle: integrate the four moments of each tool
//! and its intersections from the original profile equations, not the atlas.
use super::{named, parse, reference::*, sketch::*, NativeFeature};
use std::{fs, path::Path, process::Command};

fn bounds(b: Bends, well: Option<usize>, rect: Rect, x: f64) -> [f64; 2] {
    let [a, u, c, d] = rect.map(|r| r as f64);
    let t = (x - a) / (u - a);
    let z = t * (1. - t);
    let offset = |hi| {
        let (h, m) = b.shape(well, hi);
        h as f64 * z / (1. + m as f64 * z)
    };
    [c + offset(false), d + offset(true)]
}

fn integrate(
    m: &mut [f64; 4],
    sign: f64,
    left: i64,
    right: i64,
    section: impl Fn(f64) -> [[f64; 2]; 2],
) {
    // Composite Simpson, split at actual cutter limits. Independent numerical
    // comparison of the exchange file, not the geometric certificate.
    let n = 4096;
    let dx = (right - left) as f64 / n as f64;
    for i in 0..=n {
        let x = left as f64 + i as f64 * dx;
        let [[a, b], [c, d]] = section(x);
        let weight = if i == 0 || i == n {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        let mass = sign * weight * dx * (b - a) * (d - c) / 3.;
        for (sum, t) in m.iter_mut().zip([1., x, (a + b) / 2., (c + d) / 2.]) {
            *sum += mass * t;
        }
    }
}

fn moments(part: &Part, b: Bends, p: Placement) -> [f64; 4] {
    let [width, length, height] = part.size;
    let [left, right, _, _] = part.side;
    let depth = part.depth as f64;
    let mut m = [0.; 4];
    integrate(&mut m, 1., 0, width, |_| {
        [[0., length as f64], [0., height as f64]]
    });
    let slot = |x| bounds(b, None, part.side, x);
    integrate(&mut m, -1., left, right, |x| [[0., depth], slot(x)]);
    for (i, &r) in part.wells.iter().enumerate() {
        let well = |x| bounds(b, Some(i), r, x);
        integrate(&mut m, -1., r[0], r[1], |x| [well(x), [0., height as f64]]);
        integrate(&mut m, 1., left.max(r[0]), right.min(r[1]), |x| {
            let [a, u] = well(x);
            [[a, u.min(depth)], slot(x)]
        });
    }
    let [mass, x, y, z] = m;
    let [a, u, d] = p.frame.map(|v| v as f64);
    let s = p.scale as f64 / mass;
    [
        mass * (p.scale as f64).powi(3),
        p.origin[0] as f64 + s * (a * x - u * y) / d,
        p.origin[1] as f64 + s * (u * x + a * y) / d,
        s * z,
    ]
}

fn check(dir: &Path, label: &str, part: &Part, p: Placement, f: NativeFeature) {
    let (text, digest) = f.revision();
    let saved = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
    assert_eq!(saved.revision().1, digest);
    let (step, _) = saved.step_and_pick_resolver().unwrap();
    let path = dir.join(format!("{label}.step"));
    fs::write(&path, step).unwrap();
    fs::write(dir.join(format!("{label}.json")), text).unwrap();
    let output = Command::new(std::env::var_os("SCT_SWEEP_OCCT").unwrap())
        .arg(path)
        .output()
        .unwrap();
    assert!(output.status.success(), "{label}: {output:?}");
    let raw = String::from_utf8(output.stdout).unwrap();
    let read = raw
        .split_whitespace()
        .map(|n| n.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(read.len(), 4);
    for (got, reference) in read.iter().zip(moments(part, STRONG, p)) {
        assert!(
            (got - reference).abs() <= 1e-9 * reference.abs().max(1.),
            "{label}: {got} vs {reference}"
        );
    }
    let b = saved.body();
    println!(
        "{label}: {} parents, {} spans, volume and centroid: {}",
        b.parents.len(),
        b.validate_structure().unwrap().spans,
        raw.trim()
    );
}

#[test]
#[ignore = "requires independent Open CASCADE executable via SCT_SWEEP_OCCT"]
fn occt_graph_crossings() {
    let dir = Path::new("build/graph-step-cases");
    fs::create_dir_all(dir).unwrap();
    for (i, p) in COPIES.into_iter().enumerate() {
        for part in named() {
            check(
                dir,
                &format!("{}-{i}", part.name),
                &part,
                p,
                compile(&part, p, STRONG).unwrap(),
            );
        }
        let part = combined();
        let f = compile(&part, p, STRONG).unwrap();
        for k in 0..2 {
            let mut changed = part.clone();
            if k == 0 {
                changed.size[2] += 1;
            } else {
                changed.depth += 1;
            }
            let n = f.design_rows().unwrap()[k].ticks[0];
            let delta = n / if k == 0 { part.size[2] } else { part.depth } as i128;
            check(
                dir,
                &format!("edit-{k}-{i}"),
                &changed,
                p,
                f.with_design_lengths(k, &[n + delta]).unwrap(),
            );
        }
    }
}
