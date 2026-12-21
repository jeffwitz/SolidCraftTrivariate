//! Independent exchange check. The analytic source consists of a stock box
//! minus through boxes and a blind tool, plus their pairwise overlaps.
use super::{parse, reference::*, NativeFeature};
use std::{fs, path::Path, process::Command};

fn moments(part: &Part, p: Placement) -> [f64; 4] {
    let [w, l, h] = part.size;
    let [x, u, z, v] = part.side;
    let mut m = [0i64; 4];
    let mut add = |s: i64, [a, b, c, d, e, f]: [i64; 6]| {
        let mass = s * (b - a) * (d - c) * (f - e);
        for (sum, t) in m.iter_mut().zip([1, a + b, c + d, e + f]) {
            *sum += mass * t;
        }
    };
    add(1, [0, w, 0, l, 0, h]);
    add(-1, [x, u, 0, part.depth, z, v]);
    for &[a, b, c, d] in &part.wells {
        add(-1, [a, b, c, d, 0, h]);
        add(1, [x.max(a), u.min(b), c, part.depth.min(d), z, v]);
    }
    let [mass, x, y, z] = m;
    let [a, b, d] = p.frame;
    let factor = p.scale as f64 / (2 * mass * d) as f64;
    [
        (mass * p.scale.pow(3)) as f64,
        p.origin[0] as f64 + (a * x - b * y) as f64 * factor,
        p.origin[1] as f64 + (b * x + a * y) as f64 * factor,
        (z * d) as f64 * factor,
    ]
}

fn check(dir: &Path, label: &str, part: &Part, p: Placement, f: NativeFeature) {
    let (text, _) = f.revision();
    let saved = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
    let (step, _) = saved.step_and_pick_resolver().unwrap();
    let file = dir.join(format!("{label}.step"));
    fs::write(&file, step).unwrap();
    let output = Command::new(std::env::var_os("SCT_SWEEP_OCCT").unwrap())
        .arg(&file)
        .output()
        .unwrap();
    assert!(output.status.success(), "{label}: {output:?}");
    let raw = String::from_utf8(output.stdout).unwrap();
    let read = raw
        .split_whitespace()
        .map(|n| n.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(read.len(), 4);
    for (got, reference) in read.iter().zip(moments(part, p)) {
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
fn occt_orthogonal_crossings() {
    let dir = Path::new("build/orthogonal-step-cases");
    fs::create_dir_all(dir).unwrap();
    for (i, p) in COPIES.into_iter().enumerate() {
        for part in [twin(), series(), split_floor()] {
            check(
                dir,
                &format!("{}-{i}", part.name),
                &part,
                p,
                part.compile(p).unwrap(),
            );
        }
        let stock = twin();
        let feature = stock.compile(p).unwrap();
        for k in 0..2 {
            let mut changed = stock.clone();
            if k == 0 {
                changed.size[2] += 1;
            } else {
                changed.depth += 1;
            }
            let n = feature.design_rows().unwrap()[k].ticks[0];
            let delta = n / if k == 0 { stock.size[2] } else { stock.depth } as i128;
            let change = feature.with_design_lengths(k, &[n + delta]).unwrap();
            check(dir, &format!("edit-{k}-{i}"), &changed, p, change);
        }
    }
}
