//! One-shot profiling harness; see the frozen protocol before running.
#[path = "references/stations/mod.rs"]
mod data;
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::Json,
    section_patches::regular_section,
    stations::{sweep, Frame, Step},
};
use std::{fs, path::Path, time::Instant};

fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn path() -> Vec<Step> {
    vec![
        Step::Line(q(22)),
        Step::Arc {
            normal: [q(-1), q(0)],
            radius: q(40),
            half_tan: q(1) / q(2),
        },
        Step::Line(q(24)),
        Step::Arc {
            normal: [q(0), q(-1)],
            radius: q(50),
            half_tan: q(2) / q(3),
        },
        Step::Line(q(26)),
    ]
}
// Integrate path length at each section point. No control net, interface,
// transported frame or tessellation is used by this reference.
fn volume(j: &Json, nx: i64, ny: i64) -> f64 {
    let (a, b) = (20. * nx as f64, 20. * ny as f64);
    let mut moment = [a * b * a / 2., a * b * b / 2.];
    for op in j.field("operations").unwrap().items().unwrap() {
        let point = |p: &Json| -> [f64; 2] {
            let v = p.items().unwrap();
            let w = v.get(2).map(|w| w.number::<f64>().unwrap()).unwrap_or(1.);
            std::array::from_fn(|i| v[i].number::<f64>().unwrap() / w)
        };
        let (lo, hi, area) = if let Ok(poly) = op.field("vertices") {
            let v = poly.items().unwrap();
            let (p, r) = (point(&v[0]), point(&v[2]));
            (p, r, (r[0] - p[0]) * (r[1] - p[1]))
        } else {
            let v = op.field("nurbs_entities").unwrap().items().unwrap()[0]
                .field("controls")
                .unwrap()
                .items()
                .unwrap();
            let (p, r) = (point(&v[0]), point(&v[4]));
            (p, r, std::f64::consts::PI * ((p[0] - r[0]) / 2.).powi(2))
        };
        for k in 0..2 {
            moment[k] -= area * (lo[k] + hi[k]) / 2.;
        }
    }
    let area = data::oracle::area(j);
    72. * area
        + 2. * 0.5_f64.atan() * (40. * area + moment[0])
        + 2. * (2.0_f64 / 3.).atan() * (50. * area + moment[1])
}
fn cpu_ns() -> u64 {
    fs::read_to_string("/proc/thread-self/schedstat")
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}
fn timed<T>(f: impl FnOnce() -> T) -> (T, u64, u128) {
    let start = Instant::now();
    let c = cpu_ns();
    let r = f();
    (r, cpu_ns() - c, start.elapsed().as_nanos())
}
fn run(root: &Path, mode: &str, nx: i64, ny: i64, seed: u64) -> Result<(), String> {
    let j = data::grid(seed, nx, ny);
    let steps = path();
    let (l1, a, x) = timed(|| regular_section(&j));
    let l1 = l1?;
    eprintln!("section {nx} {ny} {a} {x}");
    let (lift, b, y) = timed(|| sweep(&l1, &Frame::default(), &steps, false));
    let s = lift?;
    eprintln!("lift {nx} {ny} {b} {y}");
    let body = &s.body;
    let (structure, c, _) = timed(|| body.validate_structure());
    let structure = structure?;
    let (cells, d, _) = timed(|| {
        body.interfaces
            .iter()
            .map(|link| {
                let u = body.parent(&link.first.parent_id).unwrap();
                let v = body.parent(&link.second.parent_id).unwrap();
                link.compare(u, v).unwrap().compared_cells
            })
            .sum::<usize>()
    });
    assert_eq!(cells, structure.compared_interface_cells);
    let file = root.join(format!("{nx}-{ny}-{seed}.json"));
    let exact = volume(&j, nx, ny);
    let bytes = body.to_json().to_string();
    let actual = if mode == "release" {
        let v = data::oracle::integrate(body, None)?[0];
        if !data::oracle::close(v, exact) {
            return Err(format!("volume mismatch {v} vs {exact}"));
        }
        fs::write(file, bytes).unwrap();
        v.to_string()
    } else {
        if bytes != fs::read_to_string(file).map_err(|e| e.to_string())? {
            return Err("body changed".into());
        }
        "same-bytes".to_string()
    };
    eprintln!("COST\t{mode}\t{nx}\t{ny}\t{seed}\t{a}\t{b}\t{c}\t{d}\t{x}\t{y}\t{}\t{}\t{}\t{cells}\t{}\t{exact}\t{actual}",structure.parents,structure.spans,structure.controls,s.within_limit());
    Ok(())
}
#[test]
#[ignore = "isolated prospective CPU diagnostic; not part of T3"]
fn station_sweep_cost() {
    let Ok(dir) = std::env::var("STATION_COST_OUTPUT") else {
        return;
    };
    let mode = std::env::var("STATION_COST_MODE").unwrap();
    assert!(matches!(mode.as_str(), "release" | "unoptimized"));
    let cases = match std::env::var("STATION_COST_FREEZE") {
        Ok(id) => {
            assert_eq!(id.len(), 40);
            let s = u64::from_str_radix(&id[..16], 16).unwrap();
            vec![(3, 2, s), (4, 3, s.wrapping_add(1))]
        }
        Err(_) => vec![(2, 1, 55)],
    };
    let mut errors = vec![];
    for (nx, ny, seed) in cases {
        if let Err(e) = run(Path::new(&dir), &mode, nx, ny, seed) {
            eprintln!("FAIL {mode} {nx} {ny} {seed} {e}");
            errors.push(e);
        }
    }
    assert!(errors.is_empty(), "{errors:?}");
}
