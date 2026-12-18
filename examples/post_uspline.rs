//! Offline conversion. Pass --time to print warmup and five wall-clock runs.
use solidcraft_trivariate::{
    json::parse,
    section_patches::mixed_sweep::{
        coupled, direct, from_operations,
        post::{
            jets::{Path, Space},
            prepare,
        },
    },
};
use std::{collections::BTreeSet, env, fs, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let doc = parse(&fs::read_to_string(
        env::args().nth(1).ok_or("supply a history")?,
    )?)?;
    let mut times = false;
    let mut direct = false;
    let mut jets = false;
    let mut compatible = false;
    let mut global = false;
    let mut rails = false;
    for arg in env::args().skip(2) {
        match arg.as_str() {
            "--time" => times = true,
            "--jets" => jets = true,
            "--compatible" => compatible = true,
            "--global" => global = true,
            "--coupled" => rails = true,
            "--direct" => direct = true,
            _ => {
                return Err(
                    "expected --direct, --compatible, --global, --coupled, --jets or --time".into(),
                )
            }
        }
    }
    if [direct, compatible, global, rails]
        .into_iter()
        .filter(|v| *v)
        .count()
        > 1
    {
        return Err("choose one of --direct, --compatible, --global or --coupled".into());
    }
    global |= rails;
    for run in 0..if times { 6 } else { 1 } {
        let start = Instant::now();
        let mut summary = None;
        let (s, t, u, count, partial) = if direct || compatible || global {
            let a = if rails {
                coupled::from_operations(&doc)?
            } else {
                direct::from_operations(&doc)?
            };
            let t = Instant::now();
            let (s, u) = if global {
                let g = a.global(4096)?;
                let mut internal = [0; 3];
                for (face, source) in g.spline.faces.iter().zip(&g.face_sources) {
                    if source.is_none() {
                        internal[face.order] += 1;
                    }
                }
                summary = Some((g.layout, g.counts(), internal));
                (g.spline, t)
            } else if compatible {
                (a.compatible(4096)?, t)
            } else {
                let mesh = a.prepare(4096)?;
                let u = Instant::now();
                (mesh.extract()?, u)
            };
            (
                s,
                t,
                u,
                a.cells.len(),
                a.joins.iter().filter(|j| j.partial).count(),
            )
        } else {
            let a = from_operations(&doc)?;
            let t = Instant::now();
            let count = a.cells.len();
            let partial = a.joins.iter().filter(|j| j.partial).count();
            let mesh = prepare(&a, 4096)?;
            let u = Instant::now();
            (mesh.extract()?, t, u, count, partial)
        };
        let done = Instant::now();
        if run == 0 {
            let mut n = [0; 3];
            let mut station = [0; 3];
            let mut existing = [0; 3];
            for f in &s.faces {
                n[f.order] += 1;
                let [l, r] = f.pair.map(|i| s.elements[i].parent);
                if l != r {
                    existing[f.order] += 1;
                }
                if f.axis == 0 {
                    station[f.order] += 1;
                }
            }
            if let Some((layout, original, internal)) = summary {
                println!("global={layout:?} original_min_C0/1/2={original:?} new_internal_C0/1/2={internal:?}");
                existing = original;
            }
            let mut support = vec![0; s.controls.len()];
            for e in &s.elements {
                for i in s.rows[e.first..e.first + e.len()]
                    .iter()
                    .flatten()
                    .map(|(i, _)| *i)
                    .collect::<BTreeSet<_>>()
                {
                    support[i] += 1;
                }
            }
            support.sort_unstable();
            println!("source={} partial={} pieces={} C0/1/2={n:?} stations={station:?} existing={existing:?} c0_dim={} controls={} support_median={} support_max={}",count,partial,s.elements.len(),s.c0_dimension,s.controls.len(),support[support.len()/2],support.last().unwrap());
        }
        if jets {
            let start = Instant::now();
            let space = Space::new(&s)?;
            let built = Instant::now();
            let mut active = vec![0; space.controls().len()];
            for i in 0..s.elements.len() {
                let point = space.sample(
                    i,
                    Path {
                        at: [0.625, 0.25, 0.5],
                        first: [0.; 3],
                        second: [0.; 3],
                    },
                )?;
                for (id, _) in point.row {
                    active[id] += 1;
                }
            }
            println!(
                "vertex_jets controls={} largest_star={} setup_s={:.6} sample_s={:.6}",
                active.len(),
                active.iter().max().unwrap(),
                (built - start).as_secs_f64(),
                built.elapsed().as_secs_f64()
            );
        }
        if times && (compatible || global) {
            let route = if rails {
                "coupled"
            } else if global {
                "global"
            } else {
                "compatible"
            };
            println!(
                "{run} replay={:.6} {route}_net={:.6} total={:.6}",
                (t - start).as_secs_f64(),
                (done - t).as_secs_f64(),
                (done - start).as_secs_f64()
            );
        } else if times {
            println!(
                "{run} replay={:.6} prepare={:.6} extract={:.6} post={:.6} total={:.6}",
                (t - start).as_secs_f64(),
                (u - t).as_secs_f64(),
                (done - u).as_secs_f64(),
                (done - t).as_secs_f64(),
                (done - start).as_secs_f64()
            );
        }
    }
    Ok(())
}
