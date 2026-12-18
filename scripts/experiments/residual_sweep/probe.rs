use crate::{
    json::parse,
    section_patches::mixed_sweep::{coupled, Kind},
};
use std::{collections::BTreeSet, env, fs};
pub fn run() -> Result<(), Box<dyn std::error::Error>> {
    let doc = parse(&fs::read_to_string(env::args().nth(1).unwrap())?)?;
    let p = coupled::from_operations(&doc)?;
    let g = p.global(4096)?;
    let s = &g.spline;
    eprintln!(
        "{:?} {} {} {}",
        g.counts(),
        s.controls.len(),
        s.elements.len(),
        g.original_orders.len()
    );
    let mut support = vec![BTreeSet::new(); s.controls.len()];
    for (i, e) in s.elements.iter().enumerate() {
        for (c, _) in s.rows[e.first..e.first + e.len()].iter().flatten() {
            support[*c].insert(i);
        }
    }
    eprintln!(
        "layout {:?} support {} volume {} {} partial {}",
        g.layout,
        support.iter().map(|x| x.len()).max().unwrap(),
        p.volume,
        p.volume_pi,
        p.joins.iter().filter(|j| j.partial).count()
    );
    for (i, c) in p.cells.iter().enumerate() {
        println!("S {} {:?} {:?}", i, c.kind, c.sources);
    }
    let mut seen = BTreeSet::new();
    for f in &s.faces {
        for (side, i) in f.pair.iter().enumerate() {
            seen.insert((*i, f.axis, 1 - side));
        }
    }
    for (k, f) in s.faces.iter().enumerate() {
        let Some(src) = g.face_sources[k] else {
            continue;
        };
        let [a, b] = f.pair.map(|i| &s.elements[i]);
        if a.parent == b.parent {
            continue;
        }
        println!(
            "J {src} {k} {} {} {} {} {} {}",
            a.parent, b.parent, f.axis, f.order, f.pair[0], f.pair[1]
        );
        if g.original_orders[src] != 0 {
            continue;
        }
        for (side, e) in [a, b].iter().enumerate() {
            let id = f.pair[side];
            let bits: String = (0..6)
                .map(|i| {
                    if seen.contains(&(id, i / 2, i % 2)) {
                        '1'
                    } else {
                        '0'
                    }
                })
                .collect();
            let shape = if e.kind == Kind::Hex { "H" } else { "P" };
            println!("E {id} {shape} {bits} {:?}", p.cells[e.parent].sources);
            for (i, h) in s.bernstein(e).iter().enumerate() {
                let row = &s.rows[e.first + i];
                let mut msg = format!("N {} {} {} {}", h[0], h[1], h[2], h[3]);
                for (c, w) in row {
                    msg += &format!(" {c}:{w}");
                }
                println!("{msg}");
            }
        }
    }
    for f in &s.faces {
        println!(
            "A {} {} {} {} {}",
            f.pair[0], f.pair[1], f.axis, f.order, f.left
        );
    }
    for (i, p) in s.controls.iter().enumerate() {
        println!("C {} {} {} {} {}", i, p[0], p[1], p[2], p[3]);
    }
    for (i, e) in s.elements.iter().enumerate() {
        println!("V {} {}", i, e.len());
        for r in &s.rows[e.first..e.first + e.len()] {
            println!(
                "R {}",
                r.iter()
                    .map(|(i, w)| format!("{i}:{w}"))
                    .collect::<Vec<_>>()
                    .join(" ")
            );
        }
    }
    Ok(())
}
