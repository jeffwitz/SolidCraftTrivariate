//! Material incidence, including partial windows.
use super::*;

use std::ops::Range;

type Window = [[Q; 2]; 2];

fn section(p: &Piece, i: usize) -> Window {
    p.bands
        .each_ref()
        .map(|b| b.each_ref().map(|c| c[i].clone()))
}
fn area(w: &Window) -> Q {
    (&w[0][1] - &w[0][0]) * (&w[1][1] - &w[1][0])
}

pub(super) fn connect(
    p: &[Piece],
    prev: Range<usize>,
    here: Range<usize>,
    out: &mut Vec<Join>,
) -> Result<()> {
    // At every strip boundary the material rectangles must cover the
    // same set. Within one strip they are disjoint by the ordered bands.
    if !prev.is_empty() {
        let mut covered = vec![Q::zero(); here.end - prev.start];
        for i in prev.clone() {
            let a = section(&p[i], 3);
            for j in here.clone() {
                if p[i].x[3] != p[j].x[0] {
                    return Err("mixed_station_gap");
                }
                let b = section(&p[j], 0);
                let w: Window = std::array::from_fn(|k| {
                    [
                        a[k][0].clone().max(b[k][0].clone()),
                        a[k][1].clone().min(b[k][1].clone()),
                    ]
                });
                if w.iter().any(|v| v[0] >= v[1]) {
                    continue;
                }
                let s = area(&w);
                covered[i - prev.start] += &s;
                covered[j - prev.start] += s;
                out.push(Join {
                    cells: [i, j],
                    axis: 0,
                    partial: a != w || b != w,
                    window: Some(w),
                });
            }
        }
        for i in prev.clone().chain(here.clone()) {
            if covered[i - prev.start] != area(&section(&p[i], if i < here.start { 3 } else { 0 }))
            {
                return Err("mixed_station_coverage");
            }
        }
    }
    for i in here.clone() {
        for j in here.clone() {
            for a in 0..2 {
                if p[i].bands[a][1] == p[j].bands[a][0] && p[i].bands[1 - a] == p[j].bands[1 - a] {
                    out.push(Join {
                        cells: [i, j],
                        axis: a + 1,
                        partial: false,
                        window: None,
                    });
                }
            }
        }
    }
    Ok(())
}
