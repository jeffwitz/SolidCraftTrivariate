//! Exact incidence and physical first jets. Every comparison uses a
//! polynomial identity on a full window, including at a hanging partition.
use super::*;
use crate::exact::polynomial::binomial;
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

fn add(r: &mut Wide, i: usize, v: Q) {
    let c = r.entry(i).or_default();
    *c += v;
    if c.is_zero() {
        r.remove(&i);
    }
}

// Both the value and the derivative at fixed physical (height,depth)
// are bilinear on a station. The four corners determine the full jet.
// Subtract the speed of the moving transverse intervals before dividing
// by the sweep speed. The common cubic factor cancels.
fn station(p: &Piece, id: usize, end: usize, at: [&Q; 2], rows: &mut [Wide; 2]) {
    let adj = if end == 0 { 1 } else { 2 };
    let dx = &p.x[adj] - &p.x[end];
    let span = [0, 1].map(|a| p.width(a, end));
    let weights = [0, 1].map(|a| {
        let v = (at[a] - &p.bands[a][0][end]) / &span[a];
        [Q::one() - &v, v]
    });
    let speed = [0, 1].map(|a| {
        let y = &p.bands[a][0][adj] * &weights[a][0] + &p.bands[a][1][adj] * &weights[a][1];
        (y - at[a]) / &span[a]
    });
    let sign = if end == 0 { -Q::one() } else { Q::one() };
    for k in 0..4 {
        let (y, z) = (k / 2, k % 2);
        let b = &sign * &weights[0][y] * &weights[1][z];
        let unit = |i| if i == 0 { -Q::one() } else { Q::one() };
        let drift =
            &sign * (&speed[0] * unit(y) * &weights[1][z] + &speed[1] * unit(z) * &weights[0][y]);
        add(&mut rows[0], id * 16 + 4 * end + k, b.clone());
        add(&mut rows[1], id * 16 + 4 * adj + k, &b / &dx);
        add(&mut rows[1], id * 16 + 4 * end + k, -(b + drift) / &dx);
    }
}

// For a rail, equate the two cubic traces and cross-multiply the
// physical transverse derivatives. At each end of the other linear
// direction this is a degree-six identity in the shared parameter.
// The common Bernstein denominator binom(6,k) cancels.
fn rail(p: &[Piece], [a, b]: [usize; 2], axis: usize, eq: &mut Vec<Wide>) {
    let step = if axis == 0 { 2 } else { 1 };
    for k in [0, 3 - step] {
        let mut jet: [Wide; 7] = Default::default();
        for i in 0..4 {
            let ia = a * 16 + i * 4 + k;
            let ib = b * 16 + i * 4 + k;
            eq.push(Wide::from([(ia + step, Q::one()), (ib, -Q::one())]));
            for j in 0..4 {
                let w = Q::from_integer(binomial(3, i) * binomial(3, j));
                for (idx, c) in [
                    (ia, &w * p[b].width(axis, j)),
                    (ib, -&w * p[a].width(axis, j)),
                ] {
                    add(&mut jet[i + j], idx + step, c.clone());
                    add(&mut jet[i + j], idx, -c);
                }
            }
        }
        eq.extend(jet);
    }
}

pub(super) fn basis(p: &[Piece], joins: &[Join]) -> Result<(Vec<Wide>, Vec<usize>)> {
    let mut eq = vec![];
    for (i, c) in p.iter().enumerate() {
        if let Kind::Prism { right } = c.kind {
            let n = 16 * i + if right { 12 } else { 0 };
            for d in 0..2 {
                eq.push(Wide::from([(n + d, Q::one()), (n + 2 + d, -Q::one())]));
            }
        }
    }
    for join in joins {
        let [a, b] = join.cells;
        if let Some([h, d]) = &join.window {
            for y in h {
                for z in d {
                    let mut rows = Default::default();
                    station(&p[a], a, 3, [y, z], &mut rows);
                    station(&p[b], b, 0, [y, z], &mut rows);
                    eq.extend(rows);
                }
            }
        } else {
            rail(p, [a, b], join.axis - 1, &mut eq);
        }
    }
    wide_kernel(16 * p.len(), &eq)
}
