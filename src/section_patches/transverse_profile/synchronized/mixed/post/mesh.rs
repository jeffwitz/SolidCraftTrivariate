//! Close rectangular incidences only on the working copy. A station
//! is covered on both sides by construction (joins::connect).
use super::*;
use crate::exact::polynomial::power_to_bernstein;
use std::collections::{BTreeMap, BTreeSet};

pub(super) struct Input<'a> {
    pub cells: &'a [super::super::Cell],
    pub joins: &'a [super::super::Join],
    pub frame: &'a super::super::PocketFrame,
}

type Cuts = [BTreeSet<Q>; 2];

fn unit() -> [Q; 2] {
    [Q::zero(), Q::one()]
}
fn project(t: &Q, a: &[Q; 2], b: &[Q; 2]) -> Q {
    &b[0] + (t - &a[0]) * (&b[1] - &b[0]) / (&a[1] - &a[0])
}

struct Link {
    cells: [usize; 2],
    axis: usize,
    side: [Window; 2],
}

fn links(a: &Input<'_>) -> Result<Vec<Link>> {
    let mut bounds = BTreeMap::<(usize, usize), Window>::new();
    for j in a.joins {
        for (s, &c) in j.cells.iter().enumerate() {
            if c >= a.cells.len() || j.axis > 2 || (j.axis == 0) != j.window.is_some() {
                return Err("post_incidence");
            }
            if let Some(w) = &j.window {
                let b = bounds.entry((c, s)).or_insert_with(|| w.clone());
                for k in 0..2 {
                    if w[k][0] >= w[k][1] {
                        return Err("post_empty_face");
                    }
                    b[k][0] = b[k][0].clone().min(w[k][0].clone());
                    b[k][1] = b[k][1].clone().max(w[k][1].clone());
                }
            }
        }
    }
    Ok(a.joins
        .iter()
        .map(|j| {
            let side = std::array::from_fn(|s| {
                std::array::from_fn(|k| {
                    j.window.as_ref().map_or_else(unit, |w| {
                        let b = &bounds[&(j.cells[s], s)][k];
                        w[k].each_ref().map(|t| project(t, b, &unit()))
                    })
                })
            });
            Link {
                cells: j.cells,
                axis: j.axis,
                side,
            }
        })
        .collect())
}

fn closure(n: usize, links: &[Link], budget: usize) -> Result<Vec<Cuts>> {
    if n == 0 || n > budget {
        return Err("post_cell_budget");
    }
    let mut cuts: Vec<Cuts> = vec![[unit().into(), unit().into()]; n];
    let mut count = n;
    loop {
        let start = count;
        for l in links {
            for s in 0..2 {
                let (i, j) = (l.cells[s], l.cells[1 - s]);
                for k in 0..2 {
                    if l.axis == k + 1 {
                        continue;
                    }
                    let (a, b) = (&l.side[s][k], &l.side[1 - s][k]);
                    let mut points = b.to_vec();
                    points.extend(cuts[i][k].range(&a[0]..=&a[1]).map(|t| project(t, a, b)));
                    for t in points {
                        if cuts[j][k].insert(t) {
                            count += cuts[j][1 - k].len() - 1;
                            if count > budget {
                                return Err("post_cell_budget");
                            }
                        }
                    }
                }
            }
        }
        if start == count {
            return Ok(cuts);
        }
    }
}

// A polynomial neighbour of a rational sheet needs the same denominator.
// Recover the gauge from the net. Multiplication by a quadratic fits in
// degree three on a linear fibre. Transverse height joins need only C0.
fn gauges(a: &Input<'_>, links: &[Link]) -> Result<Vec<Option<Vec<Q>>>> {
    let mut g = vec![None; a.cells.len()];
    for (i, c) in a.cells.iter().enumerate() {
        if c.weights.len() == 48 {
            let w: Vec<_> = (0..4).map(|k| c.weights[3 * k].clone()).collect();
            if c.weights
                .iter()
                .enumerate()
                .any(|(j, v)| v != &w[j / 3 % 4])
            {
                return Err("post_gauge");
            }
            g[i] = Some(bernstein_to_power(&w));
        } else if c.weights.iter().any(|w| !w.is_one()) {
            return Err("post_gauge");
        }
    }
    loop {
        let mut changed = false;
        for l in links.iter().filter(|l| l.axis != 1) {
            for s in 0..2 {
                let (i, j) = (l.cells[s], l.cells[1 - s]);
                if g[i].is_some() && g[j] != g[i] {
                    if g[j].is_some() {
                        return Err("post_gauge_conflict");
                    }
                    g[j] = g[i].clone();
                    changed = true;
                }
            }
        }
        if !changed {
            return Ok(g);
        }
    }
}

fn cubic(row: &[H], [a, b]: &[Q; 2]) -> Result<Vec<H>> {
    bezier::elevate(&bezier::restrict(row, a, b)?, 3)
}

fn piece(kind: Kind, net: &[H], w: &Window, g: &Option<Vec<Q>>) -> Result<Vec<H>> {
    let nz = if net.len() == 48 { 3 } else { 2 };
    let depth = net
        .chunks(nz)
        .map(|r| cubic(r, &w[1]))
        .collect::<Result<Vec<_>>>()?;
    if let Kind::Prism { .. } = kind {
        if w[0] != unit() || g.is_some() {
            return Err("post_prism_fan_needed");
        }
        return Ok(depth.into_iter().flatten().collect());
    }
    let h = depth.len() / 4;
    let mut out = vec![std::array::from_fn(|_| Q::zero()); 64];
    for i in 0..4 {
        for z in 0..4 {
            let mut row: Vec<_> = depth[i * h..(i + 1) * h]
                .iter()
                .map(|r| r[z].clone())
                .collect();
            if let (2, Some(f)) = (h, g) {
                let mut tmp = vec![std::array::from_fn(|_| Q::zero()); 4];
                for k in 0..4 {
                    let p = bernstein_to_power(&[row[0][k].clone(), row[1][k].clone()]);
                    for (dst, v) in tmp.iter_mut().zip(power_to_bernstein(&mul(&p, f), 3)?) {
                        dst[k] = v;
                    }
                }
                row = tmp;
            }
            for (j, p) in cubic(&row, &w[0])?.into_iter().enumerate() {
                out[16 * i + 4 * j + z] = p;
            }
        }
    }
    Ok(out)
}

fn matching(l: &Link, s: usize, e: &Element) -> Option<Window> {
    let mut key = [unit(), unit()];
    for (k, v) in key.iter_mut().enumerate() {
        let w = &e.window[k];
        if l.axis == k + 1 {
            if w[1 - s] != unit()[1 - s] {
                return None;
            }
        } else {
            let b = &l.side[s][k];
            if w[0] < b[0] || w[1] > b[1] {
                return None;
            }
            *v = w.each_ref().map(|t| project(t, b, &unit()));
        }
    }
    Some(key)
}

pub(super) fn prepare(a: &Input<'_>, budget: usize) -> Result<Mesh> {
    let links = links(a)?;
    let cuts = closure(a.cells.len(), &links, budget)?;
    let gauges = gauges(a, &links)?;
    let mut elements = vec![];
    let mut faces = vec![];
    let mut points = vec![];
    let mut ids = vec![];
    for (i, c) in a.cells.iter().enumerate() {
        let start = elements.len();
        let kind = c.kind;
        if !matches!(
            (kind, c.weights.len()),
            (Kind::Hex, 16 | 48) | (Kind::Prism { .. }, 20)
        ) {
            return Err("post_degree");
        }
        let net = c
            .net
            .iter()
            .map(|p| super::super::world_point(a.frame, p))
            .zip(&c.weights)
            .map(|([x, y, z], w)| [x * w, y * w, z * w, w.clone()])
            .collect::<Vec<_>>();
        let [h, d] = cuts[i]
            .each_ref()
            .map(|s| s.iter().cloned().collect::<Vec<_>>());
        for (j, v) in h.windows(2).enumerate() {
            for (k, u) in d.windows(2).enumerate() {
                let window = [
                    v.to_vec().try_into().unwrap(),
                    u.to_vec().try_into().unwrap(),
                ];
                let id = elements.len();
                if j > 0 {
                    faces.push(Face::new(id + 1 - d.len(), id, 1))
                }
                if k > 0 {
                    faces.push(Face::new(id - 1, id, 2))
                }
                let first = points.len();
                points.extend(piece(kind, &net, &window, &gauges[i])?);
                elements.push(Element {
                    parent: i,
                    kind,
                    window,
                    first,
                });
            }
        }
        ids.push(start..elements.len())
    }
    for l in &links {
        let mut right = BTreeMap::new();
        for j in ids[l.cells[1]].clone() {
            if let Some(w) = matching(l, 1, &elements[j]) {
                right.insert(w, j);
            }
        }
        for i in ids[l.cells[0]].clone() {
            if let Some(w) = matching(l, 0, &elements[i]) {
                faces.push(Face::new(
                    i,
                    right.remove(&w).ok_or("post_unmatched")?,
                    l.axis,
                ))
            }
        }
        if !right.is_empty() {
            return Err("post_unmatched");
        }
    }
    Ok(Mesh {
        elements,
        faces,
        points,
    })
}
