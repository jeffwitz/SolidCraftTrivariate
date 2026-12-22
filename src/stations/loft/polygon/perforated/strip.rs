//! Separate openings in a convex four-sided envelope with moving chords.
//! Each endpoint has a constant barycentric coordinate along its source
//! edge. Both sides therefore reproduce exactly the same ruled interface.
use super::*;

// A support polygon is used only for separation, never for a design wall.
fn support(outline: &Outline) -> Ring {
    match outline {
        Outline::Linear(r) => r.clone(),
        Outline::Circle(p) => Ring {
            points: (0..4).map(|k| p.corner(k)).collect(),
            labels: vec![String::new(); 4],
        },
    }
}

fn bisect(r: &Ring, d: usize, a: &Q, b: &Q) -> (Ring, Ring) {
    let [i, j, k, l] = [0, 1, 2, 3].map(|s| (s + d) % 4);
    let at = |i: usize| r.points[i].clone();
    let wall = |i: usize| r.labels[i].clone();
    let u = lerp(&at(i), &at(j), a);
    let v = lerp(&at(l), &at(k), b);
    (
        Ring {
            points: vec![at(i), u.clone(), v.clone(), at(l)],
            labels: vec![wall(i), String::new(), wall(k), wall(l)],
        },
        Ring {
            points: vec![u, at(j), at(k), v],
            labels: vec![wall(i), wall(j), wall(k), String::new()],
        },
    )
}

fn contains(region: &Rows, hole: &Rows) -> bool {
    (0..4).all(|i| {
        (0..hole[0].points.len()).all(|j| {
            let at = |h: usize| {
                [
                    &region[h].points[i],
                    &region[h].points[(i + 1) % 4],
                    &hole[h].points[j],
                ]
            };
            (1..hole.len()).all(|h| moving::left(at(h - 1), at(h)))
        })
    })
}

// Try the cyclic pairings of a polygonal collar. A strict orientation
// proof for every turn, including inside the height intervals, is required.
fn polygon_collar(rim: &Rows, hole: &Rows) -> Option<Vec<Chart>> {
    for phase in 0..4 {
        let mut maps = vec![];
        for i in 0..4 {
            let j = (i + 1) % 4;
            let u = (phase + i) % 4;
            let v = (u + 1) % 4;
            let rows: Rows = rim
                .iter()
                .zip(hole)
                .map(|(r, h)| Ring {
                    points: vec![
                        r.points[i].clone(),
                        r.points[j].clone(),
                        h.points[v].clone(),
                        h.points[u].clone(),
                    ],
                    labels: vec![
                        r.labels[i].clone(),
                        String::new(),
                        h.labels[u].clone(),
                        String::new(),
                    ],
                })
                .collect();
            let quad = [0, 1, 2, 3];
            if !convex(&rows, quad) {
                break;
            }
            maps.push(chart(&rows, quad));
        }
        if maps.len() == 4 {
            return Some(maps);
        }
    }
    None
}

fn fill(slot: &Rows, hole: &Rows, outlines: &[Vec<Outline>], index: usize) -> Option<Vec<Chart>> {
    if matches!(outlines[0][index], Outline::Linear(_)) {
        return polygon_collar(slot, hole);
    }
    let profiles = outlines
        .iter()
        .map(|row| match &row[index] {
            Outline::Circle(p) => Some(p.clone()),
            _ => None,
        })
        .collect::<Option<Vec<_>>>()?;
    tube(slot, &profiles).ok()
}

pub(super) fn plan(outer: &Rows, holes: &[Vec<Outline>], budget: &mut usize) -> Option<Vec<Chart>> {
    if outer[0].points.len() != 4 || !convex(outer, [0, 1, 2, 3]) {
        return None;
    }
    let count = holes[0].len();
    let mut bounds = vec![];
    for i in 0..count {
        if holes.iter().any(|r| match (&r[i], &holes[0][i]) {
            (Outline::Linear(l), Outline::Linear(_)) => l.points.len() != 4,
            (Outline::Circle(_), Outline::Circle(_)) => false,
            _ => true,
        }) {
            return None;
        }
        let h: Rows = holes.iter().map(|r| support(&r[i])).collect();
        simple(&h).ok()?;
        bounds.push(h);
    }
    for d in 0..2 {
        let mut remaining = (0..count).collect::<Vec<_>>();
        let mut region = outer.clone();
        let mut maps = vec![];
        while remaining.len() > 1 {
            let Some((index, rest, local)) =
                separate(&region, d, &remaining, &bounds, holes, budget)
            else {
                break;
            };
            remaining.retain(|i| *i != index);
            region = rest;
            maps.extend(local);
        }
        if let [i] = remaining[..] {
            if let Some(last) = fill(&region, &bounds[i], holes, i) {
                maps.extend(last);
                return Some(maps);
            }
        }
    }
    None
}

fn separate(
    region: &Rows,
    axis: usize,
    ids: &[usize],
    bounds: &[Rows],
    holes: &[Vec<Outline>],
    budget: &mut usize,
) -> Option<(usize, Rows, Vec<Chart>)> {
    // Move either endpoint on successively finer subdivisions. This
    // changes only the search order, not the strict separation test.
    let base = Q::one() / n(ids.len() as i64);
    for scale in (0..BISECTIONS).rev() {
        let step = &base / n(1 << scale);
        for (u, v) in [(0, 0), (0, -1), (0, 1), (-1, 0), (1, 0), (-1, -1), (1, 1)] {
            if scale != BISECTIONS - 1 && u == 0 && v == 0 {
                continue;
            }
            let a = &base + n(u) * &step;
            let b = &base + n(v) * &step;
            if a <= Q::zero() || b <= Q::zero() || a >= Q::one() || b >= Q::one() {
                continue;
            }
            *budget = budget.checked_sub(region.len() * ids.len())?;
            let (left, right): (Rows, Rows) =
                region.iter().map(|r| bisect(r, axis, &a, &b)).unzip();
            let Some(&i) = ids.iter().find(|&&i| contains(&left, &bounds[i])) else {
                continue;
            };
            if !ids.iter().all(|&j| j == i || contains(&right, &bounds[j])) {
                continue;
            }
            // Avoid committing to a cut that strands the last aperture.
            if ids.len() == 2 {
                let other = ids.iter().copied().find(|&j| j != i)?;
                if fill(&right, &bounds[other], holes, other).is_none() {
                    continue;
                }
            }
            if let Some(local) = fill(&left, &bounds[i], holes, i) {
                return Some((i, right, local));
            }
        }
    }
    None
}
