//! Symbolic assembly after all trace equations are known. A control
//! participates on just the product of its open knot supports. Within
//! a positive span stiffness() emits every pair of mapped slots, even
//! when a component multiplier or an individual entry is zero.
use super::{coordinates, index, Patch, Result, Space, Transform, MAX_TRIPLETS};
use std::ops::Range;

type Ranges = [Vec<Range<usize>>; 3];

fn neighbours(p: &Patch) -> Ranges {
    std::array::from_fn(|a| {
        let t = &p.knots[a];
        let d = p.degrees[a];
        (0..p.shape[a])
            .map(|i| {
                let mut start = i.saturating_sub(d);
                let mut end = (i + d + 1).min(p.shape[a]);
                while start < i && t[start + d + 1] <= t[i] {
                    start += 1;
                }
                while end > i + 1 && t[end - 1] >= t[i + d + 1] {
                    end -= 1;
                }
                start..end
            })
            .collect()
    })
}

// If two controls have m and n terms, their ordered block contribution
// is at most mn <= (m² + n²)/2. Each control meets at most product(2d+1)
// controls including itself. The diagonal has at most one block per slot.
// This upper bound only skips work. It must never cause a refusal.
fn fits(s: &Space, t: &Transform, budget: usize) -> bool {
    let mut twice = t.slots as u128;
    for p in &s.patches {
        let width = p
            .degrees
            .map(|d| (2 * d + 1) as u128)
            .into_iter()
            .product::<u128>();
        for row in &t.rows[p.offset..p.offset + p.controls.len()] {
            twice += width * (row.len() as u128).pow(2);
            if twice >= 2 * budget as u128 {
                return false;
            }
        }
    }
    true
}

// Gather all controls using each vector slot. Mark each lower-triangle
// partner once per slot, across spans, owners and component constraints.
// The scratch space scales with the map, never with the stiffness matrix.
fn count(s: &Space, t: &Transform) -> u128 {
    let mut owners = vec![vec![]; t.slots];
    let mut bounds = Vec::new();
    for (j, p) in s.patches.iter().enumerate() {
        bounds.push(neighbours(p));
        for (local, at) in coordinates(p.shape).enumerate() {
            for &(id, _) in &t.rows[p.offset + local] {
                owners[id].push((j, at));
            }
        }
    }
    let mut seen = vec![usize::MAX; t.slots];
    let mut total = 0;
    for (id, controls) in owners.into_iter().enumerate() {
        for (j, at) in controls {
            let p = &s.patches[j];
            let [xs, ys, zs] = std::array::from_fn(|a| bounds[j][a][at[a]].clone());
            for x in xs {
                for y in ys.clone() {
                    let line = p.offset + index(p.shape, [x, y, 0]);
                    for row in &t.rows[line + zs.start..line + zs.end] {
                        for &(partner, _) in row {
                            if partner <= id && seen[partner] != id {
                                seen[partner] = id;
                                total += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    total
}

pub(super) fn check(s: &Space, t: &Transform, budget: usize) -> Result<()> {
    if fits(s, t, budget) {
        return Ok(());
    }
    // This optional preflight must not require more memory than assembly.
    // For oversized maps and empty supports let the existing checks decide.
    if t.rows.iter().map(Vec::len).sum::<usize>() > MAX_TRIPLETS / 2
        || s.patches.iter().any(|p| {
            (0..3).any(|a| {
                let d = p.degrees[a];
                (0..p.shape[a]).any(|i| p.knots[a][i] >= p.knots[a][i + d + 1])
            })
        })
    {
        return Ok(());
    }
    let blocks = count(s, t);
    if blocks >= budget as u128 {
        return Err(format!("native spline after trace constraints needs {blocks} stiffness blocks (budget {budget}); increase spacing or reduce grading").into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::{grid, join, BoundaryMap, Grading, Load, Study, WideNurbsBody};
    use super::*;
    use std::collections::{BTreeSet, HashSet};

    // Independent structural oracle. Visit the elements instead of using
    // knot-support overlap and unite unordered pairs across all elements.
    fn enumerate(s: &Space, t: &Transform) -> usize {
        let mut blocks = HashSet::new();
        for p in &s.patches {
            let width = p.degrees.map(|d| d + 1);
            let steps = std::array::from_fn(|a| p.shape[a] - p.degrees[a]);
            for start in coordinates(steps) {
                if (0..3).any(|a| {
                    let i = start[a] + p.degrees[a];
                    p.knots[a][i] == p.knots[a][i + 1]
                }) {
                    continue;
                }
                let mut slots = BTreeSet::new();
                for local in coordinates(width) {
                    let i = index(p.shape, std::array::from_fn(|a| start[a] + local[a]));
                    slots.extend(t.rows[p.offset + i].iter().map(|(slot, _)| *slot));
                }
                for &a in &slots {
                    blocks.extend(slots.range(..=a).map(|&b| (a, b)));
                }
            }
        }
        blocks.len()
    }

    fn study(b: &WideNurbsBody, h: f64, depth: usize) -> Study {
        let side = |upper| {
            b.boundary_regions
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    let r = &f.region;
                    let reverse = r.parent_id == b.parents[1].id;
                    (r.axis == 1 && r.upper == (upper ^ reverse)).then_some(i)
                })
                .collect()
        };
        Study {
            fixed: vec![side(false)],
            loads: vec![(side(true), Load::Pressure(1.))],
            body_force: [0.; 3],
            young: 70000.,
            poisson: 0.3,
            spacing: h,
            depth,
            order: 8,
        }
    }

    #[test]
    fn mapped_pattern_matches_direct_element_union() -> Result<()> {
        let mut seed = 0x93871u32;
        for i in 0..50 {
            let dims: [i128; 3] = std::array::from_fn(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                i128::from(seed % 9 + 2)
            });
            let mut reference = None;
            for (scale, turn, offset) in [(1, false, 0), (3, true, -23)] {
                let mut b = crate::tests::stepped(dims.map(|x| x * scale), turn, offset);
                let degree = 3 + i % 6;
                b.parents[1] = b.parents[1].elevate_degree(i % 3, degree).unwrap();
                let p = study(&b, 8.5 * scale as f64, i % 2);
                let prescription = if i % 3 == 0 {
                    [Some(0.), None, Some(0.)]
                } else {
                    [Some(0.); 3]
                };
                let v = [prescription];
                let (s, _, _) = grid::build(&b, &p, &v, Grading::SurfaceLoads, false)?;
                let boundary = BoundaryMap::build(&b, &s, &p)?;
                let t = join::connect(&b, &s, &p, &boundary, &v)?;
                let expected = enumerate(&s, &t);
                assert!(expected > 0);
                assert_eq!(count(&s, &t), expected as u128);
                assert_eq!(*reference.get_or_insert(expected), expected);
                check(&s, &t, expected + 1)?;
                assert!(check(&s, &t, expected)
                    .unwrap_err()
                    .to_string()
                    .contains(&format!("{expected} stiffness blocks")));
                assert!(fits(&s, &t, MAX_TRIPLETS));
            }
        }
        Ok(())
    }
}
