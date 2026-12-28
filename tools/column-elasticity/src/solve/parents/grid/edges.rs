//! Analysis-only edge marks. Do not copy partitions into the CAD history.
use super::*;

fn cartesian_plane(body: &WideNurbsBody, r: &BoundaryRegion) -> Option<(usize, Q)> {
    let p = body.parent(&r.parent_id).ok()?;
    let stride = p.shape[r.axis + 1..].iter().product::<usize>();
    let end = if r.upper { p.shape[r.axis] - 1 } else { 0 };
    let side = p
        .controls
        .iter()
        .enumerate()
        .filter(|(i, _)| (i / stride) % p.shape[r.axis] == end)
        .map(|(_, h)| h);
    let first = side.clone().next()?;
    (0..3).find_map(|d| {
        let x = int(first[d]) / int(first[3]);
        side.clone()
            .all(|h| int(h[d]) == &x * int(h[3]))
            .then_some((d, x))
    })
}

// A supported sheet crosses an automatic cut. Check the actual common
// line in the two interface charts, including swaps and reversals. Keep
// grading if any part is unaccounted for or the prescription changes.
pub(super) fn internal(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    owner: usize,
    r: &BoundaryRegion,
    i: usize,
    end: usize,
) -> bool {
    let edge_axis = tangent_axes(r.axis)[i];
    if q(r.domain[i][end]) != int(end as i128) {
        return false;
    }
    let Some(plane) = cartesian_plane(body, r) else {
        return false;
    };
    for j in &body.interfaces {
        for (forward, h, t) in [(true, &j.first, &j.second), (false, &j.second, &j.first)] {
            if h.axis != edge_axis || h.upper != (end != 0) || !shares_edge(r, h) {
                continue;
            }
            let a = usize::from(tangent_axes(h.axis)[1] == r.axis);
            let b = source_tangent(j.orientation, a);
            let k = if forward { a } else { b };
            let at = t.domain[b][usize::from(r.upper ^ reversed(j.orientation, k))];
            let line = h.domain[1 - a].map(q);
            let [lo, hi] = r.domain[1 - i].map(q);
            if lo < line[0] || hi > line[1] {
                continue;
            }
            let mut mapped = t.domain[1 - b].map(q);
            if reversed(j.orientation, 1 - k) {
                mapped.reverse()
            }
            let mut extent = [lo, hi].map(|x| mix(&mapped, &local(&line, &x)));
            extent.sort();
            for (supported, bc) in p.fixed.iter().zip(values) {
                if *bc != values[owner] {
                    continue;
                }
                for &id in supported {
                    let f = &body.boundary_regions[id].region;
                    if f.axis != tangent_axes(t.axis)[b]
                        || !shares_edge(f, t)
                        || q(at) != int(f.upper as i128)
                    {
                        continue;
                    }
                    let along = usize::from(tangent_axes(f.axis)[0] == t.axis);
                    let [x, y] = f.domain[along].map(q);
                    if x <= extent[0]
                        && y >= extent[1]
                        && cartesian_plane(body, f).as_ref() == Some(&plane)
                    {
                        return true;
                    }
                }
            }
        }
    }
    false
}

// A contact ending inside the side of a continuing parent leaves a
// shoulder. Grade normal to both sides of that line in both charts.
// Exclude internal cuts between two covered parts of the same side.
pub(super) fn shoulders(body: &WideNurbsBody, marks: &mut Lines) {
    for j in &body.interfaces {
        for (forward, h, t) in [(true, &j.first, &j.second), (false, &j.second, &j.first)] {
            for w in &body.boundary_regions {
                let r = &w.region;
                if r.axis != h.axis || !shares_edge(r, h) {
                    continue;
                }
                for i in 0..2 {
                    let Some(end) = (0..2).find(|&e| r.domain[i][1 - e] == h.domain[i][e]) else {
                        continue;
                    };
                    let x = q(h.domain[i][end]);
                    if x <= int(0) || x >= int(1) {
                        continue;
                    }
                    let k = source_tangent(j.orientation, i);
                    let e = if reversed(j.orientation, if forward { i } else { k }) {
                        1 - end
                    } else {
                        end
                    };
                    let y = q(t.domain[k][e]);
                    let wall = tangent_axes(t.axis)[k];
                    if !body.boundary_regions.iter().any(|b| {
                        b.region.axis == wall
                            && shares_edge(&b.region, t)
                            && int(b.region.upper as i128) == y
                    }) {
                        continue;
                    }
                    for (face, a, s) in [(h, i, x), (t, k, y)] {
                        let m = marks.entry(face.parent_id.clone()).or_default();
                        m[face.axis].insert(int(face.upper as i128));
                        m[tangent_axes(face.axis)[a]].insert(s);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidcraft_trivariate::{json::parse, section_patches::columns::placed_cells_wide};

    #[test]
    fn supported_sheet_and_partial_shoulder_marks() {
        let v = parse(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/regressions/v_lamage.export.json"
        )))
        .unwrap();
        let base = placed_cells_wide(&v, None).unwrap().0.body;
        let bottom: BTreeSet<_> = base
            .boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| (f.region.axis == 2 && !f.region.upper).then_some(i))
            .collect();
        let p = Study {
            fixed: vec![bottom.clone()],
            loads: vec![],
            body_force: [0.; 3],
            young: 1.,
            poisson: 0.,
            spacing: 8.,
            depth: 3,
            order: 6,
        };
        let count = |m: &Lines| m.values().flatten().map(BTreeSet::len).sum::<usize>();
        let mut state = 12282026u64;
        for seed in 0..50 {
            let mut b = base.clone();
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let scale = 1 + (state % 9) as i128;
            for v in &mut b.parents {
                for h in &mut v.controls {
                    let w = h[3];
                    h[..3].rotate_right(seed % 3);
                    for (i, c) in h[..3].iter_mut().enumerate() {
                        *c = *c * scale + w * ((state >> (i * 8)) % 121) as i128
                    }
                }
            }
            if seed % 2 == 0 {
                b.interfaces.reverse()
            }
            let m = support(&b, &p, &[[Some(0.); 3]]);
            assert!(count(&m) < 5 * bottom.len());
            let mut inside = Lines::new();
            shoulders(&b, &mut inside);
            assert!(inside.values().any(|d| d[2].contains(&(int(4) / int(5)))));
            assert!(inside.values().any(|d| d[2].contains(&int(1))));
            let mut single = p.fixed.clone();
            single[0].retain(|i| Some(i) == bottom.first());
            let single = Study {
                fixed: single,
                loads: vec![],
                ..p
            };
            let one = support(&b, &single, &[[Some(0.); 3]]);
            let id = &b.boundary_regions[*bottom.first().unwrap()]
                .region
                .parent_id;
            assert_eq!(one[id].iter().map(BTreeSet::len).sum::<usize>(), 5);
        }
    }
}
