use super::*;
/// Each material sector around a seam needs both transverse cuts, even
/// when neither bounding face of that sector is on the exposed shell.
pub(super) struct Request {
    pub span: (usize, usize),
    pub ends: [(usize, bool); 2],
}

pub(super) fn requests(mesh: &Mesh, plan: &Plan) -> Result<Vec<Vec<Request>>> {
    let ids = mesh.glue()?;
    let mut seams = BTreeMap::new();
    for (r, rail) in plan.rails.iter().enumerate() {
        for (j, &span) in rail.spans.iter().enumerate() {
            let mut key = span;
            if key[0] > key[3] {
                key.reverse();
            }
            if seams.insert(key, (r, j)).is_some() {
                return Err("rail_duplicate_span");
            }
        }
    }
    let mut seen = BTreeSet::new();
    let mut requests = vec![];
    for e in &mesh.elements {
        let mut local = vec![];
        for (axis, d) in STRIDE.into_iter().enumerate() {
            for k in CORNERS.into_iter().filter(|k| k / d % 4 == 0) {
                let mut key = std::array::from_fn(|j| ids[e.first + k + j * d]);
                if key[0] > key[3] {
                    key.reverse();
                }
                if let Some(&span) = seams.get(&key) {
                    seen.insert(span);
                    let ends =
                        [(axis + 1) % 3, (axis + 2) % 3].map(|a| (a, k / STRIDE[a] % 4 == 3));
                    local.push(Request { span, ends });
                }
            }
        }
        requests.push(local);
    }
    if seen.len() != seams.len() {
        return Err("rail_missing_sector");
    }
    Ok(requests)
}

/// Tangential closure: one partition per connected component, never across
/// an absent face, and no propagation in the normal direction of the cut.
fn components(mesh: &Mesh, axis: usize) -> BTreeMap<usize, Vec<usize>> {
    let mut roots: Vec<_> = (0..mesh.elements.len()).collect();
    for face in mesh.faces.iter().filter(|f| f.axis != axis) {
        let [a, b] = face.pair.map(|i| root(&mut roots, i));
        roots[a] = b;
    }
    let mut groups = BTreeMap::<_, Vec<_>>::new();
    for i in 0..roots.len() {
        groups.entry(root(&mut roots, i)).or_default().push(i);
    }
    groups
}

fn size(shape: &[[usize; 3]], budget: usize) -> Result<usize> {
    let mut count = 0usize;
    for dims in shape {
        count = count
            .checked_add(dims.iter().product())
            .filter(|&v| v <= budget)
            .ok_or("rail_cell_budget")?;
    }
    Ok(count)
}

pub(super) fn select(
    mesh: &Mesh,
    requests: &[Vec<Request>],
    width: &Q,
    budget: usize,
) -> Result<Vec<Sheet>> {
    let mut shape = vec![[1; 3]; mesh.elements.len()];
    let mut sheets = vec![];
    let high = Q::one() - width;
    let mid = Q::new(1.into(), 2.into());
    for axis in 0..3 {
        for parents in components(mesh, axis).into_values() {
            let mut ends = [0; 2];
            for &i in &parents {
                for r in &requests[i] {
                    for (a, upper) in r.ends {
                        if a == axis {
                            ends[upper as usize] += 1;
                        }
                    }
                }
            }
            let cut = match ends {
                [0, 0] => continue,
                [_, 0] => width,
                [0, _] => &high,
                _ => &mid,
            };
            for &i in &parents {
                shape[i][axis] = 2;
            }
            sheets.push(Sheet {
                parents,
                axis,
                ends,
                cuts: vec![cut.clone()],
            });
        }
    }
    let mut count = size(&shape, budget)?;
    // Prefer a distinct core on contested sheets with most rail sectors.
    // Reprice after each decision: perpendicular cuts multiply their costs.
    sheets.sort_by_key(|s| (Reverse(s.ends.iter().sum::<usize>()), s.axis, s.parents[0]));
    if &high - width >= *width {
        for sheet in sheets.iter_mut().filter(|s| !s.ends.contains(&0)) {
            let d = sheet.axis;
            let cost: usize = sheet
                .parents
                .iter()
                .map(|&i| shape[i].iter().product::<usize>() / 2)
                .sum();
            if cost <= budget - count {
                count += cost;
                sheet.cuts = vec![width.clone(), high.clone()];
                for &i in &sheet.parents {
                    shape[i][d] = 3;
                }
            }
        }
    }
    Ok(sheets)
}
