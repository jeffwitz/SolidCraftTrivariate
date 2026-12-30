//! Component-wise constraints in the world frame. Padding is only used
//! in the 3x3 assembly storage. The scalar solver drops every inactive slot.
use super::*;

pub type Prescription = [Option<f64>; 3];
pub(super) type Map = Vec<(usize, Vector)>;
pub(super) struct Transform {
    pub rows: Vec<Map>,
    pub slots: usize,
    pub fixed: BTreeMap<usize, f64>,
}

// Six columns for translations and infinitesimal rotations. Exact row
// reduction on homogeneous controls tests the trace of each rigid motion,
// including when only part of a parent side is selected.
pub(super) fn check_rigid(
    body: &WideNurbsBody,
    s: &Space,
    map: &BoundaryMap,
    p: &Study,
    values: &[Prescription],
) -> Result<()> {
    let mut neighbors = vec![vec![]; s.patches.len()];
    for j in &body.interfaces {
        let (a, b) = (s.ids[&j.first.parent_id], s.ids[&j.second.parent_id]);
        neighbors[a].push(b);
        neighbors[b].push(a);
    }
    let mut component = vec![None; neighbors.len()];
    let mut ranks = vec![];
    for seed in 0..neighbors.len() {
        if component[seed].is_some() {
            continue;
        }
        let mut todo = vec![seed];
        while let Some(i) = todo.pop() {
            if component[i].is_none() {
                component[i] = Some(ranks.len());
                todo.extend(neighbors[i].iter().copied());
            }
        }
        ranks.push(solidcraft_trivariate::exact::RowBasis::<6>::default());
    }
    for (group, mask) in p.fixed.iter().zip(values) {
        for id in group {
            let t = &map.traces[id];
            let basis = &mut ranks[component[t.parent].ok_or("missing connected component")?];
            for &i in &t.controls {
                if basis.rank() == 6 {
                    break;
                }
                let h = &s.patches[t.parent].controls[i];
                for d in 0..3 {
                    if mask[d].is_some() {
                        let mut row = std::array::from_fn(|_| int(0));
                        let (j, k) = ((d + 1) % 3, (d + 2) % 3);
                        row[d] = h[3].clone();
                        row[3 + j] = h[k].clone();
                        row[3 + k] = -&h[j];
                        basis.insert(row)?;
                    }
                }
            }
        }
    }
    if ranks.iter().any(|b| b.rank() == 0) {
        return Err("unrestrained parent component".into());
    }
    if ranks.iter().any(|b| b.rank() != 6) {
        return Err("unrestrained parent component: free rigid motion".into());
    }
    Ok(())
}
