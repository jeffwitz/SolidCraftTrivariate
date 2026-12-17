//! Transport the thickness of a pinned straight layer to neighbouring
//! sheets. A station is one sweep Bernstein index shared by incidence,
//! never a lookup by world position.
use super::fibres::{groups, starts, width};
use super::*;

pub(super) type Pace = Vec<[Q; 4]>;

fn stations(m: &Mesh) -> Vec<usize> {
    let mut ids: Vec<_> = (0..4 * m.elements.len()).collect();
    for f in &m.faces {
        let [i, j] = f.pair;
        if [i, j].iter().any(|k| m.elements[*k].kind != Kind::Hex) {
            continue;
        }
        let count = if f.axis == 0 { 1 } else { 4 };
        for k in 0..count {
            let a = root(&mut ids, 4 * i + if f.axis == 0 { 3 } else { k });
            let b = root(&mut ids, 4 * j + k);
            ids[b] = a;
        }
    }
    for i in 0..ids.len() {
        ids[i] = root(&mut ids, i);
    }
    ids
}

// A conflicting prescription is ineligible for this change of coordinates.
// All four depth ordinates must agree, including the internal ordinates.
pub(super) fn profile(m: &Mesh, unit: &[Q; 3]) -> Option<(Pace, Vec<bool>)> {
    let axis = 1;
    let d = STRIDE[axis];
    let ids = stations(m);
    let mut selected = vec![false; m.elements.len()];
    let mut heights = BTreeMap::new();
    for sheet in groups(m, axis) {
        if sheet.iter().all(|i| m.elements[*i].kind == Kind::Hex) {
            continue;
        }
        for i in sheet {
            selected[i] = true;
            let e = &m.elements[i];
            if e.kind != Kind::Hex {
                continue;
            }
            for j in starts(e, d) {
                let w = width([0, 1, 2, 3].map(|k| &m.points[j + k * d]), unit)?;
                let site = ids[4 * i + (j - e.first) / STRIDE[0]];
                if heights.insert(site, w.clone()).is_some_and(|old| old != w) {
                    return None;
                }
            }
        }
    }
    let peak = heights.values().max()?;
    Some((
        ids.chunks_exact(4)
            .map(|quad| std::array::from_fn(|i| heights.get(&quad[i]).unwrap_or(peak) / peak))
            .collect(),
        selected,
    ))
}
