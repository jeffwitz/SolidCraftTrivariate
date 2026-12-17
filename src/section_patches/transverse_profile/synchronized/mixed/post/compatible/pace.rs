//! Transport the thickness of a pinned straight layer to neighbouring
//! sheets. Use the original sweep interval, even across a void. Only the
//! speed prescription is shared here. Each material side keeps its own
//! extraction columns and controls.
use super::fibres::{groups, starts, width};
use super::*;

pub(super) type Pace = Vec<[Q; 4]>;

// A conflicting prescription is ineligible for this change of coordinates.
// All four depth ordinates must agree, including the internal ordinates.
pub(super) fn profile(m: &Mesh, unit: &[Q; 3], strips: &[usize]) -> Option<(Pace, Vec<bool>)> {
    let axis = 1;
    let d = STRIDE[axis];
    // Cubic intervals share the final and initial ordinate. Never weld
    // coefficients by proximity or by equality of their world coordinates.
    let mut ids = Vec::with_capacity(m.elements.len());
    for e in &m.elements {
        let start = 3 * strips.get(e.parent)?;
        ids.push([start, start + 1, start + 2, start + 3]);
    }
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
                let site = ids[i][(j - e.first) / STRIDE[0]];
                if heights.insert(site, w.clone()).is_some_and(|old| old != w) {
                    return None;
                }
            }
        }
    }
    let peak = heights.values().max()?;
    Some((
        ids.iter()
            .map(|quad| std::array::from_fn(|i| heights.get(&quad[i]).unwrap_or(peak) / peak))
            .collect(),
        selected,
    ))
}

// The speed taken from the difference of two walls can be less smooth
// than either one individually. Keep the old speed on every whole sheet
// that would break one of its existing sweep jets. Never splice two
// speeds through the interior of a transverse material face.
pub(super) fn protect(mesh: &mut Mesh, old: &Spline) {
    let d = STRIDE[0];
    let mut frozen = vec![false; mesh.elements.len()];
    for f in old.faces.iter().filter(|f| f.axis == 0 && f.order > 0) {
        let [a, b] = f.pair.map(|i| mesh.elements[i].first);
        let (one, two) = smooth(&mesh.points, a + 3 * d, b, &f.left, d);
        if !one || (f.order == 2 && !two) {
            frozen[f.pair[0]] = true;
        }
    }
    for group in groups(mesh, 1) {
        if group.iter().any(|i| frozen[*i]) {
            for i in group {
                let e = &mesh.elements[i];
                mesh.points[e.first..e.first + e.len()].clone_from_slice(&old.bernstein(e));
            }
        }
    }
}
