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

// A difference of wall heights can be less smooth than one wall.
// Keep the original sweep knot ratios on each connected smooth run.
// Repair only runs on which the proposed speed breaks an old jet.
pub(super) fn repair(mesh: &Mesh, old: &Spline, strips: &[usize], pace: &mut Pace) -> Option<bool> {
    let d = STRIDE[0];
    let mut connections = BTreeMap::new();
    let mut breaks = BTreeSet::new();
    let mut map = vec![0; mesh.elements.len()];
    let mut columns = BTreeMap::new();
    for (g, group) in groups(mesh, 1).into_iter().enumerate() {
        for i in group {
            map[i] = g;
            let station = strips[mesh.elements[i].parent];
            columns.entry((g, station)).or_insert_with(Vec::new).push(i);
        }
    }
    for f in old.faces.iter().filter(|f| f.axis == 0 && f.order > 0) {
        let [a, b] = f.pair.map(|i| &mesh.elements[i]);
        let (one, two) = smooth(&mesh.points, a.first + 3 * d, b.first, &f.left, d);
        let key = (map[f.pair[0]], strips[a.parent]);
        if key.1 + 1 != strips[b.parent] {
            return None;
        }
        let ratio = (Q::one() - &f.left) / &f.left;
        if connections
            .insert(key, ratio.clone())
            .is_some_and(|v| v != ratio)
        {
            return None;
        }
        if !one || (f.order == 2 && !two) {
            breaks.insert(key);
        }
    }
    let changed = !breaks.is_empty();
    while let Some((g, i)) = breaks.pop_first() {
        let mut l = i;
        while l > 0 && connections.contains_key(&(g, l - 1)) {
            l -= 1;
        }
        let mut r = l;
        let mut widths = vec![Q::one()];
        while let Some(k) = connections.get(&(g, r)) {
            breaks.remove(&(g, r));
            r += 1;
            widths.push(widths.last()? * k);
        }
        // Linear in the common knot coordinate, hence smooth through
        // every knot of the run. Both outside ordinates are preserved.
        // Each new speed is a convex combination of those two speeds.
        let mut x = pace[*columns.get(&(g, l))?.first()?][0].clone();
        let end = &pace[*columns.get(&(g, r))?.first()?][3];
        let slope = (end - &x) / widths.iter().sum::<Q>() / Q::from_integer(3.into());
        for (j, h) in widths.iter().enumerate() {
            let step = h * &slope;
            let values = [
                x.clone(),
                &x + &step,
                &x + &step + &step,
                &x + &step + &step + &step,
            ];
            x = values[3].clone();
            for &e in columns.get(&(g, l + j))? {
                pace[e] = values.clone();
            }
        }
    }
    Some(changed)
}
