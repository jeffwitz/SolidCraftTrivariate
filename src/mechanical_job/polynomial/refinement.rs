use super::Result;
use crate::{constraint_system::Ratio, nurbs_body::NurbsBody};
use std::collections::BTreeMap;

type Midpoints = BTreeMap<String, [Vec<Ratio>; 3]>;

pub(super) fn uniform_h_refine(
    body: &NurbsBody,
    levels: usize,
    budget: usize,
) -> Result<NurbsBody> {
    let mut refined = body.clone();
    if levels == 0 {
        return Ok(refined);
    }
    let initial = body
        .exact_conforming_cells(budget)
        .map_err(|_| "native analysis partition exceeds cell budget")?;
    let factor = 8usize
        .checked_pow(u32::try_from(levels).map_err(|_| "h level exceeds supported range")?)
        .ok_or("h-refined cell count overflow")?;
    if initial
        .len()
        .checked_mul(factor)
        .map_or(true, |n| n > budget)
    {
        return Err("uniform h refinement exceeds certified cell budget");
    }

    for _ in 0..levels {
        let cells = refined
            .exact_conforming_cells(budget)
            .map_err(|_| "native analysis partition exceeds cell budget")?;
        let midpoints = cell_midpoints(&cells)?;
        for parent in &mut refined.parents {
            let Some(values) = midpoints.get(&parent.id) else {
                return Err("h refinement lost an analysis parent");
            };
            for axis in 0..3 {
                for &value in &values[axis] {
                    *parent = parent
                        .insert_knot(axis, value, parent.degrees[axis])
                        .map_err(|_| "exact analysis knot insertion failed")?;
                }
            }
        }
    }
    let final_cells = refined
        .exact_conforming_cells(budget)
        .map_err(|_| "uniform h refinement exceeds certified cell budget")?;
    if final_cells.len()
        != initial
            .len()
            .checked_mul(factor)
            .ok_or("h-refined cell count overflow")?
    {
        return Err("uniform h refinement did not split every analysis cell");
    }
    Ok(refined)
}

fn cell_midpoints(cells: &[crate::nurbs_volume::BezierCellView]) -> Result<Midpoints> {
    let half = Ratio::new(1, 2)?;
    let mut by_parent = Midpoints::new();
    for cell in cells {
        let values = by_parent
            .entry(cell.parent_id.clone())
            .or_insert_with(|| std::array::from_fn(|_| Vec::new()));
        for axis in 0..3 {
            let [lo, hi] = cell.domain[axis];
            values[axis].push(
                lo.checked_add(hi)?
                    .checked_mul(half)
                    .map_err(|_| "analysis cell midpoint overflow")?,
            );
        }
    }
    for axes in by_parent.values_mut() {
        for values in axes {
            values.sort_by(Ratio::cmp_value);
            values.dedup();
        }
    }
    Ok(by_parent)
}
