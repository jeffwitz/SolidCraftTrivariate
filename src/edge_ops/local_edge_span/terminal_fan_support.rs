//! Continue a fan preparation through its exact stack of prism cap faces.

use super::*;

pub(super) fn extend_support_layers(
    blocks: &[BracketBlock],
    indices: &BTreeMap<&str, usize>,
    interfaces: &[Interface],
    selected: &BTreeSet<usize>,
    plan: &mut TerminalFanPlan,
) -> Result<(), TerminalFanRefusal> {
    let mut cursor = 0;
    while cursor < plan.cells.len() {
        let current = plan.cells[cursor].clone();
        for upper in [false, true] {
            let source_side = BlockSide {
                block: blocks[current.source_index].id.clone(),
                axis: 2,
                upper,
            };
            let Some(target_side) = opposite(interfaces, &source_side) else {
                continue;
            };
            if target_side.axis != 2 {
                return Err(TerminalFanRefusal::UnsupportedPrism);
            }
            let target_index = *indices
                .get(target_side.block.as_str())
                .ok_or(TerminalFanRefusal::InvalidFan)?;
            if selected.contains(&target_index) {
                return Err(TerminalFanRefusal::InvalidFan);
            }
            let support = map_support_cell(
                &blocks[current.source_index],
                &current,
                upper,
                &blocks[target_index],
                target_index,
                target_side,
            )?;
            if let Some(existing) = plan
                .cells
                .iter()
                .find(|cell| cell.source_index == target_index)
            {
                if existing.corner[..2] != support.corner[..2]
                    || existing.entry_axis != support.entry_axis
                    || existing.entry_cut != support.entry_cut
                    || existing.exit_cut != support.exit_cut
                    || existing.displacement != support.displacement
                {
                    return Err(TerminalFanRefusal::InvalidFan);
                }
                continue;
            }
            for (axis, parameter) in [
                (support.entry_axis, support.entry_cut),
                (support.exit_axis, support.exit_cut),
            ] {
                plan.cuts.push(CutRequest {
                    block: target_index,
                    axis,
                    parameter,
                    provenance: "terminal fan conforming prism support".into(),
                });
            }
            plan.cells.push(support);
        }
        cursor += 1;
    }
    Ok(())
}

fn map_support_cell(
    source: &BracketBlock,
    current: &TerminalFanCell,
    upper: bool,
    target: &BracketBlock,
    target_index: usize,
    target_side: BlockSide,
) -> Result<TerminalFanCell, TerminalFanRefusal> {
    certify_prism(target, true)?;
    let mut source_corner = current.corner;
    source_corner[2] = usize::from(upper);
    let mut source_entry = source_corner;
    source_entry[current.entry_axis] = 1 - source_entry[current.entry_axis];
    let mut source_exit = source_corner;
    source_exit[current.exit_axis] = 1 - source_exit[current.exit_axis];
    // The full face incidence already establishes identity and orientation.
    // Exact, unique corner equality verifies that transport; it never chooses
    // an unrelated block by proximity or invents an interface.
    let mapped = [source_corner, source_entry, source_exit].map(|index| {
        corresponding_corner(target, &target_side, &point(source.controls[flat(index)]))
    });
    let [corner, entry, exit] = [mapped[0].clone()?, mapped[1].clone()?, mapped[2].clone()?];
    let entry_axis = (0..2)
        .find(|axis| corner[*axis] != entry[*axis])
        .ok_or(TerminalFanRefusal::InvalidFan)?;
    let exit_axis = 1 - entry_axis;
    if corner[exit_axis] != entry[exit_axis]
        || corner[entry_axis] != exit[entry_axis]
        || corner[exit_axis] == exit[exit_axis]
    {
        return Err(TerminalFanRefusal::InvalidFan);
    }
    let transport = |old_axis, new_axis, parameter| {
        let mut value = cut_value(parameter);
        if current.corner[old_axis] != corner[new_axis] {
            value = Q::one() - value;
        }
        cut(value)
    };
    let entry_cut = transport(current.entry_axis, entry_axis, current.entry_cut)?;
    let exit_cut = transport(current.exit_axis, exit_axis, current.exit_cut)?;
    let mut other_cap = corner;
    other_cap[2] = 1 - other_cap[2];
    let plane = |ray| {
        [
            target.controls[flat(corner)],
            target.controls[flat(ray)],
            target.controls[flat(other_cap)],
        ]
    };
    let mut parameters = [Q::zero(), Q::zero(), Q::zero()];
    parameters[entry_axis] = cut_value(entry_cut);
    parameters[exit_axis] = cut_value(exit_cut);
    let intersection = prism_value(target, &parameters);
    parameters[exit_axis] = Q::from_integer(corner[exit_axis].into());
    if difference(&prism_value(target, &parameters), &intersection) != current.displacement {
        return Err(TerminalFanRefusal::InvalidFan);
    }
    Ok(TerminalFanCell {
        source_index: target_index,
        entry_axis,
        exit_axis,
        entry_cut,
        exit_cut,
        corner,
        cap_side: target_side,
        support_only: true,
        exit_side: BlockSide {
            block: target.id.clone(),
            axis: entry_axis,
            upper: corner[entry_axis] != 0,
        },
        exit_plane: plane(exit),
        ..current.clone()
    })
}

fn corresponding_corner(
    block: &BracketBlock,
    side: &BlockSide,
    expected: &Point,
) -> Result<[usize; 3], TerminalFanRefusal> {
    let matches = (0..2)
        .flat_map(|u| (0..2).map(move |v| [u, v, usize::from(side.upper)]))
        .filter(|index| point(block.controls[flat(*index)]) == *expected)
        .collect::<Vec<_>>();
    let [corner] = matches.as_slice() else {
        return Err(TerminalFanRefusal::InvalidFan);
    };
    Ok(*corner)
}
