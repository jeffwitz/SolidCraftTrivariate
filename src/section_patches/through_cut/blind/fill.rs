//! Exact disk fill composed of four Coons sectors and one bilinear core.

use super::super::ring::{self, RingPatch};
use super::super::Result;
use super::H2;
use crate::exact::bezier::Q;
use num_traits::{One, Signed, Zero};

#[derive(Clone)]
pub(super) struct PlanarPatch {
    pub(super) degrees: [usize; 2],
    pub(super) breaks: [Vec<Q>; 2],
    pub(super) shape: [usize; 2],
    pub(super) net: Vec<H2>,
    pub(super) arc_upper: bool,
    pub(super) arc_reversed: bool,
}

pub(super) struct DiskFill {
    pub(super) sectors: Vec<PlanarPatch>,
    pub(super) core: PlanarPatch,
    pub(super) certified_cells: usize,
}

pub(super) fn disk_fill(
    patches: &[RingPatch],
    section: &super::ring::Section,
    centre: &[Q; 2],
) -> Result<DiskFill> {
    if patches.len() != 4 {
        return Err("blind_pocket_ring_partition_unsupported");
    }
    let mut sectors = Vec::with_capacity(4);
    let mut arcs = Vec::with_capacity(4);
    for (k, patch) in patches.iter().enumerate() {
        let arc = inner_arc(patch, k)?;
        arcs.push(arc.clone());
        let along_breaks = patch.breaks[ring::along_axis(k)].clone();
        let arc_upper = !ring::outer_at_one(k);
        let mut candidate = sector_patch(k, &arc, centre, &along_breaks, arc_upper, false)?;
        if !certify_planar_patch(&candidate) {
            candidate = sector_patch(k, &arc, centre, &along_breaks, arc_upper, true)?;
        }
        if !certify_planar_patch(&candidate) {
            return Err("blind_pocket_sector_jacobian_not_positive");
        }
        sectors.push(candidate);
    }
    let corners = circle_corners(&arcs)?;
    let inner = corners
        .iter()
        .map(|p| contract_toward(p, centre))
        .collect::<Vec<_>>();
    let core = core_patch(&inner, &section.breaks)?;
    if !crate::section_patches::jacobian::certify(core.degrees, &core.net, None) {
        return Err("blind_pocket_core_jacobian_not_positive");
    }
    let certified_cells = patches
        .iter()
        .enumerate()
        .map(|(k, patch)| patch.breaks[ring::along_axis(k)].len() - 1)
        .sum::<usize>()
        + 1;
    Ok(DiskFill {
        sectors,
        core,
        certified_cells,
    })
}

fn certify_planar_patch(patch: &PlanarPatch) -> bool {
    let along = if patch.breaks[0].len() > 2 {
        0
    } else if patch.breaks[1].len() > 2 {
        1
    } else {
        return crate::section_patches::jacobian::certify(patch.degrees, &patch.net, None);
    };
    let spans = patch.breaks[along].len() - 1;
    if patch.shape[along] != 2 * spans + 1 {
        return false;
    }
    (0..spans).all(|span| {
        let controls = if along == 0 {
            (0..3)
                .flat_map(|i| {
                    (0..3).map(move |j| patch.net[(span * 2 + i) * patch.shape[1] + j].clone())
                })
                .collect::<Vec<_>>()
        } else {
            (0..3)
                .flat_map(|i| {
                    (0..3).map(move |j| patch.net[i * patch.shape[1] + span * 2 + j].clone())
                })
                .collect::<Vec<_>>()
        };
        crate::section_patches::jacobian::certify([2, 2], &controls, None)
    })
}

fn inner_arc(patch: &RingPatch, side: usize) -> Result<Vec<H2>> {
    let along = ring::along_axis(side);
    let radial = 1 - along;
    let inner = usize::from(!ring::outer_at_one(side));
    let spans = patch.breaks[along]
        .len()
        .checked_sub(1)
        .ok_or("blind_pocket_arc_split")?;
    if spans == 0 || patch.shape[along] != 2 * spans + 1 || patch.shape[radial] != 2 {
        return Err("blind_pocket_arc_split");
    }
    let arc = (0..patch.shape[along])
        .map(|m| {
            let index = if along == 0 {
                m * patch.shape[1] + inner
            } else {
                inner * patch.shape[1] + m
            };
            patch.net[index].clone()
        })
        .collect::<Vec<_>>();
    if arc.iter().any(|point| !point[2].is_positive())
        || arc[0][2] != arc.last().ok_or("blind_pocket_arc_split")?[2]
    {
        return Err("blind_pocket_arc_endpoint_weights");
    }
    Ok(arc)
}

fn circle_corners(arcs: &[Vec<H2>]) -> Result<Vec<H2>> {
    let corners = vec![
        arcs[0][0].clone(),
        arc_last(&arcs[0])?.clone(),
        arc_last(&arcs[1])?.clone(),
        arc_last(&arcs[3])?.clone(),
    ];
    if arcs[1][0] != corners[1]
        || arc_last(&arcs[2])? != &corners[2]
        || arcs[2][0] != corners[3]
        || arcs[3][0] != corners[0]
    {
        return Err("blind_pocket_ring_corner_mismatch");
    }
    if corners.iter().any(|point| point[2] != corners[0][2]) {
        return Err("blind_pocket_arc_endpoint_weights");
    }
    Ok(corners)
}

fn arc_last(arc: &[H2]) -> Result<&H2> {
    arc.last().ok_or("blind_pocket_arc_split")
}

fn contract_toward(point: &H2, centre: &[Q; 2]) -> H2 {
    let half = Q::new(1.into(), 2.into());
    [
        &centre[0] * &point[2] + (&point[0] - &centre[0] * &point[2]) * &half,
        &centre[1] * &point[2] + (&point[1] - &centre[1] * &point[2]) * &half,
        point[2].clone(),
    ]
}

fn sector_patch(
    side: usize,
    arc: &[H2],
    centre: &[Q; 2],
    breaks: &[Q],
    arc_upper: bool,
    arc_reversed: bool,
) -> Result<PlanarPatch> {
    let start = arc.first().ok_or("blind_pocket_arc_split")?.clone();
    let end = arc.last().ok_or("blind_pocket_arc_split")?.clone();
    let inner_start = contract_toward(&start, centre);
    let inner_end = contract_toward(&end, centre);
    if breaks.len() < 2 || arc.len() != 2 * (breaks.len() - 1) + 1 {
        return Err("blind_pocket_arc_split");
    }
    let along = ring::along_axis(side);
    let mut net = vec![None; (2 * (breaks.len() - 1) + 1) * 3];
    for span in 0..breaks.len() - 1 {
        let outer = &arc[span * 2..=span * 2 + 2];
        let t0 = breaks[span].clone();
        let t1 = breaks[span + 1].clone();
        let chord_start = interpolate_h2(&inner_start, &inner_end, &t0)?;
        let chord_end = interpolate_h2(&inner_start, &inner_end, &t1)?;
        let chord = line_controls(&chord_start, &chord_end)?;
        let left = line_controls(&outer[0], &chord_start)?;
        let right = line_controls(&outer[2], &chord_end)?;
        let mut piece = coons_net(outer, &chord, &left, &right)?;
        if arc_upper {
            reverse_radial(&mut piece);
        }
        for i in 0..3 {
            for j in 0..3 {
                let global = (span * 2 + i) * 3 + j;
                let candidate = piece[i * 3 + j].clone();
                if let Some(previous) = &net[global] {
                    if previous != &candidate {
                        return Err("blind_pocket_sector_span_mismatch");
                    }
                } else {
                    net[global] = Some(candidate);
                }
            }
        }
    }
    let net = net
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or("blind_pocket_sector_span_mismatch")?;
    let along_count = 2 * (breaks.len() - 1) + 1;
    let mut output = if along == 0 {
        net
    } else {
        transpose_variable(&net, along_count)
    };
    if arc_reversed {
        reverse_along(&mut output, along, along_count);
    }
    let mut parameter_breaks = breaks.to_vec();
    if arc_reversed {
        parameter_breaks = parameter_breaks
            .iter()
            .rev()
            .map(|value| Q::one() - value)
            .collect();
    }
    let mut patch_breaks = [vec![Q::zero(), Q::one()], vec![Q::zero(), Q::one()]];
    patch_breaks[along] = parameter_breaks;
    Ok(PlanarPatch {
        degrees: [2, 2],
        breaks: patch_breaks,
        shape: if along == 0 {
            [2 * (breaks.len() - 1) + 1, 3]
        } else {
            [3, 2 * (breaks.len() - 1) + 1]
        },
        net: std::mem::take(&mut output),
        arc_upper,
        arc_reversed,
    })
}

fn interpolate_h2(start: &H2, end: &H2, t: &Q) -> Result<H2> {
    if start[2] != end[2] || !start[2].is_positive() {
        return Err("blind_pocket_line_weight_mismatch");
    }
    Ok(std::array::from_fn(|axis| {
        &start[axis] + (end[axis].clone() - &start[axis]) * t
    }))
}

fn reverse_along(net: &mut [H2], along_axis: usize, along_count: usize) {
    if along_axis == 0 {
        for i in 0..along_count / 2 {
            for j in 0..3 {
                net.swap(i * 3 + j, (along_count - i - 1) * 3 + j);
            }
        }
    } else {
        for i in 0..3 {
            for j in 0..along_count / 2 {
                net.swap(i * along_count + j, i * along_count + (along_count - j - 1));
            }
        }
    }
}

fn line_controls(start: &H2, end: &H2) -> Result<Vec<H2>> {
    if start[2] != end[2] || !start[2].is_positive() {
        return Err("blind_pocket_line_weight_mismatch");
    }
    let half = Q::new(1.into(), 2.into());
    Ok(vec![
        start.clone(),
        std::array::from_fn(|a| (&start[a] + &end[a]) * &half),
        end.clone(),
    ])
}

/// Homogeneous Coons patch from four compatible degree-two boundaries.
fn coons_net(arc: &[H2], chord: &[H2], left: &[H2], right: &[H2]) -> Result<Vec<H2>> {
    if [arc, chord, left, right]
        .iter()
        .any(|curve| curve.len() != 3)
        || arc[0] != left[0]
        || arc[2] != right[0]
        || chord[0] != left[2]
        || chord[2] != right[2]
    {
        return Err("blind_pocket_coons_corners_mismatch");
    }
    let corners = [&arc[0], &arc[2], &chord[2], &chord[0]];
    let half = Q::new(1.into(), 2.into());
    let mut net = Vec::with_capacity(9);
    for i in 0..3 {
        let u = &half * Q::from_integer(i.into());
        for j in 0..3 {
            let v = &half * Q::from_integer(j.into());
            let mut value = [Q::zero(), Q::zero(), Q::zero()];
            for a in 0..3 {
                value[a] = (&Q::one() - &v) * &arc[i][a]
                    + &v * &chord[i][a]
                    + (&Q::one() - &u) * &left[j][a]
                    + &u * &right[j][a];
                let corner_blend = (&Q::one() - &u) * (&Q::one() - &v) * &corners[0][a]
                    + &u * (&Q::one() - &v) * &corners[1][a]
                    + (&Q::one() - &u) * &v * &corners[3][a]
                    + &u * &v * &corners[2][a];
                value[a] -= corner_blend;
            }
            net.push(value);
        }
    }
    if net.iter().any(|point| !point[2].is_positive()) {
        return Err("blind_pocket_coons_weight_nonpositive");
    }
    Ok(net)
}

fn reverse_radial(net: &mut [H2]) {
    for i in 0..3 {
        net.swap(i * 3, i * 3 + 2);
    }
}

fn transpose_variable(net: &[H2], along_count: usize) -> Vec<H2> {
    (0..3)
        .flat_map(|j| (0..along_count).map(move |i| net[i * 3 + j].clone()))
        .collect()
}

fn core_patch(corners: &[H2], breaks: &[Vec<Q>; 2]) -> Result<PlanarPatch> {
    if corners.len() != 4 {
        return Err("blind_pocket_core_corners_invalid");
    }
    let half = Q::new(1.into(), 2.into());
    let quarter = Q::new(1.into(), 4.into());
    let midpoint =
        |a: usize, b: usize| std::array::from_fn(|c| (&corners[a][c] + &corners[b][c]) * &half);
    let average =
        std::array::from_fn(|c| corners.iter().map(|point| point[c].clone()).sum::<Q>() * &quarter);
    let net = vec![
        corners[0].clone(),
        midpoint(0, 3),
        corners[3].clone(),
        midpoint(0, 1),
        average.clone(),
        midpoint(3, 2),
        corners[1].clone(),
        midpoint(1, 2),
        corners[2].clone(),
    ];
    Ok(PlanarPatch {
        degrees: [2, 2],
        breaks: breaks.clone(),
        shape: [3, 3],
        net,
        arc_upper: false,
        arc_reversed: false,
    })
}
