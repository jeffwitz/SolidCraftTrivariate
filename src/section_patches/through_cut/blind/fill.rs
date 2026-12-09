//! Exact disk fill composed of four Coons sectors and one bilinear core.

use super::super::ring::{self, RingPatch};
use super::super::Result;
use super::H2;
use crate::exact::bezier::Q;
use crate::exact::tensor_jacobian::TensorBernstein;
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

pub(super) enum CompactFailure {
    Candidate(&'static str),
    Invariant(&'static str),
}

struct CompactBoundary {
    corners: Vec<H2>,
    u_breaks: Vec<Q>,
    v_breaks: Vec<Q>,
    bottom: Vec<Vec<H2>>,
    top: Vec<Vec<H2>>,
    left: Vec<Vec<H2>>,
    right: Vec<Vec<H2>>,
}

impl From<&'static str> for CompactFailure {
    fn from(reason: &'static str) -> Self {
        Self::Invariant(reason)
    }
}

/// Build one tensor Coons disk directly from the four exact inner traces of
/// the annular parents. The traces remain the same rational curves; only the
/// derived floor representation is compacted.
pub(super) fn compact_disk(
    patches: &[RingPatch],
    centre: &[Q; 2],
    radius: &Q,
) -> std::result::Result<(PlanarPatch, usize), CompactFailure> {
    let boundary = prepare_compact_boundary(patches, centre, radius)?;
    let (shape, net, certified_cells) = assemble_compact_net(&boundary)?;
    Ok((
        PlanarPatch {
            degrees: [2, 2],
            breaks: [boundary.u_breaks, boundary.v_breaks],
            shape,
            net,
            arc_upper: false,
            arc_reversed: false,
        },
        certified_cells,
    ))
}

fn prepare_compact_boundary(
    patches: &[RingPatch],
    centre: &[Q; 2],
    radius: &Q,
) -> std::result::Result<CompactBoundary, CompactFailure> {
    if patches.len() != 4 {
        return Err(CompactFailure::Invariant(
            "blind_pocket_compact_ring_partition_unsupported",
        ));
    }
    let arcs = (0..4)
        .map(|side| inner_arc(&patches[side], side))
        .collect::<Result<Vec<_>>>()?;
    let corners = circle_corners(&arcs)?;
    let breaks = (0..4)
        .map(|side| patches[side].breaks[ring::along_axis(side)].clone())
        .collect::<Vec<_>>();
    let u_breaks = merged_breaks(&breaks[0], &breaks[2])?;
    let v_breaks = merged_breaks(&breaks[3], &breaks[1])?;
    let bottom = restrict_curve_spans(&arcs[0], &breaks[0], &u_breaks)?;
    let top = restrict_curve_spans(&arcs[2], &breaks[2], &u_breaks)?;
    let left = restrict_curve_spans(&arcs[3], &breaks[3], &v_breaks)?;
    let right = restrict_curve_spans(&arcs[1], &breaks[1], &v_breaks)?;
    check_coons_corners(&bottom, &top, &left, &right)?;
    certify_circle_arcs(&arcs, &breaks, centre, radius)?;
    certify_circle_sweep(&arcs, &corners, centre)?;
    Ok(CompactBoundary {
        corners,
        u_breaks,
        v_breaks,
        bottom,
        top,
        left,
        right,
    })
}

fn assemble_compact_net(
    boundary: &CompactBoundary,
) -> std::result::Result<([usize; 2], Vec<H2>, usize), CompactFailure> {
    let [nu, nv] = [boundary.u_breaks.len() - 1, boundary.v_breaks.len() - 1];
    let shape = [2 * nu + 1, 2 * nv + 1];
    let mut net = vec![None; shape[0] * shape[1]];
    let mut certified_cells = 0;
    for i in 0..nu {
        for j in 0..nv {
            let cell = coons_cell(
                &boundary.bottom[i],
                &boundary.top[i],
                &boundary.left[j],
                &boundary.right[j],
                [&boundary.u_breaks[i], &boundary.u_breaks[i + 1]],
                [&boundary.v_breaks[j], &boundary.v_breaks[j + 1]],
                [
                    &boundary.corners[0],
                    &boundary.corners[1],
                    &boundary.corners[2],
                    &boundary.corners[3],
                ],
            )?;
            let singular = compact_cell_corners(i, j, nu, nv);
            certify_compact_cell(&cell, &singular)?;
            certified_cells += 1;
            for a in 0..3 {
                for b in 0..3 {
                    let target = (2 * i + a) * shape[1] + 2 * j + b;
                    if let Some(previous) = &net[target] {
                        if previous != &cell[a * 3 + b] {
                            return Err(CompactFailure::Invariant(
                                "blind_pocket_compact_span_mismatch",
                            ));
                        }
                    } else {
                        net[target] = Some(cell[a * 3 + b].clone());
                    }
                }
            }
        }
    }
    let net = net
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or("blind_pocket_compact_span_mismatch")?;
    // Every cell has an exact positive Jacobian numerator in its open
    // interior; shared knot rows are exactly equal. The four outer circle
    // arcs are exact, strictly monotone, and follow the ring's ordered corner
    // sweep, so the boundary has winding number one. For each point inside
    // the circle, topological degree is therefore one. All interior
    // preimages have positive local degree, hence there is exactly one.
    // Points outside have degree zero and no preimages; local openness rules
    // out an interior preimage of the boundary. This proves coverage and
    // injectivity without sampling or pairwise collision tests.
    Ok((shape, net, certified_cells))
}

fn merged_breaks(first: &[Q], second: &[Q]) -> Result<Vec<Q>> {
    if first.len() < 2
        || second.len() < 2
        || first[0] != Q::zero()
        || second[0] != Q::zero()
        || first.last() != Some(&Q::one())
        || second.last() != Some(&Q::one())
    {
        return Err("blind_pocket_compact_break_domain_invalid");
    }
    let mut merged = first.iter().chain(second).cloned().collect::<Vec<_>>();
    merged.sort();
    merged.dedup();
    Ok(merged)
}

fn restrict_curve_spans(curve: &[H2], source: &[Q], target: &[Q]) -> Result<Vec<Vec<H2>>> {
    if source.len() < 2 || curve.len() != 2 * (source.len() - 1) + 1 {
        return Err("blind_pocket_compact_arc_layout_invalid");
    }
    target
        .windows(2)
        .map(|interval| {
            let source_span = (0..source.len() - 1)
                .find(|&span| source[span] <= interval[0] && interval[1] <= source[span + 1])
                .ok_or("blind_pocket_compact_arc_layout_invalid")?;
            let width = &source[source_span + 1] - &source[source_span];
            let a = (&interval[0] - &source[source_span]) / &width;
            let b = (&interval[1] - &source[source_span]) / width;
            crate::exact::bezier::restrict(&curve[2 * source_span..=2 * source_span + 2], &a, &b)
                .map_err(|_| "blind_pocket_compact_arc_restriction_failed")
        })
        .collect()
}

fn check_coons_corners(
    bottom: &[Vec<H2>],
    top: &[Vec<H2>],
    left: &[Vec<H2>],
    right: &[Vec<H2>],
) -> Result<()> {
    let first = bottom
        .first()
        .ok_or("blind_pocket_compact_boundary_empty")?;
    let last = bottom.last().ok_or("blind_pocket_compact_boundary_empty")?;
    let top_first = top.first().ok_or("blind_pocket_compact_boundary_empty")?;
    let top_last = top.last().ok_or("blind_pocket_compact_boundary_empty")?;
    let left_first = left.first().ok_or("blind_pocket_compact_boundary_empty")?;
    let left_last = left.last().ok_or("blind_pocket_compact_boundary_empty")?;
    let right_first = right.first().ok_or("blind_pocket_compact_boundary_empty")?;
    let right_last = right.last().ok_or("blind_pocket_compact_boundary_empty")?;
    if first[0] != left_first[0]
        || last[2] != right_first[0]
        || top_first[0] != left_last[2]
        || top_last[2] != right_last[2]
    {
        return Err("blind_pocket_compact_corner_gauge_mismatch");
    }
    Ok(())
}

fn certify_circle_arcs(
    arcs: &[Vec<H2>],
    source_breaks: &[Vec<Q>],
    centre: &[Q; 2],
    radius: &Q,
) -> Result<()> {
    if arcs.len() != 4
        || source_breaks.len() != 4
        || source_breaks.iter().any(|breaks| breaks.len() < 2)
    {
        return Err("blind_pocket_compact_boundary_invalid");
    }
    // The annular constructor's half-angle split gives spans shorter than
    // pi and angularly ordered corner intervals. Verify exact circle
    // identity and strict monotonicity on every actual stored span.
    for (side, (arc, breaks)) in arcs.iter().zip(source_breaks).enumerate() {
        if arc.len() != 2 * (breaks.len() - 1) + 1 {
            return Err("blind_pocket_compact_arc_layout_invalid");
        }
        for span in 0..breaks.len() - 1 {
            let piece = &arc[2 * span..=2 * span + 2];
            let expected_ccw = side < 2;
            if !homogeneous_circle_identity(piece, &centre[0], &centre[1], radius) {
                return Err("blind_pocket_compact_circle_identity_unavailable");
            }
            match crate::section_patches::jacobian::certify_circle_arc_direction(
                piece,
                centre,
                expected_ccw,
            ) {
                crate::section_patches::jacobian::CertificateStatus::Certified => {}
                crate::section_patches::jacobian::CertificateStatus::Negative => {
                    return Err("blind_pocket_compact_boundary_orientation_negative");
                }
                crate::section_patches::jacobian::CertificateStatus::Indeterminate => {
                    return Err("blind_pocket_compact_boundary_orientation_indeterminate");
                }
            }
        }
    }
    Ok(())
}

fn certify_circle_sweep(arcs: &[Vec<H2>], corners: &[H2], centre: &[Q; 2]) -> Result<()> {
    if arcs.len() != 4 || corners.len() != 4 {
        return Err("blind_pocket_compact_boundary_invalid");
    }
    let wedges = [(0, 1), (1, 2), (2, 3), (3, 0)];
    for (side, (start, end)) in wedges.into_iter().enumerate() {
        let start_ray = radial_vector(&corners[start], centre);
        let end_ray = radial_vector(&corners[end], centre);
        if !cross2(&start_ray, &end_ray).is_positive() {
            return Err("blind_pocket_compact_corner_order_invalid");
        }
        let arc = &arcs[side];
        for joint in (0..arc.len()).step_by(2) {
            let point = &arc[joint];
            if point == &corners[start] || point == &corners[end] {
                continue;
            }
            let ray = radial_vector(point, centre);
            if !cross2(&start_ray, &ray).is_positive() || !cross2(&ray, &end_ray).is_positive() {
                return Err("blind_pocket_compact_circle_sweep_not_simple");
            }
        }
    }
    // Four successive positive corner turns are all strictly below pi.
    // Their sum is a positive multiple of 2pi and less than 4pi, hence it is
    // exactly 2pi. Together with the per-span strict angular monotonicity and
    // the exact wedge membership above, the boundary has degree one.
    Ok(())
}

fn radial_vector(point: &H2, centre: &[Q; 2]) -> [Q; 2] {
    [
        &point[0] - &centre[0] * &point[2],
        &point[1] - &centre[1] * &point[2],
    ]
}

fn cross2(first: &[Q; 2], second: &[Q; 2]) -> Q {
    &first[0] * &second[1] - &first[1] * &second[0]
}

fn homogeneous_circle_identity(piece: &[H2], centre_x: &Q, centre_y: &Q, radius: &Q) -> bool {
    if piece.len() < 2 {
        return false;
    }
    let degree = piece.len() - 1;
    let scalar = |coordinate: &dyn Fn(&H2) -> Q| {
        TensorBernstein::new([degree, 0, 0], piece.iter().map(coordinate).collect())
    };
    let (Ok(x), Ok(y), Ok(w)) = (
        scalar(&|h| &h[0] - centre_x * &h[2]),
        scalar(&|h| &h[1] - centre_y * &h[2]),
        scalar(&|h| radius * &h[2]),
    ) else {
        return false;
    };
    let (Ok(xx), Ok(yy), Ok(ww)) = (x.product(&x), y.product(&y), w.product(&w)) else {
        return false;
    };
    xx.values
        .iter()
        .zip(&yy.values)
        .zip(&ww.values)
        .all(|((x, y), w)| x + y == *w)
}

fn coons_cell(
    bottom: &[H2],
    top: &[H2],
    left: &[H2],
    right: &[H2],
    u: [&Q; 2],
    v: [&Q; 2],
    corners: [&H2; 4],
) -> Result<Vec<H2>> {
    if [bottom, top, left, right]
        .iter()
        .any(|curve| curve.len() != 3)
    {
        return Err("blind_pocket_compact_cell_boundary_invalid");
    }
    let half = Q::new(1.into(), 2.into());
    let mut net = Vec::with_capacity(9);
    for i in 0..3 {
        let u = u[0] + (u[1] - u[0]) * &half * Q::from_integer(i.into());
        for j in 0..3 {
            let v = v[0] + (v[1] - v[0]) * &half * Q::from_integer(j.into());
            let mut value = [Q::zero(), Q::zero(), Q::zero()];
            for axis in 0..3 {
                value[axis] = (&Q::one() - &v) * &bottom[i][axis]
                    + &v * &top[i][axis]
                    + (&Q::one() - &u) * &left[j][axis]
                    + &u * &right[j][axis];
                let blend = (&Q::one() - &u) * (&Q::one() - &v) * &corners[0][axis]
                    + &u * (&Q::one() - &v) * &corners[1][axis]
                    + (&Q::one() - &u) * &v * &corners[3][axis]
                    + &u * &v * &corners[2][axis];
                value[axis] -= blend;
            }
            net.push(value);
        }
    }
    Ok(net)
}

fn compact_cell_corners(i: usize, j: usize, nu: usize, nv: usize) -> Vec<[bool; 2]> {
    let mut corners = Vec::with_capacity(1);
    if i == 0 && j == 0 {
        corners.push([false, false]);
    }
    if i == 0 && j + 1 == nv {
        corners.push([false, true]);
    }
    if i + 1 == nu && j == 0 {
        corners.push([true, false]);
    }
    if i + 1 == nu && j + 1 == nv {
        corners.push([true, true]);
    }
    corners
}

fn certify_compact_cell(
    net: &[H2],
    singular: &[[bool; 2]],
) -> std::result::Result<(), CompactFailure> {
    let weights = net.iter().map(|point| point[2].clone()).collect::<Vec<_>>();
    match crate::section_patches::jacobian::certify_scalar_positive([2, 2], &weights) {
        crate::section_patches::jacobian::CertificateStatus::Certified => {}
        crate::section_patches::jacobian::CertificateStatus::Negative => {
            return Err(CompactFailure::Candidate(
                "blind_pocket_compact_weight_negative",
            ));
        }
        crate::section_patches::jacobian::CertificateStatus::Indeterminate => {
            return Err(CompactFailure::Candidate(
                "blind_pocket_compact_weight_indeterminate",
            ));
        }
    }
    let homogeneous = net.iter().cloned().collect::<Vec<_>>();
    match crate::section_patches::jacobian::certify_with_corners([2, 2], &homogeneous, singular) {
        crate::section_patches::jacobian::CertificateStatus::Certified => Ok(()),
        crate::section_patches::jacobian::CertificateStatus::Negative => Err(
            CompactFailure::Candidate("blind_pocket_compact_jacobian_negative"),
        ),
        crate::section_patches::jacobian::CertificateStatus::Indeterminate => Err(
            CompactFailure::Candidate("blind_pocket_compact_jacobian_indeterminate"),
        ),
    }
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
