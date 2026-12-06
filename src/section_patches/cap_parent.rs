//! Assemble disjoint cap treatments as spans of the existing layer parent.

use super::caps::{sizes, CapTreatment};
use super::coons::CoonsPatch;
use super::geometry::H;
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::{elevate, Q};
use crate::nurbs_volume::NurbsVolume;
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;
type Treatment<'a> = (&'a CoonsPatch, &'a CapTreatment);
type Elevate = dyn Fn([usize; 2], &[H], [usize; 2]) -> Result<Vec<H>>;
type Knots = dyn Fn(&[Q], usize) -> Result<Vec<crate::constraint_system::Ratio>>;

/// A cap interval is measured in physical height, independently of the
/// pre-existing layer containing it.
pub(super) fn interval(z: &[Q; 2], cap: &CapTreatment) -> Result<[Q; 2]> {
    let b = sizes(cap.operation)?[1].clone();
    if &z[1] - &z[0] < b {
        return Err("cap_treatment_crosses_layer");
    }
    Ok(if cap.upper {
        [&z[1] - b, z[1].clone()]
    } else {
        [z[0].clone(), &z[0] + b]
    })
}

/// Homogeneous profile rows: weight, displacement numerator, height
/// numerator. Both profiles have weight one where they meet the unchanged
/// middle. In particular the lower fillet is the reversed upper profile,
/// not a profile ending at weight two followed by weight-one controls.
fn profile(z: &[Q; 2], cap: Option<&CapTreatment>, degree: usize) -> Result<Vec<[Q; 3]>> {
    let one = Q::one();
    let zero = Q::zero();
    let two = Q::from_integer(2.into());
    let rows = match cap {
        None => vec![
            [one.clone(), zero.clone(), z[0].clone()],
            [one, zero, z[1].clone()],
        ],
        Some(cap) => {
            let a = sizes(cap.operation)?[0].clone();
            match (cap.operation, cap.upper) {
                (EdgeOperation::Fillet { .. }, true) => vec![
                    [one.clone(), zero.clone(), z[0].clone()],
                    [one, zero, z[1].clone()],
                    [two.clone(), &two * a, &two * &z[1]],
                ],
                (EdgeOperation::Fillet { .. }, false) => vec![
                    [two.clone(), &two * a, &two * &z[0]],
                    [one.clone(), zero.clone(), z[0].clone()],
                    [one, zero, z[1].clone()],
                ],
                (EdgeOperation::Chamfer { .. }, true) => {
                    vec![[one.clone(), zero, z[0].clone()], [one, a, z[1].clone()]]
                }
                (EdgeOperation::Chamfer { .. }, false) => {
                    vec![[one.clone(), a, z[0].clone()], [one, zero, z[1].clone()]]
                }
            }
        }
    };
    elevate(&rows, degree)
}

/// Ordered nonoverlapping physical intervals, with the original extrusion
/// between the lower and upper treatment whenever that interval is nonempty.
fn spans(z: &[Q; 2], treatments: &[Treatment<'_>]) -> Result<Vec<([Q; 2], Option<usize>)>> {
    let mut order = (0..treatments.len()).collect::<Vec<_>>();
    order.sort_by_key(|&i| treatments[i].1.upper);
    let mut out = Vec::new();
    let mut start = z[0].clone();
    for i in order {
        let range = interval(z, treatments[i].1)?;
        if range[0] < start {
            return Err("cap_treatment_layers_overlap");
        }
        if start < range[0] {
            out.push(([start, range[0].clone()], None));
        }
        start = range[1].clone();
        out.push((range, Some(i)));
    }
    if start < z[1] {
        out.push(([start, z[1].clone()], None));
    }
    Ok(out)
}

/// Common planar basis for the original map and each cap's displacement.
fn grids(
    base: &CoonsPatch,
    treatments: &[Treatment<'_>],
    target: [usize; 2],
    elevate: &Elevate,
) -> Result<Vec<(H, Vec<H>)>> {
    let [pu, pv] = target;
    let (nu, nv) = (base.u_breaks.len() - 1, base.v_breaks.len() - 1);
    let sv = pv * nv + 1;
    let mut grid = vec![None; (pu * nu + 1) * sv];
    for (c, (degree, net)) in base.nets.iter().enumerate() {
        let e0 = elevate(*degree, net, target)?;
        let moved = treatments
            .iter()
            .map(|(patch, cap)| {
                let (d, n) = &patch.nets[c];
                Ok((elevate(*d, n, target)?, sizes(cap.operation)?[0].clone()))
            })
            .collect::<Result<Vec<_>>>()?;
        for i in 0..=pu {
            for j in 0..=pv {
                let k = i * (pv + 1) + j;
                let mut directions = Vec::new();
                for (e1, a) in &moved {
                    if e0[k][2] != e1[k][2] {
                        return Err("cap_treatment_weights_changed");
                    }
                    directions.push([
                        (&e1[k][0] - &e0[k][0]) / a,
                        (&e1[k][1] - &e0[k][1]) / a,
                        Q::zero(),
                    ]);
                }
                let value = (e0[k].clone(), directions);
                let slot = &mut grid[((c / nv) * pu + i) * sv + (c % nv) * pv + j];
                if slot.as_ref().is_some_and(|old| old != &value) {
                    return Err("section_patches_cells_not_conforming");
                }
                *slot = Some(value);
            }
        }
    }
    grid.into_iter()
        .map(|v| v.ok_or("section_patches_incomplete_net"))
        .collect()
}

/// One parent, including both cap treatments when their physical supports
/// are disjoint. The unchanged span has the original linear height map.
pub(crate) fn parent(
    id: String,
    base: &CoonsPatch,
    treatments: &[Treatment<'_>],
    z: &[Q; 2],
    at_least: [usize; 2],
    elevate: &Elevate,
    knots: &Knots,
) -> Result<NurbsVolume> {
    for (moved, _) in treatments {
        if base.nets.len() != moved.nets.len()
            || base.u_breaks != moved.u_breaks
            || base.v_breaks != moved.v_breaks
        {
            return Err("cap_treatment_layout_changed");
        }
        certify_sections(base, moved, elevate)?;
    }
    let degree_of = |k: usize| {
        std::iter::once(base)
            .chain(treatments.iter().map(|(p, _)| *p))
            .flat_map(|p| &p.nets)
            .map(|(d, _)| d[k])
            .max()
            .unwrap_or(1)
            .max(at_least[k])
    };
    let (pu, pv) = (degree_of(0), degree_of(1));
    let grid = grids(base, treatments, [pu, pv], elevate)?;
    let pw = if treatments
        .iter()
        .any(|(_, c)| matches!(c.operation, EdgeOperation::Fillet { .. }))
    {
        2
    } else {
        1
    };
    let spans = spans(z, treatments)?;
    let profiles = spans
        .iter()
        .map(|(range, cap)| profile(range, cap.map(|i| treatments[i].1), pw))
        .collect::<Result<Vec<_>>>()?;
    let nw = pw * spans.len() + 1;
    let mut controls = Vec::with_capacity(grid.len() * nw);
    for (h, directions) in &grid {
        for (span, ((_, cap), rows)) in spans.iter().zip(&profiles).enumerate() {
            for [weight, offset, height] in rows.iter().skip(usize::from(span > 0)) {
                let direction = cap.map(|i| &directions[i]);
                controls.push([
                    &h[0] * weight + direction.map_or_else(Q::zero, |d| offset * &d[0]),
                    &h[1] * weight + direction.map_or_else(Q::zero, |d| offset * &d[1]),
                    height * &h[2],
                    &h[2] * weight,
                ]);
            }
        }
    }
    let mut breaks = vec![Q::zero()];
    for (range, _) in &spans {
        breaks.push((&range[1] - &z[0]) / (&z[1] - &z[0]));
    }
    let volume = NurbsVolume {
        id,
        degrees: [pu, pv, pw],
        knots: [
            knots(&base.u_breaks, pu)?,
            knots(&base.v_breaks, pv)?,
            knots(&breaks, pw)?,
        ],
        shape: [
            pu * (base.u_breaks.len() - 1) + 1,
            pv * (base.v_breaks.len() - 1) + 1,
            nw,
        ],
        controls: crate::curved_skeleton::integral_controls(&controls)
            .map_err(|_| "cap_treatment_offset_exceeds_native_integers")?,
    };
    volume
        .validate()
        .map_err(|_| "section_patches_invalid_parent")?;
    Ok(volume)
}

/// Certify every intermediate planar section. Each treatment is confined
/// to its own height span and has monotone height; only the declared cap
/// boundary singularity of a fillet is allowed.
fn certify_sections(base: &CoonsPatch, moved: &CoonsPatch, elevate: &Elevate) -> Result<()> {
    for ((d0, n0), (d1, n1)) in base.nets.iter().zip(&moved.nets) {
        let target = [d0[0].max(d1[0]), d0[1].max(d1[1])];
        let (e0, e1) = (elevate(*d0, n0, target)?, elevate(*d1, n1, target)?);
        let shift: Vec<H> = e0
            .iter()
            .zip(&e1)
            .map(|(a, b)| [&b[0] - &a[0], &b[1] - &a[1], &b[2] - &a[2]])
            .collect();
        let corners = [
            None,
            Some([false, false]),
            Some([false, true]),
            Some([true, false]),
            Some([true, true]),
        ];
        if !corners
            .iter()
            .any(|&c| super::jacobian::certify_family(target, &e0, &shift, c))
        {
            return Err("cap_treatment_uncertified_cell");
        }
    }
    Ok(())
}
