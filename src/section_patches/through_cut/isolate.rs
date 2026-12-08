//! Isolation of a plain slab inside a treated parent (S4.3 pilot).
//!
//! A cap edit with a compact-support field (`edit_cap_compact`) leaves the
//! map of its parents unchanged outside parametric bands. Here this is
//! proven intrinsically from the parent alone: the extrusion `E` of the
//! section read on a plain span (columns constant, affine height `z(w)`) is
//! compared with the parent's map on every Bézier cell of a candidate slab
//! (a run of cells from one end of `u` or `v`, all `w`). The comparison is
//! the exact identity of the cross-multiplied homogeneous polynomials
//! (`H_xy S_w = S_xy H_w` and `H_z = z(w) H_w`), checked on a grid of
//! `degree + 1` distinct values per axis, which proves it. A slab that
//! carries `E` and contains the cut circle (exact clearance from its sides)
//! becomes a parent of its own: the parent is split at the slab's C0 knot
//! line (exact restriction, recorded), the slab stored as the plain
//! extrusion, the rest kept as the exact restriction of the edited map.

use super::super::geometry::H;
use super::super::jacobian::{circle_clearance, Clearance};
use super::super::native_cap::plain_reading;
use super::ring::Section;
use super::ThroughCut;
use crate::constraint_system::Ratio;
use crate::exact::bezier::{evaluate_tensor, Q};
use crate::incidence::Orientation;
use crate::nurbs_body::NurbsBody;
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::nurbs_volume::{rational, NurbsVolume};
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// A persistent split of a treated parent that isolated a plain slab for a
/// cut (provenance of the cut).
#[derive(Clone, Debug, PartialEq)]
pub struct SlabSplit {
    /// The split parent (deleted).
    pub parent: String,
    /// The split axis (0: `u`, 1: `v`) and parameter.
    pub axis: usize,
    pub at: Q,
    /// The exact restriction of the edited map (modified parent).
    pub rest: String,
    /// The plain slab (then replaced by the ring of the cut).
    pub slab: String,
}

fn stored(q: &Q) -> Result<Ratio> {
    crate::nurbs_body::geometry::stored(q)
}

/// The section net of the plain span, `u`-major.
fn section_net(parent: &NurbsVolume, k0: usize) -> Vec<H> {
    let [su, sv, sw] = parent.shape;
    let q = |v: i64| Q::from_integer(v.into());
    (0..su * sv)
        .map(|ij| {
            let h = parent.controls[ij * sw + k0];
            [q(h[0]), q(h[1]), q(h[3])]
        })
        .collect()
}

/// Every Bézier cell of the `(a, b)` column carries the extrusion.
fn column_is_extrusion(
    parent: &NurbsVolume,
    cells: &[crate::nurbs_volume::BezierCellView],
    net: &[H],
    heights: &[Q; 2],
    cell: [usize; 2],
    breaks: &[Vec<Q>; 2],
) -> bool {
    let [pu, pv, pw] = parent.degrees;
    let sv = parent.shape[1];
    let section: Vec<[Q; 3]> = (0..=pu)
        .flat_map(|i| (0..=pv).map(move |j| (i, j)))
        .map(|(i, j)| net[(cell[0] * pu + i) * sv + cell[1] * pv + j].clone())
        .collect();
    let lo = [&breaks[0][cell[0]], &breaks[1][cell[1]]];
    let grid = |n: usize| -> Vec<Q> {
        (1..=n)
            .map(|i| Q::new((i as i64).into(), ((n + 1) as i64).into()))
            .collect()
    };
    let (gu, gv, gw) = (grid(2 * pu + 1), grid(2 * pv + 1), grid(pw + 2));
    for c in cells {
        let dom = c.domain.clone().map(|[a, b]| [rational(a), rational(b)]);
        if &dom[0][0] != lo[0] || &dom[1][0] != lo[1] {
            continue;
        }
        let controls: Vec<[Q; 4]> = c
            .block
            .controls
            .iter()
            .map(|h| h.map(|x| Q::from_integer(x.into())))
            .collect();
        for u in &gu {
            for v in &gv {
                let s = match evaluate_tensor(
                    [pu, pv, 0],
                    &section,
                    &[u.clone(), v.clone(), Q::zero()],
                ) {
                    Ok((s, _)) => s,
                    Err(_) => return false,
                };
                for w in &gw {
                    let Ok((h, _)) = evaluate_tensor(
                        c.block.degrees,
                        &controls,
                        &[u.clone(), v.clone(), w.clone()],
                    ) else {
                        return false;
                    };
                    let wg = &dom[2][0] + (&dom[2][1] - &dom[2][0]) * w;
                    let z = &heights[0] + (&heights[1] - &heights[0]) * wg;
                    if &h[0] * &s[2] != &s[0] * &h[3]
                        || &h[1] * &s[2] != &s[1] * &h[3]
                        || h[2] != &z * &h[3]
                    {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// Renormalized breaks of `[lo, hi]`.
fn renormal(breaks: &[Q], lo: &Q, hi: &Q) -> Vec<Q> {
    breaks
        .iter()
        .filter(|b| *b >= lo && *b <= hi)
        .map(|b| (b - lo) / (hi - lo))
        .collect()
}

/// Isolate a plain slab of the treated parent `index` containing the cut;
/// returns the new body, the slab's index and the split.
pub(super) fn isolate(
    body: &NurbsBody,
    index: usize,
    cut: &ThroughCut,
    inside: [Ratio; 2],
) -> Result<(NurbsBody, usize, SlabSplit)> {
    let parent = &body.parents[index];
    let reading = plain_reading(parent).map_err(|_| "through_cut_parent_treated")?;
    let net = section_net(parent, reading.plain_control);
    let cells = parent
        .extract_bezier()
        .map_err(|_| "through_cut_parent_treated")?;
    let breaks = &reading.breaks;
    let n = [breaks[0].len() - 1, breaks[1].len() - 1];
    let plain: Vec<Vec<bool>> = (0..n[0])
        .map(|a| {
            (0..n[1])
                .map(|b| {
                    column_is_extrusion(parent, &cells, &net, &reading.heights, [a, b], breaks)
                })
                .collect()
        })
        .collect();
    let at = [rational(inside[0]), rational(inside[1])];
    // Candidate slabs, largest first: cells [m, n) or [0, m) along an axis.
    let mut candidates = Vec::new();
    for axis in 0..2 {
        for m in 1..n[axis] {
            for high in [true, false] {
                let size = if high { n[axis] - m } else { m };
                candidates.push((size, axis, m, high));
            }
        }
    }
    candidates.sort_by(|x, y| y.0.cmp(&x.0));
    for (_, axis, m, high) in candidates {
        let range = if high { m..n[axis] } else { 0..m };
        let all_plain = range
            .clone()
            .all(|k| (0..n[1 - axis]).all(|o| if axis == 0 { plain[k][o] } else { plain[o][k] }));
        let c = &breaks[axis][m];
        let contains = if high { &at[axis] > c } else { &at[axis] < c };
        if !all_plain || !contains {
            continue;
        }
        let slab = slab_section(parent, &net, breaks, axis, m, high);
        if slab
            .boundary()
            .iter()
            .any(|p| circle_clearance(p, &cut.centre, &cut.radius) != Clearance::Outside)
        {
            continue;
        }
        return split(body, index, axis, m, high, &reading.heights, &net, breaks);
    }
    Err("through_cut_parent_treated")
}

/// Control index range along `axis` and the parameter range of the slab.
fn slab_range(
    parent: &NurbsVolume,
    axis: usize,
    m: usize,
    high: bool,
) -> std::ops::RangeInclusive<usize> {
    let p = parent.degrees[axis];
    let last = parent.shape[axis] - 1;
    if high {
        m * p..=last
    } else {
        0..=m * p
    }
}

fn slab_section(
    parent: &NurbsVolume,
    net: &[H],
    breaks: &[Vec<Q>; 2],
    axis: usize,
    m: usize,
    high: bool,
) -> Section {
    let sv = parent.shape[1];
    let range = slab_range(parent, axis, m, high);
    let (ri, rj) = if axis == 0 {
        (range.clone(), 0..=sv - 1)
    } else {
        (0..=parent.shape[0] - 1, range.clone())
    };
    let sub: Vec<H> = ri
        .clone()
        .flat_map(|i| rj.clone().map(move |j| (i, j)))
        .map(|(i, j)| net[i * sv + j].clone())
        .collect();
    let c = &breaks[axis][m];
    let (lo, hi) = if high {
        (c.clone(), Q::one())
    } else {
        (Q::zero(), c.clone())
    };
    let mut b = breaks.clone();
    b[axis] = renormal(&breaks[axis], &lo, &hi);
    Section {
        degrees: [parent.degrees[0], parent.degrees[1]],
        breaks: b,
        shape: [ri.count(), rj.count()],
        net: sub,
    }
}

#[allow(clippy::too_many_arguments)]
fn split(
    body: &NurbsBody,
    index: usize,
    axis: usize,
    m: usize,
    high: bool,
    heights: &[Q; 2],
    net: &[H],
    breaks: &[Vec<Q>; 2],
) -> Result<(NurbsBody, usize, SlabSplit)> {
    let parent = &body.parents[index];
    let c = breaks[axis][m].clone();
    let rest_id = format!("{}.rest", parent.id);
    let slab_id = format!("{}.slab", parent.id);
    if body
        .parents
        .iter()
        .any(|p| p.id == rest_id || p.id == slab_id)
    {
        return Err("through_cut_parent_name_taken");
    }
    // The rest: exact restriction of the edited map (C0 knot line).
    let rest_range = slab_range(parent, axis, m, !high);
    let [su, sv, sw] = parent.shape;
    let keep = |i: usize, j: usize| {
        let k = if axis == 0 { i } else { j };
        rest_range.contains(&k)
    };
    let controls: Vec<[i64; 4]> = (0..su)
        .flat_map(|i| (0..sv).map(move |j| (i, j)))
        .filter(|&(i, j)| keep(i, j))
        .flat_map(|(i, j)| (0..sw).map(move |l| (i, j, l)))
        .map(|(i, j, l)| parent.controls[(i * sv + j) * sw + l])
        .collect();
    let (rlo, rhi) = if high {
        (Q::zero(), c.clone())
    } else {
        (c.clone(), Q::one())
    };
    let mut rest_knots = parent.knots.clone();
    rest_knots[axis] =
        super::super::native::knots(&renormal(&breaks[axis], &rlo, &rhi), parent.degrees[axis])?;
    let mut shape = parent.shape;
    shape[axis] = rest_range.count();
    let rest = NurbsVolume {
        id: rest_id.clone(),
        degrees: parent.degrees,
        knots: rest_knots,
        shape,
        controls,
    };
    rest.validate().map_err(|_| "through_cut_split_invalid")?;
    // The slab: the plain extrusion of its section.
    let section = slab_section(parent, net, breaks, axis, m, high);
    let mut q_controls = Vec::new();
    for h in &section.net {
        for z in heights {
            q_controls.push([h[0].clone(), h[1].clone(), &h[2] * z, h[2].clone()]);
        }
    }
    let slab = NurbsVolume::from_exact(
        slab_id.clone(),
        [section.degrees[0], section.degrees[1], 1],
        [
            super::super::native::knots(&section.breaks[0], section.degrees[0])?,
            super::super::native::knots(&section.breaks[1], section.degrees[1])?,
            vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()],
        ],
        [section.shape[0], section.shape[1], 2],
        &q_controls,
    )
    .map_err(|_| "through_cut_coefficients_exceed_storage")?;
    // Low part [0, c], high part [c, 1] along the axis.
    let (low, high_id) = if high {
        (rest_id.clone(), slab_id.clone())
    } else {
        (slab_id.clone(), rest_id.clone())
    };
    let parts = Parts {
        parent: &parent.id,
        axis,
        at: c.clone(),
        low: &low,
        high: &high_id,
    };
    let mut out = body.clone();
    out.parents.splice(index..=index, [rest, slab]);
    let slab_index = index + 1;
    out.boundary_regions = body
        .boundary_regions
        .iter()
        .flat_map(|r| {
            parts
                .region(&r.region)
                .into_iter()
                .map(|region| {
                    let mut r = r.clone();
                    r.region = region;
                    r
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let mut interfaces = Vec::new();
    for i in &body.interfaces {
        interfaces.extend(parts.interface(i)?);
    }
    let unit = [Ratio::zero(), Ratio::one()];
    interfaces.push(VolumeInterface {
        first: BoundaryRegion {
            parent_id: low.clone(),
            axis,
            upper: true,
            domain: [unit, unit],
        },
        second: BoundaryRegion {
            parent_id: high_id.clone(),
            axis,
            upper: false,
            domain: [unit, unit],
        },
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    });
    out.interfaces = interfaces;
    if out
        .embedded_edges
        .iter()
        .any(|e| e.segments.iter().any(|s| s.parent_id == parent.id))
    {
        return Err("through_cut_embedded_edge");
    }
    out.validate_structure()?;
    Ok((
        out,
        slab_index,
        SlabSplit {
            parent: parent.id.clone(),
            axis,
            at: c,
            rest: rest_id,
            slab: slab_id,
        },
    ))
}

/// The two parts of a split parent and the transport of its regions.
struct Parts<'a> {
    parent: &'a str,
    axis: usize,
    at: Q,
    low: &'a str,
    high: &'a str,
}

/// Index of `axis` among the free coordinates of a region of fixed `fixed`.
fn coordinate(fixed: usize, axis: usize) -> Option<usize> {
    (fixed != axis).then(|| {
        (0..3)
            .filter(|&a| a != fixed)
            .position(|a| a == axis)
            .unwrap()
    })
}

impl Parts<'_> {
    /// The region's pieces on the low and high parts (renormalized), with
    /// the normalized split value in the region's comparison domain.
    fn pieces(&self, r: &BoundaryRegion) -> Vec<(BoundaryRegion, [Q; 2])> {
        let Some(k) = coordinate(r.axis, self.axis) else {
            let mut out = r.clone();
            out.parent_id = if r.upper { self.high } else { self.low }.to_owned();
            return vec![(out, [Q::zero(), Q::one()])];
        };
        let [lo, hi] = r.domain[k].map(rational);
        let c = &self.at;
        let mut out = Vec::new();
        let span = &hi - &lo;
        for (part, a, b, (plo, phi)) in [
            (
                self.low,
                lo.clone(),
                hi.clone().min(c.clone()),
                (Q::zero(), c.clone()),
            ),
            (
                self.high,
                lo.clone().max(c.clone()),
                hi.clone(),
                (c.clone(), Q::one()),
            ),
        ] {
            if a >= b {
                continue;
            }
            let mut region = r.clone();
            region.parent_id = part.to_owned();
            let norm = |x: &Q| (x - &plo) / (&phi - &plo);
            region.domain[k] = [stored(&norm(&a)).unwrap(), stored(&norm(&b)).unwrap()];
            out.push((region, [(&a - &lo) / &span, (&b - &lo) / &span]));
        }
        out
    }

    fn region(&self, r: &BoundaryRegion) -> Vec<BoundaryRegion> {
        if r.parent_id != self.parent {
            return vec![r.clone()];
        }
        self.pieces(r).into_iter().map(|(p, _)| p).collect()
    }

    /// An interface of the split parent cut into the interfaces of its
    /// parts; the partner's domain is cut at the corresponding parameter.
    fn interface(&self, i: &VolumeInterface) -> Result<Vec<VolumeInterface>> {
        let mine_first = i.first.parent_id == self.parent;
        let mine_second = i.second.parent_id == self.parent;
        if !mine_first && !mine_second {
            return Ok(vec![i.clone()]);
        }
        let (mine, other) = if mine_first {
            (&i.first, &i.second)
        } else {
            (&i.second, &i.first)
        };
        let o = &i.orientation;
        let k = coordinate(mine.axis, self.axis);
        let mut out = Vec::new();
        for (piece, [s0, s1]) in self.pieces(mine) {
            let mut partner = other.clone();
            if let Some(k) = k {
                // Coordinate of the partner matching coordinate k of mine,
                // and whether it runs backwards.
                let (j, flip) = if mine_first {
                    let j = if o.swap { 1 - k } else { k };
                    (j, if k == 0 { o.flip_first } else { o.flip_second })
                } else {
                    let i1 = if o.swap { 1 - k } else { k };
                    (i1, if i1 == 0 { o.flip_first } else { o.flip_second })
                };
                let [lo, hi] = other.domain[j].map(rational);
                let (a, b) = if flip {
                    (Q::one() - &s1, Q::one() - &s0)
                } else {
                    (s0.clone(), s1.clone())
                };
                partner.domain[j] = [
                    stored(&(&lo + (&hi - &lo) * a))?,
                    stored(&(&lo + (&hi - &lo) * b))?,
                ];
            }
            out.push(if mine_first {
                VolumeInterface {
                    first: piece,
                    second: partner,
                    orientation: o.clone(),
                }
            } else {
                VolumeInterface {
                    first: partner,
                    second: piece,
                    orientation: o.clone(),
                }
            });
        }
        Ok(out)
    }
}
