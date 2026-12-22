//! Local through hole in one untreated parent of a native body (S4, first
//! operator; no recipe, no planner, no Boolean).
//!
//! Admitted class: a circle (rational centre and radius, exact on the
//! quantized host input) whose closed disk lies inside the section of one
//! parent that is a plain extrusion on every span (no earlier treatment
//! moved its map), spanning the body's whole height in one layer. The
//! containment is proven exactly: an interior point of the parent's section
//! lies in the open disk, and every side piece of the section is strictly
//! outside the closed disk (Bernstein sign certificate). Only that parent
//! is replaced, by four ruled patches between its own sides (same
//! parametrization, exact) and the circle; every other parent is returned
//! unchanged. The new hole wall is a design region of its own feature, so
//! `edit_cap` treats its edges like any contour.
//!
//! Refusals (atomic, the input is not modified): `through_cut_radius`,
//! `through_cut_centre_not_in_material`, `through_cut_parent_treated` (the
//! map of the parent was moved by a treatment: no sub-box keeps the
//! original extrusion map there, see `tests/s4_isolation_witness.rs`),
//! `through_cut_parent_not_plain`, `through_cut_crosses_parent_boundary`
//! (exact witness), `through_cut_clearance_inconclusive`,
//! `through_cut_spans_layers`, `through_cut_embedded_edge`,
//! `through_cut_corners_not_around_hole`, `through_cut_side_not_visible`
//! (a side of the parent is not seen from the centre in one sweep),
//! `through_cut_arc_split`, `through_cut_cell_not_certified`,
//! `through_cut_split_cap_region`, `through_cut_parent_name_taken`,
//! `through_cut_coefficients_exceed_storage`.
//!
//! Specification: `docs/capabilities/through-cut-untreated-parent.md`.

mod blind;
mod isolate;
mod ring;
mod subregion;

pub use blind::{
    blind_pocket, blind_pocket_with_mode, BlindPocketEdit, CircularBlindPocket, PocketConstruction,
    PocketConstructionMode, PocketEntry, PocketFrame,
};
pub(in crate::section_patches) use blind::{
    local_volume as localize_pocket_volume, validate_frame as validate_pocket_frame,
    world_volume as worldize_pocket_volume,
};
pub use isolate::SlabSplit;

use super::jacobian::{circle_clearance, Clearance};
use crate::constraint_system::Ratio;
use crate::exact::bezier::Q;
use crate::incidence::Orientation;
use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::nurbs_volume::{rational, NurbsVolume};
use num_traits::{Signed, ToPrimitive};
use ring::{RingPatch, Section};

type Result<T> = std::result::Result<T, &'static str>;

/// A circular through hole requested on a native body.
#[derive(Clone, Debug, PartialEq)]
pub struct ThroughCut {
    /// Recipe id of the new contour (design feature `feature/<id>/wall`).
    pub contour: String,
    /// Operation id and sketch entity id (lineage of the new wall).
    pub operation_id: String,
    pub entity: String,
    pub centre: [Q; 2],
    pub radius: Q,
}

/// An accepted local through cut.
#[derive(Clone, Debug, PartialEq)]
pub struct ThroughCutEdit {
    pub body: NurbsBody,
    /// The parent replaced (deleted).
    pub replaced: String,
    /// The parents created in its place, in body order.
    pub created: Vec<String>,
    /// Among `created`: exact restrictions of the replaced parent (a
    /// persistent split made for the hole when its section is not
    /// star-shaped from the centre; empty when the ring fills the parent).
    pub restricted: Vec<String>,
    /// Bézier cells of the new parents certified exactly (planar Jacobian).
    pub certified_cells: usize,
    /// When the circle lies in a treated parent: the persistent split that
    /// isolated a slab proven to carry the original extrusion map
    /// (experimental, S4.3 pilot; the slab is then `replaced`).
    pub split: Option<SlabSplit>,
}

impl ThroughCut {
    pub(super) fn validate_source(&self) -> Result<()> {
        for id in [&self.contour, &self.operation_id, &self.entity] {
            crate::face_profile_lineage::validate_identity(id)?;
        }
        Ok(())
    }
}

/// Cut a circular through hole inside one untreated parent.
pub fn through_cut(body: &NurbsBody, cut: &ThroughCut) -> Result<ThroughCutEdit> {
    if !cut.radius.is_positive() {
        return Err("through_cut_radius");
    }
    cut.validate_source()?;
    let wall = format!("feature/{}/wall", cut.contour);
    if body.boundary_regions.iter().any(|face| {
        face.feature == wall
            || face.lineage.field("operation_id").and_then(Json::text) == Ok(&cut.operation_id)
    }) {
        return Err("duplicate_through_cut_source");
    }
    let (index, inside) = locate(body, cut)?;
    let (isolated, index, split) = match super::native_cap::untreated_breaks(&body.parents[index]) {
        Ok(_) => (None, index, None),
        Err("through_cut_parent_treated") => {
            let (b, i, s) = isolate::isolate(body, index, cut, inside)?;
            (Some(b), i, Some(s))
        }
        Err(_) => return Err("through_cut_parent_not_plain"),
    };
    let body = isolated.as_ref().unwrap_or(body);
    let parent = &body.parents[index];
    let breaks = super::native_cap::untreated_breaks(parent)?;
    let (section, heights) = section(parent, breaks)?;
    for piece in section.boundary() {
        match circle_clearance(&piece, &cut.centre, &cut.radius) {
            Clearance::Outside => {}
            Clearance::Meets => return Err("through_cut_crosses_parent_boundary"),
            Clearance::Inconclusive => return Err("through_cut_clearance_inconclusive"),
        }
    }
    let on_parent = |r: &BoundaryRegion| r.parent_id == parent.id;
    if body.interfaces.iter().any(|i| {
        (on_parent(&i.first) && i.first.axis == 2) || (on_parent(&i.second) && i.second.axis == 2)
    }) {
        return Err("through_cut_spans_layers");
    }
    if body
        .embedded_edges
        .iter()
        .any(|e| e.segments.iter().any(|s| s.parent_id == parent.id))
    {
        return Err("through_cut_embedded_edge");
    }
    let ring_ids: Vec<String> = (0..4)
        .map(|k| format!("{}.{}.s{k}", parent.id, cut.contour))
        .collect();
    let patches = match ring::ring(&section, &cut.centre, &cut.radius) {
        Ok(patches) => patches,
        Err(e) if RING_REFUSALS.contains(&e) => {
            return in_subregion(body, index, cut, &ring_ids, split)
                .map_err(|other| other.unwrap_or(e));
        }
        Err(e) => return Err(e),
    };
    let ids = ring_ids;
    if body.parents.iter().any(|p| ids.contains(&p.id)) {
        return Err("through_cut_parent_name_taken");
    }
    let volumes = patches
        .iter()
        .zip(&ids)
        .map(|(p, id)| volume(id, p, parent, &heights))
        .collect::<Result<Vec<_>>>()?;
    let mut out = body.clone();
    out.parents.splice(index..=index, volumes);
    out.interfaces = interfaces(body, &parent.id, &ids);
    out.boundary_regions = regions(body, &parent.id, &ids, cut)?;
    out.validate_structure()?;
    Ok(ThroughCutEdit {
        body: out,
        replaced: parent.id.clone(),
        created: ids,
        restricted: Vec::new(),
        certified_cells: patches.iter().map(|p| p.cells).sum(),
        split,
    })
}

/// Refusals of the ring construction in the whole parent that an exact
/// sub-box may avoid (the section is not star-shaped from the centre, or a
/// ruled cell does not certify).
const RING_REFUSALS: [&str; 4] = [
    "through_cut_side_not_visible",
    "through_cut_cell_not_certified",
    "through_cut_corners_not_around_hole",
    "through_cut_arc_split",
];

/// The ring in an exact sub-box of the parent (`subregion`). `Err(None)`:
/// no candidate box gave a ring (the caller reports the whole-parent
/// refusal); `Err(Some(e))`: a refusal of its own (integer capacity).
fn in_subregion(
    body: &NurbsBody,
    index: usize,
    cut: &ThroughCut,
    ring_ids: &[String],
    split: Option<SlabSplit>,
) -> std::result::Result<ThroughCutEdit, Option<&'static str>> {
    use subregion::{candidates, restrict, ring_in, surrounding, ParamBox, Piece};
    let parent = &body.parents[index];
    let q = interior_point(parent, cut).ok_or(None)?;
    let start = q.map(|r| f(&rational(r)));
    let qq = q.map(rational);
    let mut capacity = false;
    for b in candidates(parent, cut, start) {
        if !(0..2).all(|a| b.lo[a] < qq[a] && qq[a] < b.hi[a]) {
            continue;
        }
        let sub = match restrict(parent, format!("{}.{}.box", parent.id, cut.contour), &b) {
            Ok(sub) => sub,
            Err(e) => {
                capacity |= e == "through_cut_coefficients_exceed_storage";
                continue;
            }
        };
        let (patches, heights) = match ring_in(&sub, cut) {
            Ok(r) => r,
            Err(e) => {
                capacity |= e == "through_cut_coefficients_exceed_storage";
                continue;
            }
        };
        let rects: Vec<ParamBox> = surrounding(&b);
        let restricted: Vec<String> = (0..rects.len())
            .map(|n| format!("{}.{}.r{n}", parent.id, cut.contour))
            .collect();
        let mut pieces: Vec<Piece> = rects
            .iter()
            .zip(&restricted)
            .map(|(rect, id)| Piece {
                id: id.clone(),
                rect: rect.clone(),
                ring: None,
            })
            .collect();
        pieces.extend(ring_ids.iter().enumerate().map(|(k, id)| Piece {
            id: id.clone(),
            rect: b.clone(),
            ring: Some(k),
        }));
        let built = (|| -> Result<ThroughCutEdit> {
            if body
                .parents
                .iter()
                .any(|p| pieces.iter().any(|piece| piece.id == p.id))
            {
                return Err("through_cut_parent_name_taken");
            }
            let mut volumes = rects
                .iter()
                .zip(&restricted)
                .map(|(rect, id)| restrict(parent, id.clone(), rect))
                .collect::<Result<Vec<_>>>()?;
            for (p, id) in patches.iter().zip(ring_ids) {
                volumes.push(volume(id, p, &sub, &heights)?);
            }
            let mut out = body.clone();
            out.parents.splice(index..=index, volumes);
            out.interfaces = subregion::interfaces(body, &parent.id, &pieces, ring_ids)?;
            out.boundary_regions = subregion::regions(body, &parent.id, &pieces)?;
            out.boundary_regions.extend(wall_regions(ring_ids, cut));
            out.validate_structure()?;
            let mut created = restricted.clone();
            created.extend(ring_ids.iter().cloned());
            Ok(ThroughCutEdit {
                body: out,
                replaced: parent.id.clone(),
                created,
                restricted: restricted.clone(),
                split: split.clone(),
                certified_cells: patches.iter().map(|p| p.cells).sum(),
            })
        })();
        match built {
            Ok(edit) => return Ok(edit),
            Err(e) => {
                capacity |= e == "through_cut_coefficients_exceed_storage";
                if e == "through_cut_parent_name_taken" || e == "through_cut_interface_layout" {
                    return Err(Some(e));
                }
            }
        }
    }
    Err(capacity.then_some("through_cut_coefficients_exceed_storage"))
}

fn ratio(x: f64) -> Ratio {
    let scale = 1i128 << 40;
    Ratio::new((x * scale as f64).round() as i128, scale).expect("nonzero denominator")
}

fn f(q: &Q) -> f64 {
    q.to_f64().unwrap_or(f64::NAN)
}

/// Floating damped Newton inversion of the section map at `w = 0` from a
/// grid of seeds in every Bézier cell (selection only); returns a parameter
/// whose exact image lies in the open disk.
fn interior_point(parent: &NurbsVolume, cut: &ThroughCut) -> Option<[Ratio; 2]> {
    let distinct = |axis: usize| {
        let mut k: Vec<f64> = parent.knots[axis]
            .iter()
            .map(|r| f(&rational(*r)))
            .collect();
        k.dedup();
        k
    };
    let (ku, kv) = (distinct(0), distinct(1));
    let fractions = [0.1, 0.3, 0.5, 0.7, 0.9];
    let mut seeds = Vec::new();
    for u in ku.windows(2) {
        for v in kv.windows(2) {
            for a in fractions {
                for b in fractions {
                    seeds.push([u[0] + a * (u[1] - u[0]), v[0] + b * (v[1] - v[0])]);
                }
            }
        }
    }
    let [cx, cy] = [f(&cut.centre[0]), f(&cut.centre[1])];
    let radius = f(&cut.radius);
    let eps = 1e-9;
    let inside = |q: [Ratio; 2]| -> Option<bool> {
        let e = parent.evaluate([q[0], q[1], Ratio::zero()]).ok()?;
        let d = [&e.point[0] - &cut.centre[0], &e.point[1] - &cut.centre[1]];
        Some(&d[0] * &d[0] + &d[1] * &d[1] < &cut.radius * &cut.radius)
    };
    // Residual and Jacobian at a parameter (clamped to the domain).
    let eval = |at: [f64; 2]| -> Option<([f64; 2], [[f64; 2]; 2])> {
        let q = at.map(|x| ratio(x.clamp(0.0, 1.0)));
        let e = parent.evaluate([q[0], q[1], Ratio::zero()]).ok()?;
        Some((
            [f(&e.point[0]) - cx, f(&e.point[1]) - cy],
            [
                [f(&e.derivatives[0][0]), f(&e.derivatives[1][0])],
                [f(&e.derivatives[0][1]), f(&e.derivatives[1][1])],
            ],
        ))
    };
    let norm = |r: [f64; 2]| r[0].hypot(r[1]);
    for mut at in seeds {
        let Some((mut r, mut j)) = eval(at) else {
            continue;
        };
        for _ in 0..40 {
            if norm(r) < radius / 2.0 && at.iter().all(|x| *x > eps && *x < 1.0 - eps) {
                let q = at.map(ratio);
                if inside(q) == Some(true) {
                    return Some(q);
                }
            }
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if det == 0.0 || !det.is_finite() {
                break;
            }
            let step = [
                (r[0] * j[1][1] - r[1] * j[0][1]) / det,
                (j[0][0] * r[1] - j[1][0] * r[0]) / det,
            ];
            // Backtracking: halve the step until the residual decreases.
            let mut t = 1.0;
            let mut next = None;
            while t > 1e-4 {
                let cand = [
                    (at[0] - t * step[0]).clamp(0.0, 1.0),
                    (at[1] - t * step[1]).clamp(0.0, 1.0),
                ];
                if let Some((rc, jc)) = eval(cand) {
                    if norm(rc) < norm(r) {
                        next = Some((cand, rc, jc));
                        break;
                    }
                }
                t /= 2.0;
            }
            let Some((cand, rc, jc)) = next else {
                break;
            };
            (at, r, j) = (cand, rc, jc);
        }
    }
    None
}

/// The parent whose section has an interior point in the open disk.
fn locate(body: &NurbsBody, cut: &ThroughCut) -> Result<(usize, [Ratio; 2])> {
    body.parents
        .iter()
        .enumerate()
        .find_map(|(i, p)| interior_point(p, cut).map(|q| (i, q)))
        .ok_or("through_cut_centre_not_in_material")
}

/// The planar section of a plain parent and the heights of its `w` controls.
fn section(parent: &NurbsVolume, breaks: [Vec<Q>; 2]) -> Result<(Section, Vec<Q>)> {
    let [su, sv, sw] = parent.shape;
    let at = |i: usize, j: usize, l: usize| parent.controls[(i * sv + j) * sw + l];
    let q = |v: i64| Q::from_integer(v.into());
    let net = (0..su)
        .flat_map(|i| (0..sv).map(move |j| (i, j)))
        .map(|(i, j)| {
            let h = at(i, j, 0);
            [q(h[0]), q(h[1]), q(h[3])]
        })
        .collect();
    let heights = (0..sw)
        .map(|l| {
            let h = at(0, 0, l);
            Q::new(h[2].into(), h[3].into())
        })
        .collect();
    Ok((
        Section {
            degrees: [parent.degrees[0], parent.degrees[1]],
            breaks,
            shape: [su, sv],
            net,
        },
        heights,
    ))
}

/// The extruded parent of a ring patch: same `w` degree, knots and heights
/// as the replaced parent.
fn volume(id: &str, patch: &RingPatch, parent: &NurbsVolume, heights: &[Q]) -> Result<NurbsVolume> {
    let [su, sv] = patch.shape;
    let sw = parent.shape[2];
    let mut controls = Vec::with_capacity(su * sv * sw);
    for h in &patch.net {
        for z in heights {
            controls.push([h[0].clone(), h[1].clone(), &h[2] * z, h[2].clone()]);
        }
    }
    let knots = [
        super::native::knots(&patch.breaks[0], patch.degrees[0])?,
        super::native::knots(&patch.breaks[1], patch.degrees[1])?,
        parent.knots[2].clone(),
    ];
    NurbsVolume::from_exact(
        id.to_owned(),
        [patch.degrees[0], patch.degrees[1], parent.degrees[2]],
        knots,
        [su, sv, sw],
        &controls,
    )
    .map_err(|_| "through_cut_coefficients_exceed_storage")
}

/// Side index of a parent side region: 0 `v = 0`, 1 `u = 1`, 2 `v = 1`,
/// 3 `u = 0`.
fn side_of(r: &BoundaryRegion) -> usize {
    side_of_pair((r.axis, r.upper))
}

fn unit() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}

fn side(id: &str, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: id.to_owned(),
        axis,
        upper,
        domain: [unit(), unit()],
    }
}

/// Interfaces of the replaced parent moved to the patch owning that side
/// (same side, domain and orientation), plus the four corner lines.
fn interfaces(body: &NurbsBody, replaced: &str, ids: &[String]) -> Vec<VolumeInterface> {
    let moved = |r: &BoundaryRegion| {
        let mut r = r.clone();
        if r.parent_id == replaced {
            r.parent_id = ids[side_of(&r)].clone();
        }
        r
    };
    let mut out: Vec<VolumeInterface> = body
        .interfaces
        .iter()
        .map(|i| VolumeInterface {
            first: moved(&i.first),
            second: moved(&i.second),
            orientation: i.orientation.clone(),
        })
        .collect();
    out.extend(corner_lines(ids));
    out
}

/// Side index of a `(axis, upper)` pair (as `side_of`).
fn side_of_pair(side: (usize, bool)) -> usize {
    match side {
        (1, false) => 0,
        (0, true) => 1,
        (1, true) => 2,
        _ => 3,
    }
}

/// Corner line k between ring patch k-1 and patch k; both run from the
/// corner to the circle, or opposite (flip).
fn corner_lines(ids: &[String]) -> Vec<VolumeInterface> {
    let mut out = Vec::new();
    let lines = [
        ((0, 0, false), (3, 1, false), false),
        ((0, 0, true), (1, 1, false), true),
        ((1, 1, true), (2, 0, true), false),
        ((2, 0, false), (3, 1, true), true),
    ];
    for ((a, axis_a, upper_a), (b, axis_b, upper_b), flip) in lines {
        out.push(VolumeInterface {
            first: side(&ids[a], axis_a, upper_a),
            second: side(&ids[b], axis_b, upper_b),
            orientation: Orientation {
                swap: false,
                flip_first: flip,
                flip_second: false,
            },
        });
    }
    out
}

/// Regions of the replaced parent moved to the patches (a cap region to
/// every patch), plus the wall of the new hole.
fn regions(
    body: &NurbsBody,
    replaced: &str,
    ids: &[String],
    cut: &ThroughCut,
) -> Result<Vec<DesignBoundaryRegion>> {
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        if region.region.parent_id != replaced {
            out.push(region.clone());
            continue;
        }
        if region.region.axis == 2 {
            if region.region.domain != [unit(), unit()] {
                return Err("through_cut_split_cap_region");
            }
            for id in ids {
                let mut r = region.clone();
                r.region.parent_id = id.clone();
                out.push(r);
            }
        } else {
            let mut r = region.clone();
            r.region.parent_id = ids[side_of(&region.region)].clone();
            out.push(r);
        }
    }
    out.extend(wall_regions(ids, cut));
    Ok(out)
}

/// The wall of the new hole: the inner side of each ring patch.
fn wall_regions(ids: &[String], cut: &ThroughCut) -> Vec<DesignBoundaryRegion> {
    let mut out = Vec::new();
    let lineage = object([
        ("operation_id", Json::String(cut.operation_id.clone())),
        ("role", Json::String("through_wall".into())),
        ("sketch_entity_id", Json::String(cut.entity.clone())),
    ]);
    // Inner sides: opposite the outer side of each patch.
    for (k, (axis, upper)) in [(1, true), (0, false), (1, false), (0, true)]
        .into_iter()
        .enumerate()
    {
        out.push(DesignBoundaryRegion {
            region: side(&ids[k], axis, upper),
            feature: format!("feature/{}/wall", cut.contour),
            lineage: lineage.clone(),
            metadata: object([]),
        });
    }
    out
}
