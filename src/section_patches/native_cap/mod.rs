//! Embedded cap treatment of a native body (no recipe, no planner).
//!
//! Input: an existing `NurbsBody`, the design feature of one contour's wall
//! and the cap side, an operation. Output: a candidate body in which only
//! the parents of the treatment support are edited; every other parent is
//! returned unchanged (same data, not rebuilt).
//!
//! Construction, on each support parent (a vertical extrusion of a planar
//! polynomial section, read from its own controls):
//!
//! - the homogeneous displacement field `W D` (per unit offset) and the
//!   localization `S = W sigma` are fixed on the parent's four sides from
//!   the treated contour and extended inside by Coons interpolation of the
//!   control nets. Straight sides interpolate the endpoint motions
//!   linearly (see `selective` for free ends and bounded normal lengths).
//!   A circular arc moves concentrically, `W D = s (X - c W) / rho`
//!   (same degree and weights; centre and radius detected exactly from the
//!   piece's own controls). Elsewhere they interpolate the node values
//!   linearly (zero at nodes off the contour);
//! - in the treatment span `t` of height `b` next to the cap the map is
//!   `(X q + W Dx p, Y q + W Dy p, W q z_l + S (h - q z_l), W q)` with the
//!   profile `delta = p / q`, `z_f = h / q` and the linear height `z_l`: on
//!   protected sides (`D = sigma = 0`) it is the original linear map up to
//!   the gauge `q`, so neighbours are untouched;
//! - every Bézier cell of the edited parents is certified exactly
//!   (`jacobian3`), with zeros admitted only on declared rails: the fillet
//!   contact rail (treated wall at the cap, and cell corners on the contour
//!   at the cap), and vertical rails above section corners where the planar
//!   Jacobian already vanishes (D4).
//!
//! Qualified class (refused otherwise, explicitly): straight pieces with
//! rational unit normals or certified partial offsets, circular arcs with rational centre and radius
//! (a corner between an arc and another piece must be tangent); support
//! parents whose free span next to the cap is a linear extrusion (each
//! vertical column with its own planar weight) with C0 Bézier knots. Polynomial
//! spline offsets require a certified approximation.

mod compact_selector;
mod contour;
mod floor;
pub(super) use floor::chamfer_pocket_floor;
mod continuation;
pub(super) mod junction;
pub(super) mod passage;
mod selective;
pub(super) use selective::expand_chain;
mod spans;
mod unequal;

use super::caps::sizes;
use super::jacobian3::{self, Rail};
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_volume::{rational, NurbsVolume};
use contour::{cross, fit_curves, node_field, side_row, sub, treated_pieces, Extrusion, P};
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;

/// The walls of one contour (by their design feature) and the cap side.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NativeCapSelection {
    pub wall_feature: String,
    pub upper: bool,
}

/// An accepted embedded edit.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCapEdit {
    pub body: NurbsBody,
    /// Edited parents (the treatment support), in body order.
    pub changed: Vec<String>,
    /// Interfaces between an edited parent and an unchanged one.
    pub protected_interfaces: usize,
    /// Bézier cells certified exactly.
    pub certified_cells: usize,
}

pub(super) const WALLS: [&str; 4] = ["lateral", "through_wall", "pocket_wall", "blind_wall"];

/// Edit the support parents of a cap treatment of one contour.
pub fn edit_cap(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    edit_cap_with(
        body,
        selection,
        operation,
        None,
        &[],
        false,
        Default::default(),
    )
}

pub(super) fn turn_cap(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    use crate::constraint_system::Ratio;
    let mut b = body.clone();
    for link in &body.interfaces {
        for r in [&link.first, &link.second] {
            if r.axis != 0 {
                continue;
            }
            for t in r.domain[0] {
                if t != Ratio::zero() && t != Ratio::one() {
                    let p = b
                        .parents
                        .iter_mut()
                        .find(|p| p.id == r.parent_id)
                        .ok_or("turn_parent")?;
                    *p = p.insert_knot(1, t, 1).map_err(|_| "turn_knot")?;
                }
            }
        }
    }
    edit_cap_with(
        &b,
        selection,
        operation,
        None,
        &[],
        true,
        Default::default(),
    )
}

/// Strict CAD-to-analysis transaction. Return no candidate if its exact
/// temporary map plan is unavailable in the requested budget. This does
/// not certify boundary conditions, stiffness conditioning or a solve.
pub fn edit_cap_for_analysis(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    budget: usize,
) -> Result<(
    NativeCapEdit,
    Vec<crate::nurbs_body::map_class::CertifiedSpan>,
)> {
    let candidate = edit_cap(body, selection, operation)?;
    let plan = candidate.body.certified_spans(budget)?;
    Ok((candidate, plan))
}

/// An accepted compact-support edit (S4.3 pilot) and, per edited parent,
/// the parameter axes along which its fields are banded.
#[derive(Clone, Debug, PartialEq)]
pub struct CompactCapEdit {
    pub edit: NativeCapEdit,
    pub banded: BTreeMap<String, [bool; 2]>,
}

pub use compact_selector::{
    edit_cap_compact_auto, AutoCompactCapEdit, CompactBandAttempt, CompactBandSelectionError,
};

/// Experimental (S4.3 pilot, opt-in; the default `edit_cap` is unchanged):
/// the same cap edit with displacement and localization fields of compact
/// parametric support.
///
/// Along an axis of a support parent that no treated side runs along, the
/// parent is first refined exactly (C0 knots at `band` and `1 - band`), so
/// the side data of the sides crossing that axis vanish on every span that
/// does not end on the treated contour, and the Coons blending along that
/// axis uses the hats `max(0, 1 - s / band)` from each end instead of
/// `1 - s`. Treated sides are never split, so the treated surfaces keep the
/// qualified parametrization. Outside the bands the fields are exactly
/// zero, and there the edited map is the original extrusion (up to the
/// height gauge `q(w)` of the treatment span).
pub fn edit_cap_compact(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    band: &Q,
) -> Result<CompactCapEdit> {
    let half = Q::new(1.into(), 2.into());
    if !band.is_positive() || band >= &half {
        return Err("native_cap_band_outside_open_half");
    }
    let support = support_axes(body, selection)?;
    let mut refined = body.clone();
    for parent in refined.parents.iter_mut() {
        let Some(axes) = support.get(&parent.id) else {
            continue;
        };
        for axis in (0..2).filter(|&a| axes[a]) {
            for value in [band.clone(), Q::one() - band] {
                let knot = crate::nurbs_body::geometry::stored(&value)
                    .map_err(|_| "native_cap_band_not_storable")?;
                *parent = parent
                    .insert_knot(axis, knot, parent.degrees[axis])
                    .map_err(|_| "native_cap_band_refinement")?;
            }
        }
    }
    refined.validate_structure()?;
    let mut edit = edit_cap_with(
        &refined,
        selection,
        operation,
        Some((band, &support)),
        &[],
        false,
        Default::default(),
    )?;
    // Every parent that differs from the input (refined ones included).
    edit.changed = edit
        .body
        .parents
        .iter()
        .zip(&body.parents)
        .filter(|(a, b)| a != b)
        .map(|(a, _)| a.id.clone())
        .collect();
    Ok(CompactCapEdit {
        edit,
        banded: support,
    })
}

/// Support parents of a cap edit (at the cap, with a boundary node on the
/// treated contour) and their banded axes (no treated side along them).
fn support_axes(
    body: &NurbsBody,
    selection: &NativeCapSelection,
) -> Result<BTreeMap<String, [bool; 2]>> {
    let pieces = treated_pieces(body, &selection.wall_feature, selection.upper)?;
    let nodes = node_field(&pieces)?;
    let cap_z = pieces[0].cap.clone();
    let mut out = BTreeMap::new();
    for parent in &body.parents {
        let Ok(e) = Extrusion::read(parent) else {
            continue;
        };
        if e.z[usize::from(selection.upper)] != cap_z {
            continue;
        }
        let touches = (0..2).any(|fixed| {
            [false, true].iter().any(|&side| {
                (0..e.breaks[1 - fixed].len()).any(|m| {
                    nodes.contains_key(&e.side_point(fixed, side, e.node_index(1 - fixed, m)))
                })
            })
        });
        let treated: Vec<usize> = pieces
            .iter()
            .filter(|p| p.parent == parent.id)
            .map(|p| p.axis)
            .collect();
        if touches || !treated.is_empty() {
            // A treated side at fixed axis f runs along 1 - f.
            let axes = std::array::from_fn(|a| !treated.contains(&(1 - a)));
            out.insert(parent.id.clone(), axes);
        }
    }
    Ok(out)
}

pub(super) fn edit_selected(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    ids: &[String],
) -> Result<NativeCapEdit> {
    edit_cap_with(
        body,
        selection,
        operation,
        None,
        ids,
        false,
        Default::default(),
    )
}

pub(super) fn edit_incident(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    ids: &[String],
    links: &[(String, [String; 2])],
) -> Result<NativeCapEdit> {
    edit_cap_with(
        body,
        selection,
        operation,
        None,
        ids,
        false,
        Joint { links, depth: None },
    )
}

#[derive(Default, Clone, Copy)]
struct Joint<'a> {
    links: &'a [(String, [String; 2])],
    depth: Option<&'a Q>,
}

/// A bevel which starts inside a round would cut its rational meridian
/// at a generally irrational parameter. Reuse the two-radius gauge with
/// the bevel height as the inner depth. At that rational knot H(d)=d.
/// The first pass certifies the round fit. The second uses actual height
/// throughout and keeps the bevel planar.
pub(super) fn short_bevel(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    round: (EdgeOperation, &[String]),
    bevel: (EdgeOperation, &[String]),
    links: &[(String, [String; 2])],
) -> Result<NurbsBody> {
    let depth = sizes(bevel.0)?[1].clone();
    let build = |body: &NurbsBody, (op, ids): (EdgeOperation, &[String])| {
        edit_cap_with(
            body,
            selection,
            op,
            None,
            ids,
            false,
            Joint {
                links,
                depth: Some(&depth),
            },
        )
    };
    let first = build(body, round)?;
    Ok(build(&first.body, bevel)?.body)
}

fn edit_cap_with(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    band: Option<(&Q, &BTreeMap<String, [bool; 2]>)>,
    ids: &[String],
    turns: bool,
    joint: Joint<'_>,
) -> Result<NativeCapEdit> {
    let attempt =
        |budget| cap_candidate(body, selection, operation, band, ids, turns, joint, budget);
    let first = attempt(FitBudget::Original);
    if turns || !matches!(first, Err("native_cap_exceeds_native_integers")) {
        return first;
    }
    let retry = attempt(FitBudget::Compact);
    if ids.is_empty() && matches!(retry, Err("native_cap_exceeds_native_integers")) {
        attempt(FitBudget::Shared)
    } else {
        retry
    }
}

#[derive(Clone, Copy, PartialEq)]
enum FitBudget {
    Original,
    Compact,
    Shared,
}

/// A common denominator with no extra prime factors when restricting
/// an already fitted strip at dyadic breaks.
fn dyadic_grid(minimum: &Q) -> Q {
    let mut n = Q::one();
    while &n < minimum {
        n *= Q::from_integer(2.into());
    }
    n
}

fn cap_candidate(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    band: Option<(&Q, &BTreeMap<String, [bool; 2]>)>,
    ids: &[String],
    turns: bool,
    joint: Joint<'_>,
    budget: FitBudget,
) -> Result<NativeCapEdit> {
    let compact = budget != FitBudget::Original;
    let links = joint.links;
    let upper = selection.upper;
    let [a, b] = sizes(operation)?;
    // Certified direction bound of curve pieces for an offset of `a`.
    let eps = super::caps::approx() / &a;
    let prior = continuation::physical_chamfer(body, selection, operation, ids);
    let (already, small) = match joint.depth {
        None => prior?,
        Some(depth) => match (operation, prior) {
            (EdgeOperation::Fillet { .. }, Ok((false, None))) if depth < &b => {
                (false, Some(depth.clone()))
            }
            (EdgeOperation::Chamfer { .. }, Err("partial_cap_chamfer_inside_fillet"))
                if depth == &b =>
            {
                (true, None)
            }
            _ => return Err("partial_cap_incompatible_meridians"),
        },
    };
    // A fitted normal belongs to a complete contour, a shared meridian
    // to the entire pair of different radii. Retry the whole support so
    // two neighbours can never choose their traces independently.
    if compact && small.is_none() && !ids.is_empty() {
        return Err("native_cap_exceeds_native_integers");
    }
    let mut pieces = treated_pieces(body, &selection.wall_feature, upper)?;
    let motion = if ids.is_empty() {
        selective::Motion {
            nodes: node_field(&pieces)?,
            ..Default::default()
        }
    } else {
        selective::select(&mut pieces, ids, &a, &eps, links)?
    };
    if already
        && (!motion.bounded.is_empty()
            || !motion.graph.is_empty()
            || body.boundary_regions.iter().any(|r| {
                r.feature == selection.wall_feature
                    && r.metadata
                        .field("offset_approximation")
                        .and_then(|o| o.field("method"))
                        .and_then(Json::text)
                        .is_ok_and(|s| {
                            matches!(s, "enclosed_line_normal" | "certified_graph_offset")
                        })
            }))
    {
        return Err("partial_cap_bounded_mixed_profiles");
    }
    let mut nodes = motion.nodes;
    let mut shared_grid = None;
    if compact && small.is_none() {
        // The fit is certified per segment, but its endpoints belong to
        // all incident segments. Use one lattice for the entire contour.
        // Leave exact line and arc constraints alone.
        if !pieces
            .iter()
            .all(|p| matches!(p.kind, contour::Kind::Curve { .. }))
        {
            return Err("native_cap_exceeds_native_integers");
        }
        // Use the smallest common denominator giving a grid step <= eps/2.
        // Rounding up to a power of two can introduce extra factors into
        // the primitive net shared by the fitted curve and the exact strip.
        let mut scale = (Q::from_integer(2.into()) / &eps).ceil();
        // If that failed too, put the nodes AND the elevated handles
        // on a common dyadic lattice. Separate denominators can overflow
        // when combined with the weight of an earlier end treatment.
        if budget == FitBudget::Shared {
            scale = dyadic_grid(&scale);
            shared_grid = Some(scale.clone());
        }
        for d in nodes.values_mut().flatten() {
            *d = crate::exact::vector::compact_coordinate(&(&*d * &scale), &scale, &eps)? / &scale;
        }
    }
    if pieces.iter().any(|piece| {
        piece
            .available_height
            .as_ref()
            .is_some_and(|height| &b >= height)
    }) {
        return Err("native_cap_blind_floor_clearance");
    }
    // The treatment must fit in the layer of every treated wall (checked
    // before any curve fit: the geometric reason, cheaply).
    for piece in &pieces {
        let parent = body
            .parents
            .iter()
            .find(|p| p.id == piece.parent)
            .ok_or("native_cap_unknown_parent")?;
        let e = Extrusion::read(parent)?;
        if &e.z[1] - &e.z[0] <= b {
            return Err("native_cap_treatment_exceeds_layer");
        }
    }
    let graph = !motion.graph.is_empty();
    let fits = if graph {
        motion.graph
    } else {
        fit_curves(&pieces, &nodes, &eps, turns)?
    };
    let treated: BTreeMap<String, Vec<(usize, bool)>> =
        pieces.iter().fold(BTreeMap::new(), |mut m, piece| {
            let e: &mut Vec<(usize, bool)> = m.entry(piece.parent.clone()).or_default();
            if !e.contains(&(piece.axis, piece.upper)) {
                e.push((piece.axis, piece.upper));
            }
            m
        });
    // Support: parents at the cap with a boundary node on the treated
    // contour.
    let cap_z = pieces[0].cap.clone();
    let mut support = Vec::new();
    for parent in &body.parents {
        let Ok(e) = Extrusion::read(parent) else {
            // Not qualified: refused if it touches the contour at the cap (a
            // control on a node), never skipped silently.
            let touches = parent.controls.iter().any(|c| {
                c[3] != 0
                    && Q::new(c[2].into(), c[3].into()) == cap_z
                    && nodes.contains_key(&[
                        Q::new(c[0].into(), c[3].into()),
                        Q::new(c[1].into(), c[3].into()),
                    ])
            });
            if touches || treated.contains_key(&parent.id) {
                return Err("native_cap_support_parent_unsupported");
            }
            continue;
        };
        if e.z[usize::from(upper)] != cap_z {
            continue;
        }
        let touches = (0..2).any(|fixed| {
            [false, true].iter().any(|&side| {
                let free = 1 - fixed;
                (0..e.breaks[free].len())
                    .any(|m| nodes.contains_key(&e.side_point(fixed, side, e.node_index(free, m))))
            })
        });
        if touches || treated.contains_key(&parent.id) {
            support.push(e);
        }
    }
    let mut earlier = earlier_fillets(body, upper);
    for (profile, pair) in links {
        let tag = if upper { "end" } else { "start" };
        let paired = body.boundary_regions.iter().any(|r| {
            r.feature == selection.wall_feature
                && r.lineage.field("role").and_then(Json::text) == Ok("cap_fillet")
                && r.lineage
                    .field("sketch_entity_id")
                    .and_then(Json::text)
                    .is_ok_and(|id| pair.iter().any(|e| e == id))
                && r.metadata
                    .field("contact_rails")
                    .and_then(|r| r.field("cap"))
                    .and_then(Json::text)
                    == Ok(tag)
        });
        if paired {
            for p in pieces.iter().filter(|p| p.entity.as_ref() == Some(profile)) {
                earlier.nodes.extend([p.a.clone(), p.b.clone()]);
                earlier.sides.entry(p.parent.clone()).or_default().push((
                    p.axis,
                    p.upper,
                    p.range.clone(),
                ));
            }
        }
    }
    let meridian = small
        .as_ref()
        .map(|r| unequal::Meridian::new(upper, r, &b, compact))
        .transpose()?;
    let mut edited: BTreeMap<String, NurbsVolume> = BTreeMap::new();
    let mut splits: BTreeMap<String, Split> = BTreeMap::new();
    let mut certified_cells = 0;
    for e in support {
        // Exact degree elevation along a side carrying fitted directions to
        // their degree (interfaces with unchanged neighbours are compared
        // on common elevations).
        // Degrees in u, v high enough for the intrinsic side data (weight
        // degree + 2 on every side).
        let mut target = e.parent.degrees;
        for fixed in 0..2 {
            for side in [false, true] {
                let need = contour::side_degree_needed(&e, fixed, side);
                target[1 - fixed] = target[1 - fixed].max(need);
            }
        }
        for ((parent, axis, _, _), d) in &fits {
            if parent == &e.parent.id {
                target[1 - axis] = target[1 - axis].max(d.len() - 1);
            }
        }
        let e = if target != e.parent.degrees {
            let mut elevated = e.parent.clone();
            for (axis, &degree) in target.iter().enumerate() {
                if elevated.degrees[axis] < degree {
                    elevated = elevated
                        .elevate_degree(axis, degree)
                        .map_err(|_| "native_cap_elevation")?;
                }
            }
            Extrusion::read(&elevated)?
        } else {
            e
        };
        let z_cap = &e.z[usize::from(upper)];
        let z_split = if upper { z_cap - &b } else { z_cap + &b };
        if (upper && z_split < e.z[0]) || (!upper && z_split > e.z[1]) {
            return Err("native_cap_treatment_exceeds_layer");
        }
        let w_split = e.w_of(&z_split);
        // Treatments from the opposite cap: the run of treated spans at the
        // other end must stay outside the new interval.
        let spans = e.w_breaks.len() - 1;
        let opposite = if upper {
            let run = e.plain_spans.iter().take_while(|p| !**p).count();
            e.w_breaks[run] > w_split
        } else {
            let run = e.plain_spans.iter().rev().take_while(|p| !**p).count();
            e.w_breaks[spans - run] < w_split
        };
        if opposite {
            return Err("native_cap_treatments_overlap");
        }
        let e = spans::split_at(e, &w_split)?;
        let e = if let Some(profile) = &meridian {
            profile.prepare(e)?
        } else {
            e
        };
        let banded = band.and_then(|(b, axes)| axes.get(&e.parent.id).map(|a| (b, *a)));
        let mut field = coons_field(&e, &nodes, &pieces, &fits, banded)?;
        if turns {
            turn_field(&e, body, &mut field);
        }
        let fillet_sides = treated.get(&e.parent.id).cloned().unwrap_or_default();
        let rails = Rails {
            fillet: matches!(operation, EdgeOperation::Fillet { .. }),
            sides: &fillet_sides,
            nodes: &nodes,
            earlier_sides: earlier
                .sides
                .get(&e.parent.id)
                .map(Vec::as_slice)
                .unwrap_or(&[]),
            earlier_nodes: &earlier.nodes,
        };
        let candidate = |field: &[[Q; 3]]| {
            let map = spans::compose(
                &e,
                field,
                upper,
                operation,
                &w_split,
                already,
                meridian.as_ref(),
            )?;
            let count = certify_parent(&e, &map.volume, &rails, upper, &map.range)?;
            Ok((map, count))
        };
        // Preserve previously certified parametrizations on replay. A
        // four-wall fillet can flatten the axial derivative across the cap
        // when the localization field is constant. Release interior rows
        // only, keeping both profile ends and all side traces exact.
        let (composed, count) = match candidate(&field) {
            Err(err @ "native_cap_exceeds_native_integers") if !graph && !fits.is_empty() => {
                let compact = contour::compact_fits(&e, &pieces, &fits, &eps, shared_grid.as_ref())
                    .map_err(|_| err)?;
                let mut reduced = coons_field(&e, &nodes, &pieces, &compact, banded)?;
                if turns {
                    turn_field(&e, body, &mut reduced);
                }
                candidate(&reduced)?
            }
            Err("native_cap_cell_inconclusive") if rails.fillet && rails.sides.len() == 4 => {
                let [nu, nv, _] = e.parent.shape;
                for i in 1..nu - 1 {
                    for j in 1..nv - 1 {
                        field[i * nv + j][2] /= Q::from_integer(2.into());
                    }
                }
                candidate(&field)?
            }
            result => result?,
        };
        certified_cells += count;
        splits.insert(
            e.parent.id.clone(),
            Split {
                w: Some(composed.w_split),
                range: composed.range,
            },
        );
        edited.insert(e.parent.id.clone(), composed.volume);
    }
    // The candidate body: edited parents replaced in place.
    let mut out = body.clone();
    for parent in &mut out.parents {
        if let Some(v) = edited.remove(&parent.id) {
            *parent = v;
        }
    }
    let approximated: BTreeMap<_, _> = pieces
        .iter()
        .filter_map(|p| {
            let method = if graph {
                "certified_graph_offset"
            } else if matches!(p.kind, contour::Kind::Curve { .. }) {
                "certified_normal_fit"
            } else if motion.bounded.contains(&p.a) || motion.bounded.contains(&p.b) {
                "enclosed_line_normal"
            } else {
                return None;
            };
            Some(((p.parent.clone(), p.axis, p.upper), method))
        })
        .collect();
    out.boundary_regions = regions(
        body,
        &selection.wall_feature,
        &splits,
        &approximated,
        small.is_some(),
        ids,
        upper,
        operation,
    )?;
    out.validate_structure()?;
    let changed: Vec<String> = out
        .parents
        .iter()
        .zip(&body.parents)
        .filter(|(a, b)| a != b)
        .map(|(a, _)| a.id.clone())
        .collect();
    let changed_set: BTreeSet<&String> = changed.iter().collect();
    let protected_interfaces = out
        .interfaces
        .iter()
        .filter(|i| {
            changed_set.contains(&i.first.parent_id) != changed_set.contains(&i.second.parent_id)
        })
        .count();
    Ok(NativeCapEdit {
        body: out,
        changed,
        protected_interfaces,
        certified_cells,
    })
}

/// Bézier breaks in `u` and `v` of a parent that is a plain extrusion of one
/// section on every `w` span (untouched by any cap treatment).
pub(in crate::section_patches) fn untreated_breaks(parent: &NurbsVolume) -> Result<[Vec<Q>; 2]> {
    let e = Extrusion::read(parent)?;
    if e.plain_spans.iter().all(|&p| p) {
        Ok(e.breaks)
    } else {
        Err("through_cut_parent_treated")
    }
}

/// The plain reading of a layer parent: Bézier breaks in `u` and `v`, the
/// first control index along `w` of a plain span (a linear extrusion of one
/// section), and the extrusion heights `z(0)`, `z(1)` of its affine height
/// map.
pub(in crate::section_patches) struct PlainReading {
    pub(in crate::section_patches) breaks: [Vec<Q>; 2],
    pub(in crate::section_patches) plain_control: usize,
    pub(in crate::section_patches) heights: [Q; 2],
}

pub(in crate::section_patches) fn plain_reading(parent: &NurbsVolume) -> Result<PlainReading> {
    let e = Extrusion::read(parent)?;
    Ok(PlainReading {
        plain_control: e.plain * parent.degrees[2],
        heights: [e.z_of(&Q::zero()), e.z_of(&Q::one())],
        breaks: e.breaks,
    })
}

/// Where a treatment cut the free span of a parent.
struct Split {
    /// The new w knot (None: the treatment fills the free span).
    w: Option<Q>,
    /// The free span's w range.
    range: [Q; 2],
}

/// Zero sets admitted by the certificate of an edited parent at the cap.
struct Rails<'a> {
    /// The new treatment is a fillet.
    fillet: bool,
    /// Sides of this parent on the new treated contour.
    sides: &'a [(usize, bool)],
    /// Nodes of the new treated contour (planar section points).
    nodes: &'a BTreeMap<P, P>,
    /// Sides of this parent carrying an earlier fillet of this cap, with
    /// their range along the side.
    earlier_sides: &'a [(usize, bool, [Q; 2])],
    /// Ends of earlier fillet contact curves of this cap (section points).
    earlier_nodes: &'a BTreeSet<P>,
}

/// Earlier fillets of the cap: their sides per parent and contact ends.
struct Earlier {
    sides: BTreeMap<String, Vec<(usize, bool, [Q; 2])>>,
    nodes: BTreeSet<P>,
}

fn earlier_fillets(body: &NurbsBody, upper: bool) -> Earlier {
    let tag = if upper { "end" } else { "start" };
    let mut out = Earlier {
        sides: BTreeMap::new(),
        nodes: BTreeSet::new(),
    };
    for region in &body.boundary_regions {
        let role = region.lineage.field("role").and_then(Json::text).ok();
        let cap = region
            .metadata
            .field("contact_rails")
            .and_then(|r| r.field("cap"))
            .and_then(Json::text)
            .ok();
        if role != Some("cap_fillet") || cap != Some(tag) {
            continue;
        }
        let r = &region.region;
        if r.axis > 1 {
            continue;
        }
        let range = r.domain[0].clone().map(rational);
        out.sides
            .entry(r.parent_id.clone())
            .or_default()
            .push((r.axis, r.upper, range.clone()));
        let Some(Ok(e)) = body
            .parents
            .iter()
            .find(|p| p.id == r.parent_id)
            .map(Extrusion::read)
        else {
            continue;
        };
        let free = 1 - r.axis;
        for (m, t) in e.breaks[free].iter().enumerate() {
            if &range[0] <= t && t <= &range[1] {
                out.nodes
                    .insert(e.side_point(r.axis, r.upper, e.node_index(free, m)));
            }
        }
    }
    out
}

/// `(W Dx, W Dy, W sigma)` at every planar control: the bilinearly blended
/// Coons extension of the homogeneous side data (exact on control nets at
/// the Greville parameters).
fn coons_field(
    e: &Extrusion,
    nodes: &BTreeMap<P, P>,
    pieces: &[contour::Piece],
    fits: &contour::Fits,
    band: Option<(&Q, [bool; 2])>,
) -> Result<Vec<[Q; 3]>> {
    let rows = [
        side_row(e, nodes, pieces, 1, false, fits)?,
        side_row(e, nodes, pieces, 1, true, fits)?,
        side_row(e, nodes, pieces, 0, false, fits)?,
        side_row(e, nodes, pieces, 0, true, fits)?,
    ];
    let (us, vs) = (e.params(0), e.params(1));
    let ni = us.len() - 1;
    let (c00, c10, c01, c11) = (&rows[0][0], &rows[0][ni], &rows[1][0], &rows[1][ni]);
    let mut out = Vec::with_capacity(us.len() * vs.len());
    // Blending from each side: `1 - s` (global) or the hat
    // `max(0, 1 - s / band)` (compact; exact on the control nets because the
    // parent has C0 knots at `band` and `1 - band`).
    let hat = |axis: usize, s: Q| -> Q {
        match band {
            Some((b, axes)) if axes[axis] => {
                let h = Q::one() - s / b;
                if h.is_positive() {
                    h
                } else {
                    Q::zero()
                }
            }
            _ => Q::one() - s,
        }
    };
    for (i, u) in us.iter().enumerate() {
        for (j, v) in vs.iter().enumerate() {
            let (b0, b1, l0, l1) = (&rows[0][i], &rows[1][i], &rows[2][j], &rows[3][j]);
            let (iu, u1) = (hat(0, u.clone()), hat(0, Q::one() - u));
            let (iv, v1) = (hat(1, v.clone()), hat(1, Q::one() - v));
            out.push(std::array::from_fn(|k| {
                &iv * &b0[k] + &v1 * &b1[k] + &iu * &l0[k] + &u1 * &l1[k]
                    - (&iu * &iv * &c00[k]
                        + &u1 * &iv * &c10[k]
                        + &iu * &v1 * &c01[k]
                        + &u1 * &v1 * &c11[k])
            }));
        }
    }
    Ok(out)
}

/// Certify the Bézier cells of the treatment interval of an edited parent
/// (spans outside it are copied exactly and keep their certificates).
fn certify_parent(
    e: &Extrusion,
    volume: &NurbsVolume,
    rails: &Rails<'_>,
    upper: bool,
    range: &[Q; 2],
) -> Result<usize> {
    let cells = volume
        .extract_bezier()
        .map_err(|_| "native_cap_cell_extraction")?;
    let last = [e.parent.shape[0] - 1, e.parent.shape[1] - 1];
    let (us, vs) = (e.params(0), e.params(1));
    let mut count = 0;
    for cell in &cells {
        let dom: [[Q; 2]; 3] = cell.domain.clone().map(|[a, b]| [rational(a), rational(b)]);
        if dom[2][0] < range[0] || dom[2][1] > range[1] {
            continue;
        }
        let mut admitted: Vec<Rail> = Vec::new();
        let corner = |hu: bool, hv: bool| -> Option<(usize, usize)> {
            let (su, sv) = (&dom[0][usize::from(hu)], &dom[1][usize::from(hv)]);
            Some((
                us.iter().position(|x| x == su)?,
                vs.iter().position(|x| x == sv)?,
            ))
        };
        let cap_end = if upper {
            dom[2][1] == range[1]
        } else {
            dom[2][0] == range[0]
        };
        if cap_end {
            // Fillet contact rails at the cap: treated walls, and cell
            // corners on a fillet contour (ends of a neighbour's rail).
            let mut sides: Vec<(usize, bool, Option<&[Q; 2]>)> = Vec::new();
            if rails.fillet {
                sides.extend(rails.sides.iter().map(|&(a, u)| (a, u, None)));
            }
            sides.extend(
                rails
                    .earlier_sides
                    .iter()
                    .map(|(a, u, r)| (*a, *u, Some(r))),
            );
            for (axis, side_upper, along) in sides {
                let at = if side_upper {
                    dom[axis][1].is_one()
                } else {
                    dom[axis][0].is_zero()
                };
                let inside = along.is_none_or(|r| {
                    let free = &dom[1 - axis];
                    r[0] <= free[0] && free[1] <= r[1]
                });
                if at && inside {
                    let mut rail: Rail = [None; 3];
                    rail[axis] = Some(side_upper);
                    rail[2] = Some(upper);
                    admitted.push(rail);
                }
            }
            for hu in [false, true] {
                for hv in [false, true] {
                    let Some((i, j)) = corner(hu, hv) else {
                        continue;
                    };
                    let p = e.point(i, j);
                    if (rails.fillet && rails.nodes.contains_key(&p))
                        || rails.earlier_nodes.contains(&p)
                    {
                        admitted.push([Some(hu), Some(hv), Some(upper)]);
                    }
                }
            }
        }
        // Vertical rails above flat section corners (planar Jacobian zero).
        for hu in [false, true] {
            for hv in [false, true] {
                let Some((i, j)) = corner(hu, hv) else {
                    continue;
                };
                let ni = if hu {
                    i.checked_sub(1)
                } else {
                    (i < last[0]).then_some(i + 1)
                };
                let nj = if hv {
                    j.checked_sub(1)
                } else {
                    (j < last[1]).then_some(j + 1)
                };
                let (Some(ni), Some(nj)) = (ni, nj) else {
                    continue;
                };
                let c = e.point(i, j);
                if cross(&sub(&e.point(ni, j), &c), &sub(&e.point(i, nj), &c)).is_zero() {
                    admitted.push([Some(hu), Some(hv), None]);
                }
            }
        }
        match jacobian3::cap_verdict(cell.block.degrees, &cell.block.controls, &admitted) {
            jacobian3::Verdict::Certified => {}
            // An exact negative Jacobian: the map folds (a fixed partition
            // cannot carry this treatment with this extension).
            jacobian3::Verdict::Negative(_) => return Err("native_cap_cell_folds"),
            jacobian3::Verdict::Inconclusive => return Err("native_cap_cell_inconclusive"),
        }
        count += 1;
    }
    Ok(count)
}

/// Treated wall regions split at the treatment height inside the free span:
/// wall and treatment surface (with its contact rails recorded).
fn regions(
    body: &NurbsBody,
    feature: &str,
    splits: &BTreeMap<String, Split>,
    approximated: &BTreeMap<(String, usize, bool), &str>,
    unequal: bool,
    ids: &[String],
    upper: bool,
    operation: EdgeOperation,
) -> Result<Vec<DesignBoundaryRegion>> {
    let role = match operation {
        EdgeOperation::Fillet { .. } => "cap_fillet",
        EdgeOperation::Chamfer { .. } => "cap_chamfer",
    };
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        let wall = region
            .lineage
            .field("role")
            .and_then(Json::text)
            .ok()
            .is_some_and(|r| WALLS.contains(&r));
        let split = splits.get(&region.region.parent_id);
        let (Some(split), true) = (
            split,
            region.feature == feature
                && wall
                && (ids.is_empty()
                    || region
                        .lineage
                        .field("sketch_entity_id")
                        .and_then(Json::text)
                        .is_ok_and(|id| ids.iter().any(|e| e == id))),
        ) else {
            out.push(region.clone());
            continue;
        };
        let [a, b] = region.region.domain[1].clone().map(rational);
        // Only the part of the region inside the free span is treated.
        if b <= split.range[0] || a >= split.range[1] {
            out.push(region.clone());
            continue;
        }
        let mut treatment = region.clone();
        if let Json::Object(f) = &mut treatment.lineage {
            f.insert("role".into(), Json::String(role.into()));
        }
        let rails = object([
            (
                "cap",
                Json::String(if upper { "end" } else { "start" }.into()),
            ),
            (
                "wall",
                Json::String(if upper { "below" } else { "above" }.into()),
            ),
        ]);
        if let Json::Object(f) = &mut treatment.metadata {
            f.insert("contact_rails".into(), rails);
            // A curve's treatment surface is a certified approximation:
            // method and bound (AGENTS 4), as in the history path.
            let r = &region.region;
            let method = if unequal {
                Some("common_depth_bernstein_residual")
            } else {
                approximated
                    .get(&(r.parent_id.clone(), r.axis, r.upper))
                    .copied()
            };
            if let Some(method) = method {
                let bound = crate::tolerance::APPROX;
                f.insert(
                    "offset_approximation".into(),
                    object([
                        ("method", Json::String(method.into())),
                        (
                            "bound_mm",
                            Json::Array(vec![
                                Json::Number(bound.numerator.to_string()),
                                Json::Number(bound.denominator.to_string()),
                            ]),
                        ),
                    ]),
                );
            }
        }
        match &split.w {
            Some(w) if &a < w && w < &b => {
                let w = crate::nurbs_body::geometry::stored(w)?;
                let mut plain = region.clone();
                if upper {
                    plain.region.domain[1][1] = w.clone();
                    treatment.region.domain[1][0] = w;
                    out.push(plain);
                    out.push(treatment);
                } else {
                    treatment.region.domain[1][1] = w.clone();
                    plain.region.domain[1][0] = w;
                    out.push(treatment);
                    out.push(plain);
                }
            }
            _ => out.push(treatment),
        }
    }
    Ok(out)
}

// At a projection turn the two half walls meet the same unsplit strip.
// Use the same quadratic trace on each side of the T. Its middle control
// overshoots the tip displacement, directing the seam into material. The
// adjacent interior control opens the angular sector without changing
// any boundary. This is only a proposal, checked by certify_parent.
fn turn_field(e: &Extrusion, body: &NurbsBody, field: &mut [[Q; 3]]) {
    let [nu, nv, _] = e.parent.shape;

    let dv = e.parent.degrees[1];
    if dv == 2 {
        for i in [0, nu - 1] {
            if !body.interfaces.iter().any(|link| {
                [(&link.first, &link.second), (&link.second, &link.first)]
                    .iter()
                    .any(|(a, b)| {
                        a.parent_id == e.parent.id
                            && a.axis == 0
                            && a.upper == (i != 0)
                            && a.domain[0] != b.domain[0]
                    })
            }) {
                continue;
            }
            for j in (0..nv - 1).step_by(dv) {
                let k = i * nv + j;
                for l in [0, 2] {
                    if field[k + l][2].is_zero() || !field[k + 2 - l][2].is_zero() {
                        continue;
                    }
                    let d = field[k + l][0].clone();
                    if d.is_zero() {
                        continue;
                    }
                    field[k + 1][0] = &d * Q::new(3.into(), 2.into());
                    let neighbor = if i == 0 { 1 } else { nu - 2 };
                    if nv == 3 && (i == 0) == d.is_negative() {
                        field[neighbor * nv + j + 1][0] = d * Q::new(5.into(), 4.into());
                    }
                }
            }
        }
    }
}
