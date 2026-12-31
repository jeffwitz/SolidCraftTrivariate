//! Few-patch sections without triangulation (owner rule of 2026-12-05).
//!
//! A `sketch_layers_v2` section is cut by straight segments (up to four per
//! hole or pocket contour, one per reentrant outline corner) into simply
//! connected faces. Each face becomes one tensor patch whose four sides are
//! the exact contour and cut pieces (curves stay curves, intermediate
//! corners are C0 joints), mapped by a rational Coons combination and
//! extruded over each z layer. Every Bézier cell of every patch is certified
//! with an exact spatial Jacobian certificate.
//!
//! Phase 1 of `docs/plans/2026-12-05-few-patch-sections.md`: the planner and
//! its certificates. Global coverage is checked by construction of the
//! arrangement (selection uses floating tangents) and is not yet certified;
//! serialization as `native_nurbs_body_v1` parents is phase 2.

mod analysis_caps;
mod cap_parent;
mod caps;
mod circle_contact;
mod circular_rails;
mod compiled_sweep;
mod conforming;
mod connected_blind_pocket;
mod coons;
mod cut_rebuild;
mod cuts;
pub mod dimensions;
mod faces;
pub mod floor_history;
pub mod floor_round;
mod geometry;
mod history;
pub(crate) mod jacobian;
mod jacobian3;
pub use jacobian3::{
    certify_contact_spans, certify_regular_spans, certify_vertex_spans, ContactSpans, SimpleRail,
    SimpleVertex,
};
mod native;
mod native_cap;
mod native_edit_json;
mod native_feature;
mod native_history;
mod offset_fit;
mod orthogonal_crossing;
mod pocket_rim;
mod regular;
pub use regular::{columns, quality, regular_section, search, RegularSection};
pub mod side_exit;
mod sketch_input;
pub mod solidcraft_columns;
mod through_cut;
pub use circle_contact::{left_circle_contacts, CircleContact};
pub use circular_rails::circular_crossing_rails;
mod transverse_profile;
pub use transverse_profile::mixed as mixed_sweep;
pub use transverse_profile::{transverse_profile_cut, transverse_profile_cut_compact};
mod treatments;

pub use caps::CapTreatment;
pub use connected_blind_pocket::blind_pocket_in_connected_body;
pub use history::{
    is_history, CapPick, CornerPick, CornerTarget, PickResolver, PocketFloorPick, SectionHistory,
    TreatmentStep, SCHEMA as HISTORY_SCHEMA,
};
pub(crate) use native::transport_atlas;
pub use native::{
    native_body, native_body_capped, native_body_capped_reported, native_body_conforming,
    native_body_rings, CappedBody,
};
pub use native_cap::{
    edit_cap, edit_cap_compact, edit_cap_compact_auto, edit_cap_for_analysis, AutoCompactCapEdit,
    CompactBandAttempt, CompactBandSelectionError, CompactCapEdit, NativeCapEdit,
    NativeCapSelection,
};
pub use native_feature::{
    allocate_uuid, derived_uuid, identity_json, identity_path, is_reference, reference_from_json,
    reference_json, revision_path, verified_revision, BlindPocketReport, CapReport, CutReport,
    DesignKind, DesignRow, FeatureReference, NativeFeature, FEATURE_SCHEMA, IDENTITY_SCHEMA,
    REFERENCE_SCHEMA,
};
pub use native_history::{
    BlindPocketRequest, EditEngine, NativeEdit, NativeHistory, NativeOperation, NativeRequest,
    PartitionChange, Rebuilt, Source, ThroughCutRequest, TransverseProfileRequest,
};
pub use pocket_rim::edit_blind_pocket_opening_rim;
pub use sketch_input::{
    closed_profile_from_spans, placed_section, section_recipe_from_spans, sketch_arc_spans,
    sketch_quarter_arc,
};
pub use through_cut::{
    blind_pocket, blind_pocket_with_mode, through_cut, BlindPocketEdit, CircularBlindPocket,
    PocketConstruction, PocketConstructionMode, PocketEntry, PocketFrame, SlabSplit, ThroughCut,
    ThroughCutEdit,
};
pub use treatments::{treat_vertex, VertexTreatment};

use crate::curved_skeleton::Sketch;
use crate::exact::bezier::Q;
use crate::json::Json;
pub use crate::spatial_certificate::CertificateStatus;
pub use coons::{CoonsPatch, PatchCell};
pub(crate) use geometry::exact_circle;
use geometry::*;
use num_traits::Zero;

/// A piece of a contour with the design entity it comes from.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Piece {
    pub controls: Vec<H>,
    pub entity: String,
    /// The piece belongs to a treated vertex profile (explicit lineage).
    pub corner_profile: bool,
    /// Source span of the entity and the parameter interval on it, oriented
    /// with the piece (`None` for polygon edges).
    pub source: Option<(usize, [Q; 2])>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Contour {
    pub pieces: Vec<Piece>,
}

// Two straight restrictions of one source span may have a certified
// placement bend. Only use this predicate to propose the partition.
fn common_line(a: (&str, &Option<(usize, [Q; 2])>), b: (&str, &Option<(usize, [Q; 2])>)) -> bool {
    let (Some((i, t)), Some((j, u))) = (a.1, b.1) else {
        return false;
    };
    a.0 == b.0 && i == j && (t.iter().max() == u.iter().min() || u.iter().max() == t.iter().min())
}

fn contour(l: &crate::curved_skeleton::Loop) -> Contour {
    Contour {
        pieces: l
            .spans
            .iter()
            .map(|s| Piece {
                controls: crate::exact::bezier::remove_common_factor(&s.controls),
                entity: s.entity_id.clone(),
                corner_profile: s.corner_profile,
                source: s
                    .source
                    .as_ref()
                    .map(|r| (r.span_index, r.interval.clone())),
            })
            .collect(),
    }
}

impl Contour {
    /// Floating signed area (selection only).
    pub(crate) fn orientation(&self) -> f64 {
        let polyline: Vec<[f64; 2]> = self
            .pieces
            .iter()
            .flat_map(|p| {
                let s = samples(&p.controls, 16);
                s[..s.len() - 1].to_vec()
            })
            .collect();
        let n = polyline.len();
        (0..n)
            .map(|i| {
                let (a, b) = (polyline[i], polyline[(i + 1) % n]);
                a[0] * b[1] - b[0] * a[1]
            })
            .sum()
    }

    fn polyline(&self) -> Vec<[f64; 2]> {
        self.pieces
            .iter()
            .flat_map(|p| {
                let s = samples(&p.controls, 32);
                s[..s.len() - 1].to_vec()
            })
            .collect()
    }
}

/// One patch of one z layer.
#[derive(Clone, Debug)]
pub struct SectionPatch {
    pub face: usize,
    pub z: [Q; 2],
    pub patch: CoonsPatch,
}

#[derive(Clone, Debug)]
pub struct SectionPlan {
    pub faces: usize,
    pub cuts: usize,
    pub patches: Vec<SectionPatch>,
}

impl SectionPlan {
    pub fn certified(&self) -> bool {
        self.patches
            .iter()
            .all(|p| p.patch.status == CertificateStatus::Valid)
    }
}

struct Item {
    face: faces::Face,
    layers: Vec<bool>,
    /// Operation removing the face in each layer where it is void.
    removed_by: Vec<Option<usize>>,
    certified: bool,
}

fn pieces(face: &faces::Face) -> Vec<Vec<H>> {
    face.sides.iter().map(|(c, _)| c.clone()).collect()
}

/// Whether the face's patch certifies (the planar map does not depend on the
/// layer: unit height).
fn certified_patch(face: &faces::Face) -> bool {
    let unit = [Q::from_integer(0.into()), Q::from_integer(1.into())];
    matches!(coons::patch(pieces(face), unit), Ok(p) if p.status == CertificateStatus::Valid)
}

/// Merge faces that share one cut and the same material layers while the
/// merged patch certifies: uncertified faces first, then for compactness.
fn merge_faces(arrangement: &faces::Arrangement, items: &mut Vec<Item>) {
    let mut tried = std::collections::BTreeSet::new();
    loop {
        let mut pairs: Vec<(usize, usize)> = (0..items.len())
            .flat_map(|i| (i + 1..items.len()).map(move |j| (i, j)))
            .filter(|&(i, j)| items[i].layers == items[j].layers)
            .collect();
        pairs.sort_by_key(|&(i, j)| (items[i].certified && items[j].certified, i, j));
        let mut merged = false;
        for (i, j) in pairs {
            let key = {
                let mut k = [items[i].face.cycle.clone(), items[j].face.cycle.clone()];
                k.sort();
                k
            };
            if !tried.insert(key) {
                continue;
            }
            let Some(union) = arrangement.merge(&items[i].face, &items[j].face) else {
                continue;
            };
            if certified_patch(&union) {
                items[i].face = union;
                items[i].certified = true;
                items.remove(j);
                merged = true;
                break;
            }
        }
        if !merged {
            return;
        }
    }
}

/// The internal state of a plan: what serialization needs.
pub(crate) struct Planned {
    /// Conforming layouts: target degrees `[u, v]` of every item, equal
    /// along every interface (`None`: each parent keeps its own degrees).
    degree_targets: Option<Vec<[usize; 2]>>,
    sketch: crate::curved_skeleton::Sketch,
    items: Vec<Item>,
    layers: Vec<[Q; 2]>,
    faces: usize,
    cuts: usize,
    /// `(item, layer, patch)` for every material layer of every item.
    patches: Vec<(usize, usize, CoonsPatch)>,
    /// Conforming layouts: the Coons inputs of every item (parts, corners,
    /// forced breaks and knots), to rebuild a patch on a moved section.
    inputs: Vec<(Vec<coons::Part>, [usize; 4], coons::Forced)>,
}

impl Planned {
    fn uncertified(&self) -> usize {
        self.patches
            .iter()
            .filter(|(_, _, p)| p.status != CertificateStatus::Valid)
            .count()
    }
}

/// Check the arrangement precondition once, before trying layout variants.
fn section_input(recipe: &Json) -> Result<Sketch, &'static str> {
    let sketch = crate::curved_skeleton::parse_section(recipe)?;
    crate::curved_skeleton::certify_partial_removals(&sketch)?;
    Ok(sketch)
}

/// Both turning orders of the cuts around holes; the first fully certified
/// plan, otherwise the one with the fewest uncertified patches.
pub(crate) fn planned(recipe: &Json) -> Result<Planned, &'static str> {
    let sketch = section_input(recipe)?;
    let first = plan_with(sketch.clone(), false);
    if matches!(&first, Ok(p) if p.uncertified() == 0) {
        return first;
    }
    let second = plan_with(sketch, true);
    let count =
        |p: &Result<Planned, &'static str>| p.as_ref().map_or(usize::MAX, Planned::uncertified);
    if count(&second) < count(&first) {
        second
    } else {
        first
    }
}

/// Plan the few-patch section of a `sketch_layers_v2` recipe.
/// The ring plan (owner decision of 2026-12-05). The earlier merged,
/// non-conforming plan stays available as `plan_merged` for comparison.
pub fn plan(recipe: &Json) -> Result<SectionPlan, &'static str> {
    plan_rings(recipe)
}

/// Merged non-conforming plan (superseded; diagnostics only).
pub fn plan_merged(recipe: &Json) -> Result<SectionPlan, &'static str> {
    let planned = planned(recipe)?;
    Ok(SectionPlan {
        faces: planned.faces,
        cuts: planned.cuts,
        patches: planned
            .patches
            .into_iter()
            .map(|(face, layer, patch)| SectionPatch {
                face,
                z: planned.layers[layer].clone(),
                patch,
            })
            .collect(),
    })
}

fn plan_with(sketch: Sketch, mirror: bool) -> Result<Planned, &'static str> {
    let mut contours = vec![contour(&sketch.outer)];
    contours.extend(sketch.operations.iter().map(|op| contour(&op.contour)));
    let cuts = cuts::cuts(&mut contours, mirror)?;
    let arrangement = faces::arrangement(&contours, &cuts);
    let faces = faces::faces(&arrangement);
    // z layers from the operation intervals.
    let mut levels = vec![Q::from_integer(0.into()), sketch.height.clone()];
    for op in &sketch.operations {
        levels.extend(op.z.iter().cloned());
    }
    levels.sort();
    levels.dedup();
    let polylines: Vec<Vec<[f64; 2]>> = contours.iter().map(Contour::polyline).collect();
    let layers: Vec<[Q; 2]> = levels
        .windows(2)
        .map(|l| [l[0].clone(), l[1].clone()])
        .collect();
    let removed_by = |face: &faces::Face| -> Vec<Option<usize>> {
        layers
            .iter()
            .map(|layer| {
                sketch.operations.iter().enumerate().position(|(k, op)| {
                    !op.add
                        && op.z[0] <= layer[0]
                        && layer[1] <= op.z[1]
                        && inside(&polylines[k + 1], face.probe)
                })
            })
            .collect()
    };
    let mut items: Vec<Item> = Vec::new();
    for face in faces {
        if !inside(&polylines[0], face.probe) {
            continue;
        }
        let removed_by = removed_by(&face);
        let layers: Vec<bool> = removed_by.iter().map(Option::is_none).collect();
        if !layers.iter().any(|&m| m) {
            continue;
        }
        if !arrangement.is_simple(&face) {
            return Err("section_patches_face_not_simply_connected");
        }
        let certified = certified_patch(&face);
        items.push(Item {
            face,
            layers,
            removed_by,
            certified,
        });
    }
    let total_faces = items.len();
    merge_faces(&arrangement, &mut items);
    let mut patches = Vec::new();
    for (f, item) in items.iter().enumerate() {
        for (l, layer) in layers.iter().enumerate() {
            if item.layers[l] {
                patches.push((f, l, coons::patch(pieces(&item.face), layer.clone())?));
            }
        }
    }
    let cuts = cuts.len();
    Ok(Planned {
        degree_targets: None,
        sketch,
        items,
        layers,
        faces: total_faces,
        cuts,
        patches,
        inputs: Vec::new(),
    })
}

/// Conforming few-patch plan (option A): one global integer parametrization
/// of the arrangement pieces makes the knots of every interface coincide.
/// Faces are not merged.
pub(crate) fn planned_conforming(recipe: &Json) -> Result<Planned, &'static str> {
    planned_layout_once(section_input(recipe)?, None, &[], None, None)
}

/// Ring plan (owner decision of 2026-12-05): holes are separated by axis
/// lines, then every face with a hole is cut into a ring of four patches
/// whose corners are four face corners and four hole points; contour
/// vertices stay C0 knots of the patch sides (embedded edges).
/// Ring variants in a fixed order: corners at convex face corners, then
/// also at cut junctions, then cuts cast outward from the hole; the same
/// three with the other cut option of concave outline arcs; then all six
/// with ring cuts arriving at short dyadic parameters of the hole (small
/// exact denominators, for quantized host curves).
fn ring_variants() -> impl Iterator<Item = (bool, bool, bool, bool)> {
    [false, true].into_iter().flat_map(|dyadic| {
        [false, true].into_iter().flat_map(move |r| {
            [
                (false, false, r, dyadic),
                (false, true, r, dyadic),
                (true, false, r, dyadic),
            ]
        })
    })
}

/// The first ring plan with every patch certified, otherwise the best one.
pub(crate) fn planned_rings(recipe: &Json) -> Result<Planned, &'static str> {
    let mut best: Option<Result<Planned, &'static str>> = None;
    for plan in certified_ring_plans(section_input(recipe)?) {
        if matches!(&plan, Ok(p) if p.uncertified() == 0) {
            return plan;
        }
        let count =
            |p: &Result<Planned, &'static str>| p.as_ref().map_or(usize::MAX, Planned::uncertified);
        if best.as_ref().is_none_or(|b| count(&plan) < count(b)) {
            best = Some(plan);
        }
    }
    best.unwrap_or(Err("section_patches_no_ring_plan"))
}

/// Every ring plan in variant order (for callers that must also build the
/// parents, which can refuse a plan), with extra layer levels.
/// Number of ring plan variants.
pub(crate) fn ring_variant_count() -> usize {
    ring_variants().count()
}

/// One ring plan variant (index in `ring_variants`), computed alone.
pub(crate) fn ring_plan(recipe: &Json, k: usize) -> Option<Result<Planned, &'static str>> {
    match section_input(recipe) {
        Ok(sketch) => ring_plan_once(&sketch, k, None),
        Err(e) => Some(Err(e)),
    }
}

// Preserve the two historical phases first. Each pair uses the next
// corner-selection rule (convex, junctions, outward from the hole).
#[derive(Clone, Copy, PartialEq)]
enum CornerPlan {
    Alternate(usize),
    Bisect,
    HoleBisect,
    Frame(bool),
}
use CornerPlan::*;
const CAP_LAYOUTS: [(usize, CornerPlan); 14] = [
    (0, Alternate(1)),
    (0, Alternate(0)),
    (1, Alternate(1)),
    (1, Alternate(0)),
    (2, Alternate(1)),
    (2, Alternate(0)),
    (0, Bisect),
    (1, Bisect),
    (2, Bisect),
    (2, HoleBisect),
    (0, Frame(false)),
    (0, Frame(true)),
    (1, Frame(false)),
    (1, Frame(true)),
];

#[derive(Clone, Debug, PartialEq)]
struct ArrangementInput {
    contours: Vec<Contour>,
    cuts: Vec<cuts::Cut>,
    designated: std::collections::BTreeSet<P>,
}

fn ring_plan_once(
    sketch: &Sketch,
    k: usize,
    seen: Option<&mut Vec<ArrangementInput>>,
) -> Option<Result<Planned, &'static str>> {
    let count = ring_variant_count();
    let (layout, phase) = if k < count {
        (k, None)
    } else {
        let &(layout, phase) = CAP_LAYOUTS.get(k - count)?;
        (layout, Some(phase))
    };
    Some(planned_layout_once(
        sketch.clone(),
        Some(ring_variants().nth(layout)?),
        &[],
        phase,
        seen,
    ))
}

fn certified_ring_plans(sketch: Sketch) -> impl Iterator<Item = Result<Planned, &'static str>> {
    ring_variants().map(move |v| planned_layout_once(sketch.clone(), Some(v), &[], None, None))
}

fn planned_layout_once(
    sketch: Sketch,
    rings: Option<(bool, bool, bool, bool)>,
    extra_levels: &[Q],
    reverse_parity: Option<CornerPlan>,
    seen: Option<&mut Vec<ArrangementInput>>,
) -> Result<Planned, &'static str> {
    let mut contours = vec![contour(&sketch.outer)];
    contours.extend(sketch.operations.iter().map(|op| contour(&op.contour)));
    let (mut cuts, designated) = if let Some((from_hole, junctions, arcs, dyadic)) = rings {
        cuts::ring_cuts(
            &mut contours,
            from_hole,
            junctions,
            arcs,
            dyadic,
            reverse_parity,
            cuts::Placement::Rays,
        )?
    } else {
        (cuts::conforming_cuts(&mut contours)?, Default::default())
    };
    // A cache lives for just one recipe, level set and list of cap
    // requests. From here on only these exact arrangement inputs matter.
    if let Some(seen) = seen {
        let input = ArrangementInput {
            contours: contours.clone(),
            cuts: cuts.clone(),
            designated: designated.clone(),
        };
        if seen.contains(&input) {
            return Err("duplicate_cap_layout");
        }
        seen.push(input);
    }
    // A material face needs four nodes: halve the longest piece of a face
    // with fewer, in the arrangement itself (both neighbours see the node).
    let (arrangement, all) = loop {
        let arrangement = faces::arrangement(&contours, &cuts);
        let all = faces::faces(&arrangement);
        let outline: Vec<[f64; 2]> = contours[0].polyline();
        // Through holes are void in every layer: their interior faces are
        // not patches.
        let through: Vec<Vec<[f64; 2]>> = sketch
            .operations
            .iter()
            .zip(&contours[1..])
            .filter(|(op, _)| !op.add && op.z[0].is_zero() && op.z[1] == sketch.height)
            .map(|(_, c)| c.polyline())
            .collect();
        // Only faces made of cuts alone: others are completed locally on a
        // free contour piece by the layout.
        let short = all.iter().find(|f| {
            f.sides.len() < 4
                && f.sides.iter().all(|(_, o)| matches!(o, faces::Origin::Cut))
                && inside(&outline, f.probe)
                && !through.iter().any(|t| inside(t, f.probe))
        });
        let Some(face) = short else {
            break (arrangement, all);
        };
        let (piece, origin) = face
            .sides
            .iter()
            .max_by(|a, b| {
                coons::length(&a.0)
                    .partial_cmp(&coons::length(&b.0))
                    .unwrap()
            })
            .ok_or("section_patches_empty_face")?;
        let ends = [affine(&piece[0]), affine(piece.last().unwrap())];
        let half = Q::new(1.into(), 2.into());
        match origin {
            faces::Origin::Cut => {
                let k = cuts
                    .iter()
                    .position(|c| {
                        (c.from == ends[0] && c.to == ends[1])
                            || (c.from == ends[1] && c.to == ends[0])
                    })
                    .ok_or("section_patches_cut_not_found")?;
                let c = cuts[k].clone();
                let mid: P = [0, 1].map(|i| (&c.from[i] + &c.to[i]) * &half);
                cuts[k].to = mid.clone();
                cuts.push(cuts::Cut {
                    from: mid,
                    to: c.to,
                });
            }
            faces::Origin::Contour { contour, .. } => {
                cuts::split_contour_piece(&mut contours[*contour], &ends)?;
            }
        }
    };
    let mut levels = vec![Q::from_integer(0.into()), sketch.height.clone()];
    levels.extend(extra_levels.iter().cloned());
    for op in &sketch.operations {
        levels.extend(op.z.iter().cloned());
    }
    levels.sort();
    levels.dedup();
    let layers: Vec<[Q; 2]> = levels
        .windows(2)
        .map(|l| [l[0].clone(), l[1].clone()])
        .collect();
    let polylines: Vec<Vec<[f64; 2]>> = contours.iter().map(Contour::polyline).collect();
    let mut kept = Vec::new();
    let mut presence = Vec::new();
    let mut removals = Vec::new();
    for face in all {
        if !inside(&polylines[0], face.probe) {
            continue;
        }
        let removed: Vec<Option<usize>> = layers
            .iter()
            .map(|layer| {
                sketch.operations.iter().enumerate().position(|(k, op)| {
                    !op.add
                        && op.z[0] <= layer[0]
                        && layer[1] <= op.z[1]
                        && inside(&polylines[k + 1], face.probe)
                })
            })
            .collect();
        if removed.iter().all(Option::is_some) {
            continue;
        }
        if !arrangement.is_simple(&face) {
            return Err("section_patches_face_not_simply_connected");
        }
        presence.push(removed.iter().map(Option::is_none).collect::<Vec<bool>>());
        removals.push(removed);
        kept.push(face);
    }
    let owner = conforming::owners(&kept);
    let mut layouts = Vec::new();
    for face in &kept {
        let interface = |origin: usize| owner.contains_key(&(face.cycle[origin] ^ 1));
        layouts.push(conforming::layout(face, &interface, &designated)?);
    }
    let forced = conforming::conforming_knots(&layouts)?;
    let mut patches = Vec::new();
    let mut items = Vec::new();
    for (f, ((face, layout), force)) in kept.into_iter().zip(&layouts).zip(&forced).enumerate() {
        let mut certified = true;
        for (l, layer) in layers.iter().enumerate() {
            if presence[f][l] {
                let patch = coons::patch_forced(&layout.parts, layout.corners, layer, force)?;
                certified &= patch.status == CertificateStatus::Valid;
                patches.push((f, l, patch));
            }
        }
        items.push(Item {
            face,
            layers: presence[f].clone(),
            removed_by: removals[f].clone(),
            certified,
        });
    }
    // Degrees: the maximum over every class of directions joined by
    // interfaces (not over the whole body).
    let classes = conforming::direction_classes(&layouts);
    let mut class_degree: std::collections::BTreeMap<usize, usize> = Default::default();
    for (f, _, p) in &patches {
        for k in 0..2 {
            let d = p.nets.iter().map(|(d, _)| d[k]).max().unwrap_or(1);
            let e = class_degree.entry(classes[*f][k]).or_insert(1);
            *e = (*e).max(d);
        }
    }
    let degree_targets: Vec<[usize; 2]> = classes
        .iter()
        .map(|c| [class_degree[&c[0]], class_degree[&c[1]]])
        .collect();
    let inputs = layouts
        .iter()
        .zip(&forced)
        .map(|(l, f)| (l.parts.clone(), l.corners, f.clone()))
        .collect();
    Ok(Planned {
        degree_targets: Some(degree_targets),
        sketch,
        faces: items.len(),
        items,
        layers,
        cuts: cuts.len(),
        patches,
        inputs,
    })
}

/// Conforming plan summary (option A).
pub fn plan_conforming(recipe: &Json) -> Result<SectionPlan, &'static str> {
    let planned = planned_conforming(recipe)?;
    Ok(SectionPlan {
        faces: planned.faces,
        cuts: planned.cuts,
        patches: planned
            .patches
            .into_iter()
            .map(|(face, layer, patch)| SectionPatch {
                face,
                z: planned.layers[layer].clone(),
                patch,
            })
            .collect(),
    })
}

/// Ring plan summary.
pub fn plan_rings(recipe: &Json) -> Result<SectionPlan, &'static str> {
    let planned = planned_rings(recipe)?;
    Ok(SectionPlan {
        faces: planned.faces,
        cuts: planned.cuts,
        patches: planned
            .patches
            .into_iter()
            .map(|(face, layer, patch)| SectionPatch {
                face,
                z: planned.layers[layer].clone(),
                patch,
            })
            .collect(),
    })
}
