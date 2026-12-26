//! Serialization of a few-patch plan as a `native_nurbs_body_v1` body.
//!
//! One parent per patch and material layer: the Bézier cells, elevated to
//! the patch's largest degrees, are joined at C0 knots (multiplicity equal
//! to the degree) under one integer gauge. Every patch side piece becomes
//! either an interface (a cut, or a contour with material on both sides in
//! that layer) or a design region carrying the source lineage (outline,
//! through wall, pocket wall). Caps and pocket floors close the layers;
//! consecutive layers of a face are joined by interfaces. The body is then
//! validated: exact interface traces and complete side coverage.

use super::coons::{CoonsPatch, SidePiece};
use super::faces::Origin;
use super::geometry::H;
use super::Planned;
use crate::constraint_system::Ratio;
use crate::exact::bezier::{elevate, Q};
use crate::incidence::Orientation;
use crate::json::{object, Json};
use crate::nurbs_body::geometry::stored;
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::{
    exact::vector::{encode_controls, Coefficient},
    nurbs_body::TensorBody,
    nurbs_volume::TensorParent,
};
use std::collections::BTreeMap;

type Result<T> = std::result::Result<T, &'static str>;

pub(super) fn ratio(value: &Q) -> Result<Ratio> {
    stored(value)
}

fn unit() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}

/// Elevate a `u`-major planar net from `degrees` to `target`.
pub(super) fn elevate_net(degrees: [usize; 2], net: &[H], target: [usize; 2]) -> Result<Vec<H>> {
    let [pu, pv] = degrees;
    let columns: Vec<Vec<H>> = (0..=pv)
        .map(|j| {
            elevate(
                &(0..=pu)
                    .map(|i| net[i * (pv + 1) + j].clone())
                    .collect::<Vec<_>>(),
                target[0],
            )
        })
        .collect::<std::result::Result<_, _>>()?;
    let mut out = Vec::with_capacity((target[0] + 1) * (target[1] + 1));
    for i in 0..=target[0] {
        let row: Vec<H> = (0..=pv).map(|j| columns[j][i].clone()).collect();
        out.extend(elevate(&row, target[1])?);
    }
    Ok(out)
}

pub(super) fn knots(breaks: &[Q], degree: usize) -> Result<Vec<Ratio>> {
    let mut out = vec![Ratio::zero(); degree + 1];
    for b in &breaks[1..breaks.len() - 1] {
        out.extend(std::iter::repeat(ratio(b)?).take(degree));
    }
    out.extend(vec![Ratio::one(); degree + 1]);
    Ok(out)
}

/// One parent: the patch cells joined into a C0 B-spline volume.
fn parent<C: Coefficient>(
    id: String,
    patch: &CoonsPatch,
    z: &[Q; 2],
    at_least: [usize; 2],
) -> Result<TensorParent<C>> {
    let (nu, nv) = (patch.u_breaks.len() - 1, patch.v_breaks.len() - 1);
    let pu = patch
        .nets
        .iter()
        .map(|(d, _)| d[0])
        .max()
        .ok_or("section_patches_empty_patch")?
        .max(at_least[0]);
    let pv = patch
        .nets
        .iter()
        .map(|(d, _)| d[1])
        .max()
        .unwrap()
        .max(at_least[1]);
    let (su, sv) = (pu * nu + 1, pv * nv + 1);
    let mut grid: Vec<Option<H>> = vec![None; su * sv];
    for (c, (degrees, net)) in patch.nets.iter().enumerate() {
        let (iu, iv) = (c / nv, c % nv);
        let net = elevate_net(*degrees, net, [pu, pv])?;
        for i in 0..=pu {
            for j in 0..=pv {
                let slot = &mut grid[(iu * pu + i) * sv + iv * pv + j];
                let value = &net[i * (pv + 1) + j];
                match slot {
                    Some(existing) if existing != value => {
                        return Err("section_patches_cells_not_conforming")
                    }
                    _ => *slot = Some(value.clone()),
                }
            }
        }
    }
    let mut controls: Vec<[Q; 4]> = Vec::with_capacity(su * sv * 2);
    for h in grid {
        let h = h.ok_or("section_patches_incomplete_net")?;
        for zk in z {
            controls.push([h[0].clone(), h[1].clone(), zk * &h[2], h[2].clone()]);
        }
    }
    let volume = TensorParent {
        id,
        degrees: [pu, pv, 1],
        knots: [
            knots(&patch.u_breaks, pu)?,
            knots(&patch.v_breaks, pv)?,
            vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()],
        ],
        shape: [su, sv, 2],
        controls: encode_controls(&controls, [0; 3])
            .map_err(|_| "curved_skeleton_coefficient_overflow")?,
    };
    volume
        .validate()
        .map_err(|_| "section_patches_invalid_parent")?;
    Ok(volume)
}

fn side_region(parent_id: &str, piece: &SidePiece) -> Result<BoundaryRegion> {
    let (axis, upper) = match piece.side {
        0 => (1, false),
        1 => (0, true),
        2 => (1, true),
        _ => (0, false),
    };
    Ok(BoundaryRegion {
        parent_id: parent_id.to_owned(),
        axis,
        upper,
        domain: [
            [ratio(&piece.interval[0])?, ratio(&piece.interval[1])?],
            unit(),
        ],
    })
}

fn cap_region(parent_id: &str, upper: bool) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: parent_id.to_owned(),
        axis: 2,
        upper,
        domain: [unit(), unit()],
    }
}

pub(super) fn lineage(operation: &str, role: &str, entity: Option<&str>) -> Json {
    let mut fields = vec![
        ("operation_id", Json::String(operation.into())),
        ("role", Json::String(role.into())),
    ];
    if let Some(entity) = entity {
        fields.push(("sketch_entity_id", Json::String(entity.into())));
    }
    Json::Object(fields.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

fn design(region: BoundaryRegion, feature: String, lineage: Json) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region,
        feature,
        lineage,
        metadata: object([]),
    }
}

fn with_metadata(mut region: DesignBoundaryRegion, metadata: Json) -> DesignBoundaryRegion {
    region.metadata = metadata;
    region
}

fn ratio_json(value: &Q) -> Result<Json> {
    let r = ratio(value)?;
    Ok(object([
        ("denominator", Json::Number(r.denominator().to_string())),
        ("numerator", Json::Number(r.numerator().to_string())),
    ]))
}

/// Source curve interval of a design region, oriented with the region's
/// parameter (exact parameter transport through every split).
fn source_domain(
    entity: &str,
    span: usize,
    interval: &[Q; 2],
    piece: &SidePiece,
    reversed_edge: bool,
) -> Result<Json> {
    // The face piece runs along the contour unless its half-edge is reversed;
    // the region parameter runs along the face piece when `forward`.
    let along = |f: &Q| {
        let f = if reversed_edge {
            Q::from_integer(1.into()) - f
        } else {
            f.clone()
        };
        &interval[0] + f * (&interval[1] - &interval[0])
    };
    let [a, b] = [along(&piece.fraction[0]), along(&piece.fraction[1])];
    let (start, end) = if piece.forward { (a, b) } else { (b, a) };
    Ok(object([(
        "source_domain",
        interval_domain(entity, span, [start, end])?,
    )]))
}

pub(super) fn interval_domain(entity: &str, span: usize, [start, end]: [Q; 2]) -> Result<Json> {
    Ok(object([
        ("entity_id", Json::String(entity.into())),
        (
            "oriented_subinterval",
            Json::Array(vec![ratio_json(&start)?, ratio_json(&end)?]),
        ),
        ("source_span_index", Json::Number(span.to_string())),
    ]))
}

fn parent_id(item: usize, layer: usize) -> String {
    format!("patch{item}_layer{layer}")
}

/// The native body of a recipe's few-patch plan.
/// The native body of a recipe: the conforming ring plan (owner decision of
/// 2026-12-05).
pub fn native_body(recipe: &Json) -> Result<NurbsBody> {
    native_body_rings(recipe)
}

/// The native body of a recipe's ring plan.
/// The first ring plan, in variant order, that is certified and whose
/// parents build; otherwise the refusal of the best plan.
pub fn native_body_rings(recipe: &Json) -> Result<NurbsBody> {
    let mut refusal = None;
    for plan in super::certified_ring_plans(super::section_input(recipe)?) {
        match plan.and_then(checked) {
            Ok(body) => return Ok(body),
            Err(e) => refusal = refusal.or(Some(e)),
        }
    }
    Err(refusal.unwrap_or("section_patches_no_ring_plan"))
}

/// The native body of a recipe's conforming few-patch plan (option A).
pub fn native_body_conforming(recipe: &Json) -> Result<NurbsBody> {
    checked(super::planned_conforming(recipe)?)
}

pub(super) fn checked(plan: Planned) -> Result<NurbsBody> {
    checked_capped(plan, &[], true)
}

/// A treated cap layer: its levels, treatment and treated contour fields.
type CapLayer = (
    [Q; 2],
    super::caps::CapTreatment,
    Vec<(usize, super::caps::Field)>,
);

/// The plan layer that carries a cap treatment (the layer touching that
/// cap) and the treatment's split of its w range (`None`: the whole layer).
fn cap_layer(plan: &Planned, cap: &super::caps::CapTreatment) -> Result<([Q; 2], Option<Q>)> {
    let treated = super::caps::layer(&plan.sketch, cap)?;
    let z = if cap.upper {
        plan.layers.last()
    } else {
        plan.layers.first()
    }
    .ok_or("section_patches_no_layer")?
    .clone();
    if &z[1] - &z[0] < &treated[1] - &treated[0] {
        return Err("cap_treatment_crosses_layer");
    }
    let split = if cap.upper { &treated[0] } else { &treated[1] };
    let w = (split - &z[0]) / (&z[1] - &z[0]);
    Ok((
        z,
        (w != Q::from_integer(0.into()) && w != Q::from_integer(1.into())).then_some(w),
    ))
}

fn checked_capped(
    plan: Planned,
    caps: &[super::caps::CapTreatment],
    certified: bool,
) -> Result<NurbsBody> {
    if plan.uncertified() > 0 {
        return Err("section_patches_uncertified_patch");
    }
    if plan.sketch.operations.iter().any(|op| op.add) {
        return Err("section_patches_material_addition_unsupported");
    }
    let mut layers: Vec<CapLayer> = Vec::new();
    for cap in caps {
        let (z, _) = cap_layer(&plan, cap)?;
        let c = super::caps::contour_index(&plan.sketch, &cap.contour)?;
        let contour = if c == 0 {
            &plan.sketch.outer
        } else {
            &plan.sketch.operations[c - 1].contour
        };
        let field = super::caps::Field::new(contour, c == 0)?.with_plan(
            &plan,
            c,
            &super::caps::sizes(cap.operation)?[0],
        )?;
        if !field.admits(&super::caps::sizes(cap.operation)?[0]) {
            return Err("cap_treatment_offset_reaches_arc_centre");
        }
        // One entry per (layer, side, operation): contours sharing an
        // operation share one displacement field; different operations on
        // one cap share its height law (cap_parent).
        if layers.iter().any(|(lz, other, fields)| {
            lz == &z && other.upper == cap.upper && fields.iter().any(|(k, _)| *k == c)
        }) {
            return Err("cap_treatment_duplicate_contour");
        }
        match layers.iter_mut().find(|(lz, existing, _)| {
            lz == &z && existing.upper == cap.upper && existing.operation == cap.operation
        }) {
            Some((_, _, fields)) => fields.push((c, field)),
            None => layers.push((z, cap.clone(), vec![(c, field)])),
        }
    }
    for i in 0..layers.len() {
        for j in i + 1..layers.len() {
            if layers[i].1.upper == layers[j].1.upper {
                continue; // one side: shared height law (cap_parent)
            }
            let first = super::cap_parent::interval(&layers[i].0, &layers[i].1)?;
            let second = super::cap_parent::interval(&layers[j].0, &layers[j].1)?;
            if first[1] > second[0] && second[1] > first[0] {
                return Err("cap_treatment_layers_overlap");
            }
        }
    }
    build(&plan, &layers, certified)
}

/// A recipe's native body with cap treatments: the first certified ring plan
/// with each treatment represented by spans in its existing layer parents.
pub fn native_body_capped(recipe: &Json, caps: &[super::caps::CapTreatment]) -> Result<NurbsBody> {
    native_body_capped_reported(recipe, caps).map(|r| r.body)
}

/// A treated body with how it was built.
pub struct CappedBody {
    pub body: NurbsBody,
    /// The ring plan variant used (replayed as is by a trusted replay).
    pub variant: usize,
    /// Whether it is the base body's plan (the first ring plan whose
    /// untreated body is valid): `true` is an embedded edit of the base
    /// parents; `false` means the treatments were certified only on another
    /// plan variant, so the partition changed (reported, never silent).
    /// Decision A asks for the base plan; pinning it alone still refuses
    /// valid cases (docs/blockers/2026-12-07-base-plan-pinning.md).
    pub on_base_plan: bool,
}

/// The treated body, tried on the base plan first, every cap cell
/// certified.
pub fn native_body_capped_reported(
    recipe: &Json,
    caps: &[super::caps::CapTreatment],
) -> Result<CappedBody> {
    let sketch = super::section_input(recipe)?;
    let base = (0..super::ring_variant_count())
        .find(|&k| {
            super::ring_plan_once(&sketch, k, None).is_some_and(|p| p.and_then(checked).is_ok())
        })
        .ok_or("section_patches_no_ring_plan")?;
    let mut refusal = None;
    let plans: Vec<usize> = std::iter::once(base)
        .chain((0..super::ring_variant_count() + super::CAP_LAYOUTS.len()).filter(|&k| k != base))
        .collect();
    let mut seen = Vec::new();
    for k in plans {
        let Some(plan) = super::ring_plan_once(&sketch, k, Some(&mut seen)) else {
            continue;
        };
        match plan.and_then(|p| checked_capped(p, caps, true)) {
            Ok(body) => {
                return Ok(CappedBody {
                    body,
                    variant: k,
                    on_base_plan: k == base,
                })
            }
            Err(e) => refusal = refusal.or(Some(e)),
        }
    }
    Err(refusal.unwrap_or("section_patches_no_ring_plan"))
}

/// Reconstruct both ends with the same section cuts. Never use trusted
/// replay here: one of the revisions may never have used this variant.
pub(crate) fn transport_atlas(
    features: [&super::NativeFeature; 2],
    variant: usize,
) -> Result<[NurbsBody; 2]> {
    let inputs = |f: &super::NativeFeature| {
        let requests: Vec<_> = f.edits().iter().map(|e| e.operation.clone()).collect();
        // Reuse the rebuild path's independence proofs for through cuts.
        super::cut_rebuild::section_inputs(&f.section().recipe()?, &requests, |wall| {
            super::native_feature::contour_of(wall).map(str::to_owned)
        })
    };
    let (recipe, a) = inputs(features[0])?;
    let (other, b) = inputs(features[1])?;
    if recipe != other
        || a.len() != b.len()
        || a.iter()
            .zip(&b)
            .any(|(x, y)| x.contour != y.contour || x.upper != y.upper)
    {
        return Err("transport changed section definition");
    }
    let plan = || super::ring_plan(&recipe, variant).ok_or("unknown transport plan")?;
    let first = plan()?;
    for cap in &a {
        let c = super::caps::contour_index(&first.sketch, &cap.contour)?;
        let contour = if c == 0 {
            &first.sketch.outer
        } else {
            &first.sketch.operations[c - 1].contour
        };
        // A second fitted offset within tolerance need not be the same surface.
        if super::caps::Field::new(contour, c == 0)?.approximates() {
            return Err("transport requires a plan-independent offset");
        }
    }
    Ok([
        checked_capped(first, &a, true)?,
        checked_capped(plan()?, &b, true)?,
    ])
}

/// Trusted replay of an accepted history: the recorded plan variant, the
/// cap cells not certified again (they were certified when the history was
/// accepted; the caller compares the rebuilt boundary with the host).
pub(crate) fn native_body_replayed(
    recipe: &Json,
    caps: &[super::caps::CapTreatment],
    variant: usize,
) -> Result<NurbsBody> {
    let plan =
        super::ring_plan(recipe, variant).ok_or("section_history_unknown_plan_variant")??;
    checked_capped(plan, caps, false)
}

/// Whether `other` differs from `base` as a map (cell nets compared after
/// exact elevation to common degrees, so that a different representation of
/// the same map does not count).
fn moves(base: &CoonsPatch, other: &CoonsPatch) -> Result<bool> {
    for ((d0, n0), (d1, n1)) in base.nets.iter().zip(&other.nets) {
        let target = [d0[0].max(d1[0]), d0[1].max(d1[1])];
        if elevate_net(*d0, n0, target)? != elevate_net(*d1, n1, target)? {
            return Ok(true);
        }
    }
    Ok(false)
}

fn build(plan: &Planned, caps: &[CapLayer], certified: bool) -> Result<NurbsBody> {
    let mut parents = Vec::new();
    for (i, l, patch) in &plan.patches {
        let target = plan.degree_targets.as_ref().map_or([0, 0], |t| t[*i]);
        let z = &plan.layers[*l];
        let treatments = caps
            .iter()
            .filter(|(cz, _, _)| cz == z)
            .map(|(_, cap, fields)| {
                let a = super::caps::sizes(cap.operation)?[0].clone();
                // Patch sides on the treated contours (contact rails).
                let walls = patch
                    .layout
                    .iter()
                    .filter(|piece| {
                        matches!(&plan.items[*i].face.sides[piece.origin].1,
                            Origin::Contour { contour, .. } if fields.iter().any(|(k, _)| k == contour))
                    })
                    .map(|piece| {
                        let (axis, upper) = match piece.side {
                            0 => (1, false),
                            1 => (0, true),
                            2 => (1, true),
                            _ => (0, false),
                        };
                        (axis, upper, piece.interval.clone())
                    })
                    .collect();
                Ok(super::cap_parent::CapInput {
                    moved: super::caps::moved_patch(plan, *i, fields, &a, z)?,
                    unit: super::caps::unit_patch(plan, *i, fields, z)?,
                    cap,
                    walls,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // Only the treatments that move this parent (displacement or
        // localization nonzero): every other parent stays the base parent,
        // byte-identical (locality).
        let mut moving = Vec::new();
        for t in treatments {
            if moves(patch, &t.moved)? || moves(patch, &t.unit)? {
                moving.push(t);
            }
        }
        let treatments = moving;
        if !treatments.is_empty() {
            parents.push(super::caps::parent(
                parent_id(*i, *l),
                patch,
                &treatments,
                z,
                target,
                &elevate_net,
                &knots,
                certified,
            )?);
        } else {
            parents.push(parent(parent_id(*i, *l), patch, z, target)?);
        }
    }
    connect_parents(plan, caps, parents)
}

/// Regular section charts have one untreated extrusion layer. Keep the
/// same topology and provenance writer for both coefficient widths.
pub(super) fn checked_prisms<C: Coefficient>(plan: Planned) -> Result<TensorBody<C>> {
    if plan.uncertified() > 0 {
        return Err("section_patches_uncertified_patch");
    }
    if plan.sketch.operations.iter().any(|op| op.add) {
        return Err("section_patches_material_addition_unsupported");
    }
    let parents = plan
        .patches
        .iter()
        .map(|(i, l, patch)| {
            let target = plan.degree_targets.as_ref().map_or([0, 0], |t| t[*i]);
            parent(parent_id(*i, *l), patch, &plan.layers[*l], target)
        })
        .collect::<Result<_>>()?;
    connect_parents(&plan, &[], parents)
}
fn connect_parents<C: Coefficient>(
    plan: &Planned,
    caps: &[CapLayer],
    parents: Vec<TensorParent<C>>,
) -> Result<TensorBody<C>> {
    let sketch = &plan.sketch;
    let base = sketch.base_operation_id.as_str();
    let top = plan.layers.len() - 1;
    let owner: BTreeMap<usize, (usize, usize)> = plan
        .items
        .iter()
        .enumerate()
        .flat_map(|(i, item)| {
            item.face
                .cycle
                .iter()
                .enumerate()
                .map(move |(k, &h)| (h, (i, k)))
        })
        .collect();
    let patch_of: BTreeMap<(usize, usize), &CoonsPatch> =
        plan.patches.iter().map(|(i, l, p)| ((*i, *l), p)).collect();
    let mut interfaces = Vec::new();
    let mut regions = Vec::new();
    for (&(i, l), patch) in &patch_of {
        let id = parent_id(i, l);
        let item = &plan.items[i];
        for piece in &patch.layout {
            let h = item.face.cycle[piece.origin];
            let twin = owner.get(&(h ^ 1)).copied();
            let neighbour = twin.filter(|&(j, _)| plan.items[j].layers[l]);
            if let Some((j, k)) = neighbour {
                if (j, l) < (i, l) {
                    continue; // emitted from the other side
                }
                let other = patch_of[&(j, l)];
                let [theirs] = other
                    .layout
                    .iter()
                    .filter(|p| p.origin == k)
                    .collect::<Vec<_>>()[..]
                else {
                    return Err("section_patches_split_interface");
                };
                if patch
                    .layout
                    .iter()
                    .filter(|p| p.origin == piece.origin)
                    .count()
                    != 1
                {
                    return Err("section_patches_split_interface");
                }
                // Both half-edges run in opposite directions: the two side
                // parameters agree when exactly one of them runs backwards.
                let flip = piece.forward == theirs.forward;
                interfaces.push(VolumeInterface {
                    first: side_region(&id, piece)?,
                    second: side_region(&parent_id(j, l), theirs)?,
                    orientation: Orientation {
                        swap: false,
                        flip_first: flip,
                        flip_second: false,
                    },
                });
                continue;
            }
            let Origin::Contour {
                contour,
                entity,
                source,
            } = &item.face.sides[piece.origin].1
            else {
                return Err("section_patches_cut_without_material");
            };
            let region = side_region(&id, piece)?;
            let mut metadata = match source {
                None => object([]),
                Some((span, interval)) => {
                    source_domain(entity, *span, interval, piece, h % 2 == 1)?
                }
            };
            // Walls of a treated cap layer are the treatment surface.
            let treated = caps
                .iter()
                .filter(|(cz, _, fields)| {
                    cz == &plan.layers[l] && fields.iter().any(|(k, _)| k == contour)
                })
                .collect::<Vec<_>>();
            // A curve contour's treatment surface is a certified
            // approximation: record method and bound (AGENTS §4).
            let approximated = treated
                .iter()
                .any(|(_, _, fields)| fields.iter().any(|(k, f)| k == contour && f.approximates()));
            if let (true, Json::Object(fields)) = (approximated, &mut metadata) {
                let bound = crate::tolerance::APPROX;
                fields.insert(
                    "offset_approximation".into(),
                    object([
                        ("method", Json::String("certified_normal_fit".into())),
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
            let wall_role = |cap: &super::caps::CapTreatment| match cap.operation {
                crate::edge_ops::EdgeOperation::Fillet { .. } => "cap_fillet",
                crate::edge_ops::EdgeOperation::Chamfer { .. } => "cap_chamfer",
            };
            let wall = |region: BoundaryRegion, role: &'static str| {
                if *contour == 0 {
                    design(
                        region,
                        format!("outer/{}", sketch.outer.recipe_id),
                        lineage(base, role, Some(entity)),
                    )
                } else {
                    let op = &sketch.operations[contour - 1];
                    design(
                        region,
                        format!("feature/{}/wall", op.contour.recipe_id),
                        lineage(&op.operation_id, role, Some(entity)),
                    )
                }
            };
            let plain = if *contour == 0 {
                "lateral"
            } else {
                let op = &sketch.operations[contour - 1];
                if op.z[0] == Q::from_integer(0.into()) && op.z[1] == sketch.height {
                    "through_wall"
                } else {
                    "pocket_wall"
                }
            };
            // Both cap surfaces and the remaining wall belong to regions
            // of the same parent side; split only its design-domain cover.
            let z = &plan.layers[l];
            let mut intervals = Vec::new();
            let mut breaks = vec![Q::from_integer(0.into()), Q::from_integer(1.into())];
            for (_, cap, _) in &treated {
                let range = super::cap_parent::interval(z, cap)?;
                let [lo, hi] = range.map(|v| (v - &z[0]) / (&z[1] - &z[0]));
                breaks.extend([lo.clone(), hi.clone()]);
                intervals.push((lo, hi, cap));
            }
            breaks.sort();
            breaks.dedup();
            let mut pieces = Vec::new();
            for interval in breaks.windows(2) {
                let mut part = region.clone();
                part.domain[1] = [ratio(&interval[0])?, ratio(&interval[1])?];
                let cap = intervals
                    .iter()
                    .find(|(lo, hi, _)| lo <= &interval[0] && &interval[1] <= hi)
                    .map(|(_, _, cap)| *cap);
                let role = cap.map_or(plain, wall_role);
                pieces.push((part, role, cap.map(|c| c.upper)));
            }
            for (region, role, cap_upper) in pieces {
                let mut m = metadata.clone();
                if let Json::Object(f) = &mut m {
                    match cap_upper {
                        None => {
                            f.remove("offset_approximation");
                        }
                        // The treated cap side, as recorded by the native
                        // editor (its rails and treated-contour checks).
                        Some(upper) => {
                            f.insert(
                                "contact_rails".into(),
                                crate::json::object([
                                    (
                                        "cap",
                                        Json::String(if upper { "end" } else { "start" }.into()),
                                    ),
                                    (
                                        "wall",
                                        Json::String(if upper { "below" } else { "above" }.into()),
                                    ),
                                ]),
                            );
                        }
                    }
                }
                regions.push(with_metadata(wall(region, role), m));
            }
        }
        // Lower and upper ends of the layer.
        for upper in [false, true] {
            let next = if upper { l + 1 } else { l.wrapping_sub(1) };
            let outside = if upper { l == top } else { l == 0 };
            if outside {
                let (feature, role) = if upper {
                    ("end", "cap_end")
                } else {
                    ("start", "cap_start")
                };
                regions.push(design(
                    cap_region(&id, upper),
                    feature.into(),
                    lineage(base, role, None),
                ));
            } else if item.layers[next] {
                if upper {
                    interfaces.push(VolumeInterface {
                        first: cap_region(&id, true),
                        second: cap_region(&parent_id(i, next), false),
                        orientation: Orientation {
                            swap: false,
                            flip_first: false,
                            flip_second: false,
                        },
                    });
                }
            } else {
                let op =
                    &sketch.operations[item.removed_by[next].ok_or("section_patches_layer")?];
                let side = if upper { "lower" } else { "upper" };
                regions.push(design(
                    cap_region(&id, upper),
                    format!("feature/{}/{side}", op.contour.recipe_id),
                    lineage(&op.operation_id, "pocket_floor", None),
                ));
            }
        }
    }
    let body = TensorBody {
        parents,
        interfaces,
        boundary_regions: regions,
        embedded_edges: Vec::new(),
    };
    body.validate_structure()?;
    Ok(body)
}

#[cfg(test)]
mod stage_profile {
    //! Diagnostic: cost of each stage of a reported section rebuild
    //! (`PATCH_HISTORY` = a section history JSON with a `base` recipe;
    //! `PATCH_CAPS` = `contour:upper:fillet|chamfer:n:d;...`).
    use super::*;
    use crate::edge_ops::{EdgeOperation, RationalMeasure};
    use std::time::Instant;

    fn caps() -> Vec<super::super::caps::CapTreatment> {
        std::env::var("PATCH_CAPS")
            .unwrap()
            .split(';')
            .map(|c| {
                let f: Vec<&str> = c.split(':').collect();
                let m = RationalMeasure {
                    numerator: f[3].parse().unwrap(),
                    denominator: f[4].parse().unwrap(),
                };
                super::super::caps::CapTreatment {
                    contour: f[0].into(),
                    upper: f[1] == "true",
                    operation: if f[2] == "chamfer" {
                        EdgeOperation::Chamfer {
                            setback_first_mm: m,
                            setback_second_mm: m,
                        }
                    } else {
                        EdgeOperation::Fillet { radius_mm: m }
                    },
                }
            })
            .collect()
    }

    #[test]
    #[ignore = "diagnostic"]
    fn section_rebuild_stage_times() {
        let text = std::fs::read_to_string(std::env::var("PATCH_HISTORY").unwrap()).unwrap();
        let recipe = crate::json::parse(&text)
            .unwrap()
            .field("base")
            .unwrap()
            .clone();
        let caps = caps();
        for k in 0..super::super::ring_variant_count() {
            let t = Instant::now();
            let plan = super::super::ring_plan(&recipe, k);
            let tp = t.elapsed();
            let Some(Ok(_)) = plan else {
                println!("variant {k}: plan {tp:?} refused or absent");
                continue;
            };
            let fresh = || super::super::ring_plan(&recipe, k).unwrap().unwrap();
            let t = Instant::now();
            let base = checked_capped(fresh(), &[], true).map(|_| ());
            let tb = t.elapsed();
            let t = Instant::now();
            let cold = checked_capped(fresh(), &caps, true).map(|_| ());
            let tc = t.elapsed();
            let t = Instant::now();
            let warm = checked_capped(fresh(), &caps, true).map(|_| ());
            let tw = t.elapsed();
            let t = Instant::now();
            let uncert = checked_capped(fresh(), &caps, false).map(|_| ());
            let tu = t.elapsed();
            println!(
                "variant {k}: plan {tp:?}; untreated+cert {tb:?} {base:?}; treated cold {tc:?} {cold:?}; warm (fits memoized) {tw:?} {warm:?}; uncertified {tu:?} {uncert:?}"
            );
        }
    }
}

#[cfg(test)]
mod alternate_corner_tests {
    use super::*;
    use crate::edge_ops::{EdgeOperation, RationalMeasure};

    #[test]
    fn alternate_corner_plans() {
        let first = super::super::ring_variant_count();
        let mut seed = 0x6e0d_2026_1204_u64;
        for i in 0..50 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let scale = 1 + (seed % 4) as i64;
            let x = (seed >> 17) as i64 % 101 - 50;
            let y = (seed >> 29) as i64 % 101 - 50;
            let h = (6 + (seed >> 43) as i64 % 9) * scale;
            let a = 14 + (seed >> 7) as i64 % 6;
            let vs = [
                [0, 0],
                [a, 0],
                [a, 12],
                [a - 4, 12],
                [a - 4, 5],
                [4, 5],
                [4, 12],
                [0, 12],
            ]
            .map(|[u, v]| {
                let (u, v) = match i % 4 {
                    0 => (u, v),
                    1 => (-v, u),
                    2 => (-u, -v),
                    _ => (v, -u),
                };
                [x + scale * u, y + scale * v]
            });
            let recipe = crate::json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"plate","outer":{{"id":"rim","vertices":{vs:?},"entity_ids":["a","b","c","d","e","f","g","h"]}},"operations":[],"height_mm":{h}}}"#)).unwrap();
            let size = RationalMeasure {
                numerator: scale as i128,
                denominator: 2,
            };
            let cap = super::super::CapTreatment {
                contour: "rim".into(),
                upper: i % 2 == 0,
                operation: if i % 3 == 0 {
                    EdgeOperation::Chamfer {
                        setback_first_mm: size,
                        setback_second_mm: size,
                    }
                } else {
                    EdgeOperation::Fillet { radius_mm: size }
                },
            };
            let plan = super::super::ring_plan(
                &recipe,
                first
                    + i / 4
                        % super::super::CAP_LAYOUTS
                            .iter()
                            .take_while(|(_, p)| !matches!(p, super::super::CornerPlan::Frame(_)))
                            .count(),
            )
            .unwrap()
            .unwrap();
            let body = checked_capped(plan, &[cap], true).unwrap();
            assert!(!body.certified_spans(4096).unwrap().is_empty());
            assert!(
                super::super::ring_plan(&recipe, first + super::super::CAP_LAYOUTS.len()).is_none()
            );
        }
    }
}
