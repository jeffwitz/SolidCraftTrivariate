//! Opt-in layered sections. Keep every uninterrupted material column
//! intact and restrict only regions on shared lateral faces.
mod bounded;
mod clocks;
mod symmetry;
pub use clocks::{normalize_clocks, ClockChange};
mod join;
mod overlay;
use super::*;
use crate::{
    curved_skeleton::{Loop, Operation, SourceRef},
    nurbs_body::DesignBoundaryRegion,
};
use num_traits::Signed;

type Result<T> = std::result::Result<T, String>;

#[derive(Debug)]
pub struct LayeredSection<C = i64> {
    /// All generated circular quadrants use the reflected half-angle clock.
    pub reflected_clock: bool,
    /// Full repaired sketch-arc enclosure, independent of Boolean contacts.
    pub profile_bound_mm: Option<Q>,
    pub body: TensorBody<C>,
    /// One physical-height P1 report per occupied planar cell.
    pub reports: Vec<quality::Report>,
    pub shared_regions: usize,
}

struct Column {
    sketch: Sketch,
    z: [Q; 2],
    caps: [String; 2],
}

#[derive(Clone)]
struct Sources {
    separators: BTreeSet<String>,
    owners: BTreeMap<String, String>,
    // Original loop name and design role of each operation.
    features: BTreeMap<String, (String, &'static str)>,
}

fn prepare(sketch: &mut Sketch) -> Result<Sources> {
    let mut features = BTreeMap::new();
    features.insert(
        sketch.base_operation_id.clone(),
        (sketch.outer.recipe_id.clone(), "lateral"),
    );
    for o in &sketch.operations {
        let role = if o.add {
            "lateral"
        } else if o.z[0].is_zero() && o.z[1] >= sketch.height {
            "through_wall"
        } else {
            "pocket_wall"
        };
        features.insert(o.operation_id.clone(), (o.contour.recipe_id.clone(), role));
    }
    let mut owners = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for (name, outline) in std::iter::once((&sketch.base_operation_id, &mut sketch.outer)).chain(
        sketch
            .operations
            .iter_mut()
            .map(|o| (&o.operation_id, &mut o.contour)),
    ) {
        if !seen.insert(&outline.recipe_id) {
            return Err("duplicate column loop".into());
        }
        for s in &mut outline.spans {
            if owners
                .insert(s.entity_id.clone(), name.clone())
                .is_some_and(|p| p != *name)
            {
                return Err("ambiguous column source".into());
            }
            s.source.get_or_insert_with(|| SourceRef {
                span_index: 0,
                interval: unit(),
            });
        }
    }
    Ok(Sources {
        owners,
        features,
        separators: BTreeSet::new(),
    })
}

/// Build a single regular native body. Adds may extend above the stock
/// from its top plane. This entry point does not change ordinary replay.
pub fn layered_section(recipe: &Json) -> Result<LayeredSection> {
    construct(curved_skeleton::column_input(recipe)?, false)
}

/// Opt in to common endpoint weights within each physical column.
/// An inconsistent ratio cycle or an unqualified chart is a refusal.
pub fn aligned_layered_section(recipe: &Json) -> Result<LayeredSection> {
    construct(curved_skeleton::column_input(recipe)?, true)
}

/// A rigid shift of one removal in the sketch frame. The squared
/// Euclidean envelope includes the moving trim endpoints on every level.
#[derive(Debug)]
pub struct TranslationCertificate {
    pub operation_id: String,
    pub shift: [Q; 2],
    pub events: usize,
    pub bound_mm2: Q,
}

/// Explicit bounded mode. None denotes an exact result on the input.
/// No retry after chart construction or a failed regularity audit.
pub fn bounded_layered_section(
    recipe: &Json,
) -> Result<(LayeredSection, Option<TranslationCertificate>)> {
    let (result, mut certs) = bounded_columns(recipe)?;
    if certs.len() > 1 {
        return Err("multiple motions require bounded_columns".into());
    }
    Ok((result, certs.pop()))
}

/// One certificate per moving operation, in input order. Empty means exact.
pub fn bounded_columns(recipe: &Json) -> Result<(LayeredSection, Vec<TranslationCertificate>)> {
    let mut input = curved_skeleton::column_input(recipe)?;
    let certs = bounded::adapt(&mut input)?;
    Ok((construct(input, false)?, certs))
}

fn construct(mut input: Sketch, align: bool) -> Result<LayeredSection> {
    // A cut through previously raised material must remain after its operand.
    if !input
        .operations
        .iter()
        .any(|o| !o.add && o.z[1] > input.height)
    {
        input
            .operations
            .sort_by(|a, b| a.operation_id.cmp(&b.operation_id));
    }
    let sources = prepare(&mut input)?;
    let (columns, shared) = overlay::plan(input)?;
    assemble_columns(columns, shared, sources, align, false, false)
}

/// Experimental, ordered SolidCraft histories. No retry through a legacy route.
pub fn material_cells(
    export: &Json,
    relative: bool,
) -> Result<(LayeredSection, Vec<TranslationCertificate>)> {
    let (features, bound) =
        crate::section_patches::solidcraft_columns::ordered_with_enclosure(export)?;
    let (mut result, corrections) =
        overlay::arrangement::ordered::build(features, relative, false, false, None)?;
    result.profile_bound_mm = bound;
    Ok((result, corrections))
}

mod record;
pub(crate) use overlay::arrangement::ordered::sketch_transition;
pub use overlay::arrangement::ordered::{
    tangent_review, Contact, GuideContact, GuideSupport, TangentReview, TipChange,
};
pub use record::contact_record;

/// Place only active irrational vertices. No translation fallback.
pub fn placed_cells(export: &Json) -> Result<(LayeredSection, Vec<Contact>)> {
    placed_cells_with_cap(export, None)
}

/// Optional extra ceiling, in literal decimal millimetres.
pub fn placed_cells_with_cap(
    export: &Json,
    cap_mm: Option<&Json>,
) -> Result<(LayeredSection, Vec<Contact>)> {
    place(export, cap_mm)
}

/// Construct ordered columns with checked signed 128-bit controls.
/// Keep all contact evidence and the same physical-frame verification.
pub fn placed_cells_wide(
    export: &Json,
    cap_mm: Option<&Json>,
) -> Result<(LayeredSection<i128>, Vec<Contact>)> {
    place(export, cap_mm)
}
fn place<C: Coefficient + Copy>(
    export: &Json,
    cap_mm: Option<&Json>,
) -> Result<(LayeredSection<C>, Vec<Contact>)> {
    place_edited(export, cap_mm, true, |_, _| Ok(()))
}

pub(crate) fn place_edited<C: Coefficient + Copy>(
    export: &Json,
    cap_mm: Option<&Json>,
    retry: bool,
    mut edit: impl FnMut(
        &mut [crate::section_patches::solidcraft_columns::Feature],
        &crate::section_patches::solidcraft_columns::units::Frame,
    ) -> std::result::Result<(), &'static str>,
) -> Result<(LayeredSection<C>, Vec<Contact>)> {
    let cap = cap_mm.map(crate::curved_skeleton::decimal).transpose()?;
    if cap.as_ref().is_some_and(|x| !x.is_positive()) {
        return Err("expected positive contact limit in mm".into());
    }
    let (input, frame) = crate::section_patches::solidcraft_columns::units::normalize(export)?;
    let mut run = |reverse_clock: bool, coalesce: bool| {
        let (mut features, bound) =
            crate::section_patches::solidcraft_columns::ordered_with_enclosure(&input)?;
        let profile_bound_mm = bound.map(|x| x * &frame.unit);
        if matches!((&profile_bound_mm, &cap), (Some(b),Some(c)) if b>c) {
            return Err("sketch arc enclosure exceeds absolute cap".into());
        }
        edit(&mut features, &frame)?;
        let limit = cap.as_ref().map(|x| (x / &frame.unit).pow(2));
        let mut contacts = vec![];
        let (mut body, _) = overlay::arrangement::ordered::build(
            features,
            false,
            reverse_clock,
            coalesce,
            retry.then_some((limit.as_ref(), &mut contacts)),
        )?;
        body.reflected_clock = reverse_clock;
        body.profile_bound_mm = profile_bound_mm;
        physical(body, contacts, &frame, cap.clone())
    };
    if !retry {
        return run(false, false);
    }
    run(false, false).or_else(|first| {
        run(true, false)
            .or_else(|_| run(false, true))
            .or_else(|_| run(true, true))
            .map_err(|last| {
                if last == first {
                    first
                } else {
                    format!("{first}. After continuation: {last}")
                }
            })
    })
}

/// Preserve the unit once during planning, then return the usual body in
/// millimetres. No hidden unit dependency in the serialized net or STEP.
fn physical<C: Coefficient + Copy>(
    mut a: LayeredSection<C>,
    mut contacts: Vec<Contact>,
    frame: &crate::section_patches::solidcraft_columns::units::Frame,
    cap: Option<Q>,
) -> Result<(LayeredSection<C>, Vec<Contact>)> {
    let unit = frame.unit.clone();
    let origin = frame.origin.clone();
    let restore = |p: &mut [Q; 2]| {
        for i in 0..2 {
            p[i] = &p[i] * &unit + &origin[i]
        }
    };
    for c in &mut contacts {
        for p in &mut c.original_line {
            restore(p)
        }
        restore(&mut c.position);
        c.bound_mm2 *= unit.pow(2);
        c.local_mm2 *= unit.pow(2);
        if cap.as_ref().is_some_and(|v| c.bound_mm2 > v.pow(2)) {
            return Err("physical placement exceeds absolute cap".into());
        }
    }
    for r in &mut a.reports {
        for p in &mut r.design_corners {
            restore(p)
        }
    }
    restore_world(&mut a.body, frame)?;
    let count = a.reports.iter().map(|r| r.after).sum();
    quality::verify(&a.body, count, &Q::one()).map_err(|e| format!("physical assembly: {e:?}"))?;
    Ok((a, contacts))
}

fn restore_world<C: Coefficient + Copy>(
    body: &mut TensorBody<C>,
    frame: &crate::section_patches::solidcraft_columns::units::Frame,
) -> Result<()> {
    let unit = &frame.unit;
    let origin = &frame.origin;
    for parent in &mut body.parents {
        let net = parent
            .controls
            .iter()
            .map(|h| {
                let mut p = h.map(|x| Q::from_integer(x.into()));
                for i in 0..3 {
                    p[i] = &p[i] * unit + &p[3] * &origin[i]
                }
                p
            })
            .collect::<Vec<_>>();
        *parent = parent
            .replace_controls_exact(&net)
            .map_err(|e| format!("physical storage: {e:?}"))?;
    }
    Ok(())
}

fn assemble_columns<C: Coefficient + Copy>(
    columns: Vec<Column>,
    shared: BTreeSet<String>,
    sources: Sources,
    align: bool,
    ordered: bool,
    retry: bool,
) -> Result<LayeredSection<C>> {
    // Preflight every column before potentially expensive layout retries in
    // adjacent rings. The same hard condition is checked after assembly.
    if retry {
        if let Some(i) = columns
            .iter()
            .position(|c| !quality::resolvable_corners(&c.sketch))
        {
            return Err(format!(
                "column {i}: acute material corner exceeds the regular section angle limit"
            ));
        }
    }
    let mut reports = vec![];
    let (body, shared_regions) = join_planned(
        columns,
        shared,
        sources,
        ordered,
        BTreeSet::new(),
        |i, sketch, _| {
            let result = symmetry::plan::<C>(sketch, align, retry)
                .map_err(|e| format!("column {i}: {e}"))?;
            reports.push(result.report);
            Ok(result.body)
        },
        |_| Ok(()),
    )?;
    let total = reports.iter().map(|r| r.after).sum();
    quality::verify(&body, total, &Q::one()).map_err(|e| format!("column assembly: {e:?}"))?;
    Ok(LayeredSection {
        body,
        reports,
        shared_regions,
        reflected_clock: false,
        profile_bound_mm: None,
    })
}

// A temporary transition scaffold and a published regular section use
// exactly the same interval incidence, source names and wall assembly.
// Only a regular section carries a P1 report.
fn join_planned<C: Coefficient + Copy>(
    columns: Vec<Column>,
    shared: BTreeSet<String>,
    sources: Sources,
    ordered: bool,
    tracked: BTreeSet<String>,
    mut plan: impl FnMut(usize, Sketch, &join::Domains) -> Result<TensorBody<C>>,
    record: impl FnOnce(&join::Walls) -> Result<()>,
) -> Result<(TensorBody<C>, usize)> {
    let expected = join::domains(&columns, &shared, &tracked, ordered)?;
    let mut shared = shared;
    shared.extend(tracked);
    let mut out = TensorBody {
        parents: vec![],
        interfaces: vec![],
        boundary_regions: vec![],
        embedded_edges: vec![],
    };
    let mut walls = BTreeMap::new();
    for (i, column) in columns.into_iter().enumerate() {
        let Column { sketch, z, caps } = column;
        let section = plan(i, sketch, &expected)?;
        append(
            &mut out, &mut walls, &shared, &expected, &sources, i, z, caps, section,
        )?;
    }
    // A planning separator must be swallowed entirely by the two incident
    // columns. Stack verifies coverage on the full parameter interval.
    for name in &sources.separators {
        let sides = walls
            .get(&(name.clone(), 0, unit()))
            .ok_or("missing internal separator")?;
        let mut it = sides.values().flatten();
        let first = it.next().ok_or("empty internal separator")?;
        if sides.len() != 2 || it.any(|w| w.z != first.z) {
            return Err("unpaired internal separator".into());
        }
    }
    record(&walls)?;
    let regions = join::connect(&mut out, walls, expected, ordered)?;
    Ok((out, regions))
}

fn append<C: Coefficient + Copy>(
    out: &mut TensorBody<C>,
    walls: &mut join::Walls,
    shared: &BTreeSet<String>,
    expected: &join::Domains,
    sources: &Sources,
    i: usize,
    z: [Q; 2],
    caps: [String; 2],
    section: TensorBody<C>,
) -> Result<()> {
    let name = |id: &str| format!("column{i}/{id}");
    for mut parent in section.parents {
        parent.id = name(&parent.id);
        if !z[0].is_zero() {
            let net = parent
                .controls
                .iter()
                .map(|h| {
                    let mut p = h.map(|v| Q::from_integer(v.into()));
                    p[2] += &z[0] * &p[3].clone();
                    p
                })
                .collect::<Vec<_>>();
            parent = parent
                .replace_controls_exact(&net)
                .map_err(|e| format!("column storage: {e:?}"))?;
        }
        out.parents.push(parent);
    }
    for mut link in section.interfaces {
        link.first.parent_id = name(&link.first.parent_id);
        link.second.parent_id = name(&link.second.parent_id);
        out.interfaces.push(link);
    }
    for mut wall in section.boundary_regions {
        wall.region.parent_id = name(&wall.region.parent_id);
        if wall.region.axis == 2 {
            let end = wall.region.upper;
            let author = &caps[usize::from(end)];
            // Timeline operation ids are generated from unsigned integers.
            // Never attribute a composite cap to a single host feature.
            if author.contains(',') {
                let ids = author.split(',').map(|s| Json::String(s.into())).collect();
                wall.feature = format!("composite/{author}/{}", if end { "end" } else { "start" });
                wall.lineage = crate::json::object([
                    (
                        "role",
                        Json::String(if end {
                            "cap_end".into()
                        } else {
                            "cap_start".into()
                        }),
                    ),
                    ("operation_ids", Json::Array(ids)),
                ]);
                out.boundary_regions.push(wall);
                continue;
            }
            let (id, role) = &sources.features[author];
            let label = if *role == "pocket_wall" {
                let side = if end { "lower" } else { "upper" };
                wall.feature = format!("feature/{id}/{side}");
                "pocket_floor"
            } else if end {
                "cap_end"
            } else {
                "cap_start"
            };
            wall.lineage = native::lineage(author, label, None);
        } else {
            let entity = wall.lineage.field("sketch_entity_id")?.text()?.to_string();
            if sources.separators.contains(&entity) {
                join::add(walls, expected, wall, i, &z)?;
                continue;
            }
            let owner = sources.owners.get(&entity).ok_or("column source missing")?;
            let (id, role) = &sources.features[owner];
            wall.lineage = native::lineage(owner, role, Some(&entity));
            wall.feature = if *role == "lateral" {
                format!("outer/{id}")
            } else {
                format!("feature/{id}/wall")
            };
            if shared.contains(&entity) {
                join::add(walls, expected, wall, i, &z)?;
                continue;
            }
        }
        out.boundary_regions.push(wall);
    }
    Ok(())
}
