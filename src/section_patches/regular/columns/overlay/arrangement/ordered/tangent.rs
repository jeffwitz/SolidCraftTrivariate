//! Explicit geometry audit for a vanishing material angle at a height step.
//! A trial wall can be displaced only on its common, internal height.
//! Its exposed span is restored before a body can leave this module.
use super::*;
use crate::{
    nurbs_body::WideNurbsBody,
    section_patches::{
        certify_contact_spans,
        solidcraft_columns::{
            ordered_with_enclosure,
            units::{self, Frame},
        },
        ContactSpans, SimpleRail, SimpleVertex,
    },
};
mod anchor;
mod capacity;
mod contact;
mod curvature;
mod foot;
mod guide;
mod lineage;
pub use lineage::GuideSupport;
mod meeting;
mod restore;
mod station;

type Corner = (usize, usize);

/// An endpoint shared by the two consecutive straight supports. Values in mm.
#[derive(Clone, Debug)]
pub struct TipChange {
    pub previous: String,
    pub next: String,
    pub from: [Q; 2],
    pub to: [Q; 2],
    pub local_mm2: Q,
}

/// Tangency of a saved sketch segment to a support shared with a real
/// disk. This witness cannot confer an identity on a host face.
#[derive(Clone, Debug)]
pub struct GuideContact {
    pub line: String,
    pub guide: String,
    /// Exact orthogonality on the original guide at the point used by the solid.
    pub exact: bool,
    /// Outward bound for the change in radius of this same support.
    /// No radius change is implied by a recorded endpoint movement.
    pub radius_bound_mm: Option<Q>,
}

/// No host selection or additional finish can inherit this review.
pub struct TangentReview {
    /// Maximum of the profile corrections actually used, in physical mm.
    pub profile_bound_mm: Option<Q>,
    pub body: WideNurbsBody,
    pub changes: Vec<TipChange>,
    pub declarations: Vec<GuideContact>,
    /// Typed host evidence, in the same order as the verified declarations.
    pub material_guides: Vec<GuideSupport>,
    pub isolated: Vec<SimpleVertex>,
    pub rails: Vec<SimpleRail>,
}

impl TangentReview {
    /// Names refer to source curves in saved sketches. This is separate
    /// from the displacement log, which is empty for exact input.
    pub fn sketch_contacts(&self) -> Json {
        Json::Array(
            self.declarations
                .iter()
                .zip(&self.material_guides)
                .map(|(c, source)| {
                    let mut row = crate::json::object([
                        (
                            "line_operation",
                            Json::String(source.line_operation.clone()),
                        ),
                        (
                            "disk_operation",
                            Json::String(source.disk_operation.clone()),
                        ),
                        (
                            "support_limit_mm2",
                            Json::String(source.limit_mm2.to_string()),
                        ),
                        ("line", Json::String(c.line.clone())),
                        ("guide", Json::String(c.guide.clone())),
                        ("exact", Json::Bool(c.exact)),
                    ]);
                    if let (Json::Object(o), Some(r)) = (&mut row, &c.radius_bound_mm) {
                        o.insert("radius_bound_mm".into(), Json::String(r.to_string()));
                    }
                    row
                })
                .collect(),
        )
    }

    /// Preserve the source span identifiers, both endpoints and each
    /// local squared length in the right-handed section frame, in mm.
    pub fn change_record(&self) -> String {
        let mut changes = String::from("previous\tnext\tx\ty\tX\tY\tlocal_mm2\n");
        for e in &self.changes {
            let [a, b] = &e.from;
            let [x, y] = &e.to;
            changes.push_str(&format!(
                "{}\t{}\t{a}\t{b}\t{x}\t{y}\t{}\n",
                e.previous, e.next, e.local_mm2
            ));
        }
        changes
    }

    /// Maximum squared endpoint movement in physical mm². Every
    /// translated segment lies in the same envelope by convexity.
    pub fn maximum_movement_squared(&self) -> Option<Q> {
        self.changes
            .iter()
            .map(|e| norm(&planar::sub(&e.to, &e.from)))
            .max()
    }
}

// A profile correction and an endpoint correction may be reported
// independently only when the complete swept segment clears the arc
// enclosure. Work in the same section frame, before rigid restoration.
fn independent(features: &[Feature], frame: &Frame, changes: &[TipChange]) -> Result<()> {
    if changes.is_empty() {
        return Ok(());
    }
    let spans = || {
        features
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|l| &l.spans)
    };
    let mut swept = BTreeMap::<_, Vec<P>>::new();
    for change in changes {
        for name in [&change.previous, &change.next] {
            for p in [&change.from, &change.to] {
                swept
                    .entry(name)
                    .or_default()
                    .push([0, 1].map(|i| (&p[i] - &frame.origin[i]) / &frame.unit));
            }
        }
    }
    for (id, hull) in &mut swept {
        let line = spans()
            .find(|s| &s.entity_id == *id && s.controls.len() == 2)
            .ok_or("lost moving carrier")?;
        hull.extend(ends(line));
    }
    placement::clear_enclosures(features, swept.values().map(Vec::as_slice))
}

/// The caller retains the original history and both correction ledgers.
pub fn tangent_review(export: &Json) -> Result<TangentReview> {
    reviewed(export, false)?.ok_or_else(|| "missing tangent proposal".into())
}

/// Adjacent closing joints and line guides resolved against active
/// material are construction inputs. An ordinary smooth continuation
/// or an unused construction curve does not request a new partition.
pub(crate) fn sketch_transition(export: &Json) -> Result<Option<TangentReview>> {
    reviewed(export, true)
}

fn reviewed(export: &Json, declared: bool) -> Result<Option<TangentReview>> {
    let (input, frame) = units::normalize(export)?;
    let (features, bound) = ordered_with_enclosure(&input)?;
    let apex = features.iter().any(|f| f.joints.iter().any(|j| j.apex));
    if declared && !apex && features.iter().all(|f| f.tangencies.is_empty()) {
        return Ok(None);
    }
    let original = prepare_loops(&features, false, false)?;
    let targets = guide::collect(&original.loops, &original.ids, &features)?;
    if declared && !apex && targets.endpoints.is_empty() && targets.interior.is_empty() {
        return Ok(None);
    }
    let mut review = proposals(&features, &frame, original, &targets)?;
    if let Some(b) = &bound {
        review.profile_bound_mm = review.profile_bound_mm.max(Some(b * &frame.unit));
    }
    if bound.is_some() {
        independent(&features, &frame, &review.changes)?;
    }
    // An inferred, unrelated proximity cannot pre-empt a layout
    // without movement. Defer those changes to ordinary recovery.
    if declared
        && review.changes.iter().any(|tip| {
            !targets.endpoints.values().any(|t| {
                tip.previous == t.previous
                    && tip.next == t.next
                    && (0..2).all(|d| tip.from[d] == &frame.origin[d] + &frame.unit * &t.before[d])
            })
        })
    {
        return Ok(None);
    }
    Ok(Some(review))
}

// Before rotating the whole section, try the other seam of complete
// guide circles. Both seam choices use the same material and contacts.
// Only a deferred grid or an unrefined proposal permits a full retry.
fn proposals(
    features: &[Feature],
    frame: &Frame,
    original: Prepared,
    targets: &guide::Guides,
) -> Result<TangentReview> {
    let mut input = Some(original);
    let mut failures = [String::new(), String::new()];
    use quality::Attempts;
    enum Pass {
        Preferred,
        Alternate,
        Complete,
    }
    let mut attempts = [Attempts::default(); 2];
    for pass in [Pass::Preferred, Pass::Alternate, Pass::Complete] {
        for (i, spread) in [false, true].into_iter().enumerate() {
            if spread && targets.endpoints.is_empty() {
                continue;
            }
            let trial = &mut attempts[i];
            let retry = match pass {
                Pass::Preferred => Some(trial),
                Pass::Alternate if trial.stations => {
                    trial.alternate = true;
                    Some(trial)
                }
                Pass::Complete if trial.used => None,
                _ => continue,
            };
            let prepared = match input.take() {
                Some(first) => first,
                None => prepare_loops(features, false, false)?,
            };
            match transition(features, frame, prepared, targets, spread, retry) {
                Ok(review) => return Ok(review),
                Err(why) => failures[i] = why,
            }
        }
    }
    let [first, other] = failures;
    if other.is_empty() || other == first {
        Err(first)
    } else {
        Err(format!("{first}. Alternate seams: {other}"))
    }
}

fn transition(
    features: &[Feature],
    frame: &Frame,
    input: Prepared,
    targets: &guide::Guides,
    spread: bool,
    mut provisional: Option<&mut quality::Attempts>,
) -> Result<TangentReview> {
    let Prepared {
        skeleton,
        mut loops,
        ids,
        sources,
        ..
    } = input;
    let radial = foot::apply(features, &mut loops, &ids, targets)?;
    let changes = contact::project(features, &mut loops, frame, &targets.endpoints, spread)?;
    if radial.is_some() && !changes.is_empty() {
        return Err("simultaneous disk and endpoint correction".into());
    }
    let mut declarations = guide::witnesses(&loops, &targets.endpoints)?;
    for item in features.iter().flat_map(|f| &f.joints) {
        item.check(&loops)?;
    }
    // Revalidate simple loops and their orientation on the changed input.
    for path in &loops {
        if !orientation(&skeleton, path)? {
            return Err("tip placement changed the loop orientation".into());
        }
    }
    let rebuild = |mut regions: Vec<meeting::Region>,
                   shared: BTreeSet<String>,
                   sources: Sources,
                   joint: Option<&meeting::Joint>| {
        let mut edits = station::identify(&mut regions)?;
        if edits.is_empty() && changes.is_empty() {
            return Err("no closing angle on a shared wall".into());
        }
        let mut columns = vec![];
        for (band, edges) in regions {
            columns.extend(cells(&skeleton, band, edges)?);
        }
        let (body, singular) = restore_columns(
            columns,
            shared,
            sources,
            frame,
            &mut edits,
            provisional.as_deref_mut(),
        )?;
        if let Some(joint) = joint {
            joint.check(frame, &body, &singular)?;
        }
        let witnesses = joint
            .map(|j| j.witnesses(&targets.interior))
            .unwrap_or_default();
        Ok((body, singular, witnesses))
    };
    let (body, singular, mut witnesses) = meeting::assemble(
        features,
        &skeleton,
        &loops,
        &ids,
        sources,
        targets.endpoints.is_empty() && changes.is_empty(),
        rebuild,
    )?;
    let profile_bound_mm = radial.map(|b| b * &frame.unit);
    if let Some(b) = &profile_bound_mm {
        let [w] = witnesses.as_mut_slice() else {
            return Err("unconfirmed contact on adjusted disk".into());
        };
        w.radius_bound_mm = Some(b.clone());
    }
    declarations.extend(witnesses);
    Ok(TangentReview {
        profile_bound_mm,
        body,
        changes,
        material_guides: targets.supports(&declarations, &loops, &ids, features, frame)?,
        declarations,
        isolated: singular.vertices,
        rails: singular.rails,
    })
}

fn restore_columns(
    columns: Vec<Column>,
    shared: BTreeSet<String>,
    sources: Sources,
    frame: &Frame,
    edits: &mut station::Edits,
    mut provisional: Option<&mut quality::Attempts>,
) -> Result<(WideNurbsBody, ContactSpans)> {
    capacity::screen(&columns, frame)?;
    let keys = edits.keys().cloned().collect::<BTreeSet<_>>();
    let tracked = edits
        .iter()
        .filter(|(_, s)| s.exterior)
        .map(|(k, _)| k.0.clone())
        .collect();
    let (mut body, _) = join_planned(
        columns,
        shared,
        sources,
        true,
        tracked,
        |i, sketch, domains| {
            let carrier = keys
                .iter()
                .any(|key| domains.get(key).is_some_and(|v| v.contains(&i)));
            scaffold(i, sketch, carrier, provisional.as_deref_mut())
        },
        |walls| station::locate(edits, walls, frame),
    )?;
    restore_world(&mut body, frame)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    restore::apply(&mut body, edits)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let singular = match certify_contact_spans(&body) {
        Ok(v) => v,
        Err(first) => {
            if !curvature::balance(&mut body, edits)? {
                return Err(format!("transition determinant: {first}"));
            }
            body.validate_structure()?;
            body.validate_interface_orientation()?;
            certify_contact_spans(&body).map_err(|e| {
                format!("transition determinant: {first}, after mixed derivative: {e}")
            })?
        }
    };
    Ok((body, singular))
}

// Only a column incident to a verified closing wall can use a strict
// unrefined witness. The final body always requires an exact determinant
// certificate on all restored spans, independent of this proposal.
fn scaffold(
    i: usize,
    sketch: Sketch,
    carrier: bool,
    provisional: Option<&mut quality::Attempts>,
) -> Result<WideNurbsBody> {
    if quality::resolvable_corners(&sketch) {
        let result = if let Some(trial) = provisional.filter(|_| carrier) {
            match quality::provisional::<i128>(&sketch, trial) {
                Ok(body) => return Ok(body),
                // The temporary prism is inconclusive. Keep it out of
                // the body and try the other seam before the full search.
                Err(why @ quality::Failure::Indeterminate(_)) => {
                    trial.used = true;
                    return Err(format!("transient grid: {why:?}"));
                }
                Err(why) => symmetry::recover::<i128>(sketch.clone(), false, format!("{why:?}")),
            }
        } else {
            symmetry::plan::<i128>(sketch.clone(), false, true)
        };
        match result {
            Ok(checked) => return Ok(checked.body),
            Err(first) if !carrier => return Err(format!("column {i}: {first}")),
            Err(_) => (),
        }
    }
    if !carrier {
        return Err(format!(
            "column {i}: acute material corner outside a transition"
        ));
    }
    quality::trial(sketch).map_err(|e| format!("transient column {i}: {e}"))
}
