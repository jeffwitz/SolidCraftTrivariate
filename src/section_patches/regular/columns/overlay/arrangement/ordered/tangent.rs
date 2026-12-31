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
        SimpleRail, SimpleVertex,
    },
    tolerance::COLUMN_RELATIVE,
};
mod anchor;
mod contact;
mod curvature;
mod guide;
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
    /// Exact orthogonality at the point actually used by the solid.
    pub exact: bool,
}

/// No host selection or additional finish can inherit this review.
pub struct TangentReview {
    pub body: WideNurbsBody,
    pub changes: Vec<TipChange>,
    pub declarations: Vec<GuideContact>,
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
                .map(|c| {
                    crate::json::object([
                        ("line", Json::String(c.line.clone())),
                        ("guide", Json::String(c.guide.clone())),
                        ("exact", Json::Bool(c.exact)),
                    ])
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

fn relative() -> Q {
    Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    )
}

/// Opt-in recovery. The caller must report any endpoint movement and
/// independently compare the edited profile against the intended material.
pub fn tangent_review(export: &Json) -> Result<TangentReview> {
    let (input, frame) = units::normalize(export)?;
    let (features, bound) = ordered_with_enclosure(&input)?;
    let residual = bound.is_some();
    let input = prepare_loops(&features, false, false)?;
    let targets = guide::collect(&input.loops, &input.ids, &features)?;
    let first = transition(&features, &frame, input, &targets, false);
    if residual {
        if first.as_ref().is_ok_and(|r| !r.changes.is_empty()) {
            return Err("unqualified joint movement".into());
        }
        return first;
    }
    if first.is_ok() || targets.is_empty() {
        return first;
    }
    // A very short arc between a declared contact and a quadrant
    // seam may not admit an internal trial wall. Rebuild the proposal
    // in the original frame and recheck all conditions from scratch.
    let other = prepare_loops(&features, false, false)?;
    first.or_else(|reason| {
        transition(&features, &frame, other, &targets, true).map_err(|e| {
            if e == reason {
                reason
            } else {
                format!("{reason}. Alternate seams: {e}")
            }
        })
    })
}

fn transition(
    features: &[Feature],
    frame: &Frame,
    input: Prepared,
    targets: &guide::Targets,
    spread: bool,
) -> Result<TangentReview> {
    let Prepared {
        skeleton,
        mut loops,
        ids,
        sources,
        ..
    } = input;
    let changes = contact::project(&mut loops, frame, targets, spread)?;
    let declarations = guide::witnesses(&loops, targets)?;
    for item in features.iter().flat_map(|f| &f.joints) {
        item.check(&loops)?;
    }
    // Revalidate simple loops and their orientation on the changed input.
    for path in &loops {
        if !orientation(&skeleton, path)? {
            return Err("tip placement changed the loop orientation".into());
        }
    }
    let mut placed = vec![];
    let (mut regions, shared) = boundary(features, &loops, &ids, true, Some((None, &mut placed)))?;
    if !placed.is_empty() {
        return Err("tip review requires exact remaining intersections".into());
    }
    let mut edits = station::identify(&mut regions)?;
    if edits.is_empty() && changes.is_empty() {
        return Err("no closing angle on a shared wall".into());
    }
    let mut columns = vec![];
    for (band, edges) in regions {
        columns.extend(cells(&skeleton, band, edges)?);
    }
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
            scaffold(i, sketch, carrier)
        },
        |walls| station::locate(&mut edits, walls, frame),
    )?;
    restore_world(&mut body, frame)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    restore::apply(&mut body, &edits)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let singular = match certify_contact_spans(&body) {
        Ok(v) => v,
        Err(first) => {
            if !curvature::balance(&mut body, &edits)? {
                return Err(format!("transition determinant: {first}"));
            }
            body.validate_structure()?;
            body.validate_interface_orientation()?;
            certify_contact_spans(&body).map_err(|e| {
                format!("transition determinant: {first}, after mixed derivative: {e}")
            })?
        }
    };
    Ok(TangentReview {
        body,
        changes,
        declarations,
        isolated: singular.vertices,
        rails: singular.rails,
    })
}

// Only a column incident to a verified closing wall can use a strict
// unrefined witness. The final body always requires an exact determinant
// certificate on all restored spans, independent of this proposal.
fn scaffold(i: usize, sketch: Sketch, carrier: bool) -> Result<WideNurbsBody> {
    if quality::resolvable_corners(&sketch) {
        match symmetry::plan::<i128>(sketch.clone(), false, true) {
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
