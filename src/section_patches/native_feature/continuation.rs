//! Reconcile successive picks by original sketch identity.
use super::*;

impl NativeFeature {
    /// One host transaction, retaining the longitudinal treatment and the
    /// incident cap assignment as independently editable operations.
    pub fn incident_edges(
        &mut self,
        step: TreatmentStep,
        upper: bool,
        rails: Vec<String>,
    ) -> Result<CapReport> {
        if rails.is_empty()
            || rails
                .iter()
                .any(|id| id != &step.first && id != &step.second)
        {
            return Err("section_pick_not_incident");
        }
        let mut next = self.clone();
        next.push_step(step.clone())?;
        let report = next.continue_cap(&step.contour, upper, step.operation, rails)?;
        *self = next;
        Ok(report)
    }

    /// Resolve from the original extrusion columns on the selected cap.
    /// Crossing and local-cut histories have separate pick contracts.
    pub fn cap_chain(
        &self,
        contour: &str,
        upper: bool,
        picks: &[String],
        tangent: bool,
    ) -> Result<Vec<String>> {
        if self
            .edits()
            .iter()
            .any(|e| matches!(e.operation, NativeOperation::TransverseProfile { .. }))
            || self.cut_index(contour).is_some()
            || self.blind_pocket_index(contour).is_some()
        {
            return Ok(picks.to_vec());
        }
        let selection = NativeCapSelection {
            wall_feature: self.wall_feature_of(contour)?,
            upper,
        };
        // A generated connector retains its own driving dimension. It is
        // not an authored tangent continuation of a selected sketch rail.
        let links = self.section.profile_links(contour, picks)?;
        super::super::native_cap::expand_chain(self.body(), &selection, picks, tangent, &links)
    }

    /// Update the picked edges without dropping adjacent assignments.
    pub fn continue_cap(
        &mut self,
        contour: &str,
        upper: bool,
        operation: EdgeOperation,
        mut picks: Vec<String>,
    ) -> Result<CapReport> {
        let Some(k) = self.cap_index(contour, upper) else {
            return self.cap_edit_entities(contour, upper, operation, picks);
        };
        let selection = NativeCapSelection {
            wall_feature: self.wall_feature_of(contour)?,
            upper,
        };
        let mut list: Vec<_> = self.edits().iter().map(|e| e.operation.clone()).collect();
        let same = |r: &NativeOperation| r.cap().is_some_and(|(s, _)| s == &selection);
        let count = list[k..].iter().take_while(|r| same(r)).count();
        if list[k + count..].iter().any(same) {
            return Err("noncontiguous_cap_history");
        }
        if picks.is_empty() && count == 1 {
            return self.cap_edit(contour, upper, operation);
        }
        let mut groups = Vec::new();
        if !picks.is_empty() {
            for old in &list[k..k + count] {
                let NativeOperation::CapTreatment {
                    entities,
                    operation: op,
                    ..
                } = old
                else {
                    unreachable!()
                };
                if entities.is_empty() {
                    return Err("partial_cap_after_whole_contour");
                }
                let rest: Vec<_> = entities
                    .iter()
                    .filter(|id| !picks.contains(id))
                    .cloned()
                    .collect();
                if std::mem::discriminant(op) == std::mem::discriminant(&operation)
                    && super::super::caps::sizes(*op)? == super::super::caps::sizes(operation)?
                {
                    picks.extend(rest)
                } else if !rest.is_empty() {
                    groups.push((*op, rest))
                }
            }
        }
        picks.sort();
        picks.dedup();
        groups.push((operation, picks));
        // Compose planes in physical height after circular meridians.
        groups.sort_by_key(|(op, _)| match op {
            EdgeOperation::Fillet { .. } => (false, super::super::caps::sizes(*op).ok()),
            _ => (true, None),
        });
        let index = k + groups.iter().position(|(op, _)| *op == operation).unwrap();
        let replacements =
            groups
                .into_iter()
                .map(|(operation, entities)| NativeOperation::CapTreatment {
                    selection: selection.clone(),
                    operation,
                    entities,
                });
        let previous = list.clone();
        list.splice(k..k + count, replacements);
        let start = previous
            .iter()
            .zip(&list)
            .take_while(|(a, b)| a == b)
            .count();
        let mut next = self.history.clone();
        let source = SectionSource(&self.section);
        if start == previous.len() && list.len() == start + 1 {
            next.push_operation(list.pop().unwrap(), Some(&source))?;
        } else if previous != list {
            next.replay(start, list, Some(&source))?;
        }
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CapReport {
            treatment: if start == previous.len() {
                "added"
            } else {
                "replaced"
            },
            index,
            edit,
        })
    }
}
