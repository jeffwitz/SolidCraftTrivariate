//! Revision-local operation tree. No host ordinal or presentation geometry
//! identifies a sketch edge. Replacement preserves the complete typed request.
use super::{
    EdgeOperation, Json, NativeFeature, NativeOperation, Result, SectionHistory, SectionSource,
};
use crate::{
    curved_skeleton::decimal, edge_ops::RationalMeasure, exact::bezier::Q, tolerance::QUANTUM,
};
use num_traits::ToPrimitive;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesignKind {
    Extrusion,
    ProfileDepth,
    LateralDepth,
    ThroughRadius,
    Pocket,
    Fillet,
    Chamfer,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Address {
    Height,
    Profile(usize),
    Corner(usize),
    Rail(usize, usize),
    Edit(usize),
}

/// A row is meaningful only on the revision from which it was read.
/// Pocket lengths are depth then radius, chamfers follow wall order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesignRow {
    pub kind: DesignKind,
    pub target: String,
    pub ticks: Vec<i128>,
    address: Address,
}

fn ticks(v: &Q) -> Result<i128> {
    let n = v * Q::from_integer(QUANTUM.denominator.into());
    if !n.is_integer() {
        return Err("dimension_off_quantum");
    }
    n.to_integer().to_i128().ok_or("dimension_overflow")
}

fn measure(n: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: QUANTUM.denominator,
    }
}

fn rational(n: i128) -> Q {
    Q::new(n.into(), QUANTUM.denominator.into())
}

fn edge_fields(operation: EdgeOperation) -> Result<(DesignKind, Vec<i128>)> {
    let length = |m: RationalMeasure| ticks(&Q::new(m.numerator.into(), m.denominator.into()));
    Ok(match operation {
        EdgeOperation::Fillet { radius_mm } => (DesignKind::Fillet, vec![length(radius_mm)?]),
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => (
            DesignKind::Chamfer,
            vec![length(setback_first_mm)?, length(setback_second_mm)?],
        ),
    })
}

fn replace_edge(op: EdgeOperation, lengths: &[i128]) -> Result<EdgeOperation> {
    Ok(match (op, lengths) {
        (EdgeOperation::Fillet { .. }, [r]) => EdgeOperation::Fillet {
            radius_mm: measure(*r),
        },
        (EdgeOperation::Chamfer { .. }, [a, b]) => EdgeOperation::Chamfer {
            setback_first_mm: measure(*a),
            setback_second_mm: measure(*b),
        },
        _ => return Err("dimension_count"),
    })
}

impl DesignRow {
    /// Short label for independently driven edges at a common vertex.
    pub fn edge_label(&self) -> Option<&str> {
        match self.address {
            Address::Corner(_) => Some("Z"),
            Address::Rail(_, _) => Some(&self.target),
            _ => None,
        }
    }

    fn edit(i: usize, op: &NativeOperation) -> Result<Self> {
        use NativeOperation::*;
        let (target, (kind, ticks)) = match op {
            BlindPocket { request: r } => (
                r.pocket.contour.clone(),
                (
                    DesignKind::Pocket,
                    vec![ticks(&r.pocket.depth)?, ticks(&r.pocket.radius)?],
                ),
            ),
            ThroughCut { request: r } => (
                r.cut.contour.clone(),
                (DesignKind::ThroughRadius, vec![ticks(&r.cut.radius)?]),
            ),
            TransverseProfile { request: r } => (
                r.contour.clone(),
                (DesignKind::LateralDepth, vec![ticks(&r.depth)?]),
            ),
            PassageRound { key, operation } => (key.join(" / "), edge_fields(*operation)?),
            CapTreatment {
                selection,
                entities,
                operation,
            }
            | StockJunction {
                selection,
                entities,
                operation,
                ..
            } => {
                let cap = if selection.upper { "+" } else { "−" };
                let target = format!("{} {cap} {}", selection.wall_feature, entities.join(", "));
                (target.trim_end().to_owned(), edge_fields(*operation)?)
            }
        };
        Ok(Self {
            address: Address::Edit(i),
            kind,
            target,
            ticks,
        })
    }
}

// Through loops are intrinsic to the section. A blind loop remains
// attached to its original cap and keeps its driving depth on resize.
fn interval(op: &Json, height: i128) -> Result<(i128, i128)> {
    let [a, b] = op.field("z_interval_mm")?.items()? else {
        return Err("invalid_profile_interval");
    };
    let (a, b) = (ticks(&decimal(a)?)?, ticks(&decimal(b)?)?);
    if op.field("operation")?.text()? != "remove"
        || a < 0
        || a >= b
        || b > height
        || (a != 0 && b != height)
    {
        return Err("unsupported_section_layers");
    }
    Ok((a, b))
}

/// Use the same exact tick spelling on initial compilation and on edits.
/// Otherwise reversing an edit can change the digest of the same dimensions.
pub(super) fn canonical_through_extents(base: &Json) -> Result<Json> {
    let height = ticks(&decimal(base.field("height_mm")?)?)?;
    resized(base, Address::Height, height)
}

fn resized(base: &Json, address: Address, length: i128) -> Result<Json> {
    let old = ticks(&decimal(base.field("height_mm")?)?)?;
    let height = if address == Address::Height {
        length
    } else {
        old
    };
    let exp = super::super::sketch_input::exponent(QUANTUM.denominator)?;
    let number = |n: i128| Json::Number(format!("{n}e-{exp}"));
    let Json::Object(mut recipe) = base.clone() else {
        return Err("invalid_section");
    };
    recipe.insert("height_mm".into(), number(height));
    let Some(Json::Array(ops)) = recipe.get_mut("operations") else {
        return Err("invalid_section");
    };
    for (i, op) in ops.iter_mut().enumerate() {
        let (a, b) = interval(op, old)?;
        let depth = if address == Address::Profile(i) {
            length
        } else {
            b - a
        };
        let extent = if a == 0 && b == old {
            [0, height]
        } else if depth >= height {
            return Err("blind_depth_reaches_opposite_cap");
        } else if a == 0 {
            [0, depth]
        } else {
            [height - depth, height]
        };
        let Json::Object(fields) = op else {
            return Err("invalid_section");
        };
        fields.insert(
            "z_interval_mm".into(),
            Json::Array(extent.map(number).to_vec()),
        );
    }
    Ok(Json::Object(recipe))
}

impl NativeFeature {
    /// Enumerate the effective recipe in replay order, including treatments
    /// of individual vertical edges before the subsequent volume operations.
    pub fn design_rows(&self) -> Result<Vec<DesignRow>> {
        let base = self.section.base_recipe();
        let height = ticks(&decimal(base.field("height_mm")?)?)?;
        let mut rows = vec![DesignRow {
            kind: DesignKind::Extrusion,
            target: base.field("outer")?.field("id")?.text()?.to_owned(),
            address: Address::Height,
            ticks: vec![height],
        }];
        for (i, op) in base.field("operations")?.items()?.iter().enumerate() {
            let (a, b) = interval(op, height)?;
            if b - a != height {
                rows.push(DesignRow {
                    kind: DesignKind::ProfileDepth,
                    target: op.field("id")?.text()?.to_owned(),
                    address: Address::Profile(i),
                    ticks: vec![b - a],
                });
            }
        }
        for (i, step) in self.section.steps().iter().enumerate() {
            let (kind, ticks) = edge_fields(step.operation)?;
            rows.push(DesignRow {
                kind,
                ticks,
                address: Address::Corner(i),
                target: format!("{} · {} / {}", step.contour, step.first, step.second),
            });
        }
        for (i, edit) in self.edits().iter().enumerate() {
            if let NativeOperation::CapTreatment {
                selection,
                entities,
                operation,
            } = &edit.operation
            {
                let contour = super::contour_of(&selection.wall_feature)?;
                if !self.section.profile_links(contour, entities)?.is_empty() {
                    // Persistence groups equal profiles. Keep each original
                    // rail editable, including after a size crosses its peer.
                    let (kind, ticks) = edge_fields(*operation)?;
                    for (j, id) in entities.iter().enumerate() {
                        let cap = if selection.upper { "+" } else { "−" };
                        rows.push(DesignRow {
                            kind,
                            target: format!("{cap}{id}"),
                            ticks: ticks.clone(),
                            address: Address::Rail(i, j),
                        });
                    }
                    continue;
                }
            }
            rows.push(DesignRow::edit(i, &edit.operation)?);
        }
        Ok(rows)
    }

    /// Replace the selected dimensions (integer multiples of QUANTUM).
    /// A rejected change cannot affect the source feature or its stored revision.
    pub fn with_design_lengths(&self, index: usize, lengths: &[i128]) -> Result<Self> {
        let rows = self.design_rows()?;
        let row = rows.get(index).ok_or("unknown_design_row")?;
        if lengths.len() != row.ticks.len() || lengths.iter().any(|&v| v <= 0) {
            return Err("invalid_design_lengths");
        }
        if lengths == row.ticks {
            return Ok(self.clone());
        }
        if self.section.crossing {
            let mut request = self.lateral_request()?.clone();
            let mut base = self.section.base_recipe().clone();
            match row.address {
                Address::Height => base = resized(&base, row.address, lengths[0])?,
                Address::Edit(0) => request.depth = rational(lengths[0]),
                _ => return Err("unsupported crossing dimension"),
            }
            return self.deform_crossing(base, request);
        }
        let mut next = self.clone();
        if self.is_locked_section() {
            if row.address != Address::Height {
                return Err("not a locked section height");
            }
            next.edit_locked_section(resized(
                self.section.base_recipe(),
                row.address,
                lengths[0],
            )?)?;
            return Ok(next);
        }
        match row.address {
            Address::Height | Address::Profile(_) => {
                let base = resized(self.section.base_recipe(), row.address, lengths[0])?;
                next.section_change(|s| {
                    let mut changed = SectionHistory::new(base)?;
                    for step in s.steps() {
                        changed.push(step.clone())?;
                    }
                    *s = changed;
                    Ok(())
                })?;
            }
            Address::Corner(i) => {
                next.replace_step(i, replace_edge(self.section.steps()[i].operation, lengths)?)?
            }
            Address::Rail(i, j) => {
                let NativeOperation::CapTreatment {
                    selection,
                    entities,
                    operation,
                } = &self.edits()[i].operation
                else {
                    return Err("unknown_design_row");
                };
                next.continue_cap(
                    super::contour_of(&selection.wall_feature)?,
                    selection.upper,
                    replace_edge(*operation, lengths)?,
                    vec![entities[j].clone()],
                )?;
            }
            Address::Edit(i) => {
                let mut op = self.edits()[i].operation.clone();
                match &mut op {
                    NativeOperation::BlindPocket { request: r } => {
                        r.pocket.depth = rational(lengths[0]);
                        r.pocket.radius = rational(lengths[1]);
                    }
                    NativeOperation::ThroughCut { request: r } => {
                        r.cut.radius = rational(lengths[0])
                    }
                    NativeOperation::TransverseProfile { request: r } => {
                        r.depth = rational(lengths[0])
                    }
                    NativeOperation::CapTreatment {
                        selection,
                        entities,
                        operation,
                    } if !entities.is_empty() => {
                        // A size edit can reverse the order of two round
                        // profiles. Recompose the original selection just
                        // as for a pick, then replay any later openings.
                        next.continue_cap(
                            super::contour_of(&selection.wall_feature)?,
                            selection.upper,
                            replace_edge(*operation, lengths)?,
                            entities.clone(),
                        )?;
                        return Ok(next);
                    }
                    NativeOperation::StockJunction { operation, .. }
                    | NativeOperation::CapTreatment { operation, .. }
                    | NativeOperation::PassageRound { operation, .. } => {
                        *operation = replace_edge(*operation, lengths)?
                    }
                }
                next.history
                    .replace_operation(i, op, Some(&SectionSource(&next.section)))?;
            }
        }
        Ok(next)
    }
}
