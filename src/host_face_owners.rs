//! Resolve inherited boundary patches to explicit source construction faces.
//!
//! This first implementation covers the matched bracket's audited root. It
//! uses the root face inventory and the inherited block suffix map; it never
//! treats STEP labels or SolidCraft record indices as semantic identity.

use crate::{boundary_shell::BoundaryShell, json::Json};
use std::collections::BTreeMap;

fn root_model(operand: &Json) -> Result<&Json, &'static str> {
    let Some(history) = operand.field("solidcraft_operand").ok() else {
        return Ok(operand);
    };
    if history.field("schema")?.text()? != "audited_native_operand_v1" {
        return Err("unsupported native operand history");
    }
    history.field("root_model")
}

fn source_block_id<'a>(block: &'a str, root_blocks: &BTreeMap<String, ()>) -> Option<&'a str> {
    let mut candidate = block;
    loop {
        if root_blocks.contains_key(candidate) {
            return Some(candidate);
        }
        let (source, suffix) = candidate.rsplit_once('#')?;
        let suffix = suffix.strip_prefix("span_").unwrap_or(suffix);
        if source.is_empty() || suffix.parse::<usize>().is_err() {
            return None;
        }
        candidate = source;
    }
}

/// Return one verified source construction-face owner per shell face.
///
/// The root audit is used once to construct its exact shell. An inherited
/// block may carry multiple numeric span suffixes (for example `#1#0`) or a
/// `#span_<n>` suffix; those suffixes are removed only while the resulting ID
/// is present in the root block inventory. A current patch inherits an owner
/// only when it lies on the same exact axis-aligned plane as that root face.
/// New treatment faces, nonplanar carriers, and unsupported root schemas have
/// no owner. Separate root feature IDs remain separate even when coplanar.
pub fn approved_face_owners(
    operand: &Json,
    shell: &BoundaryShell,
) -> Result<Vec<Option<String>>, &'static str> {
    let none = || vec![None; shell.faces.len()];
    let root = root_model(operand)?;
    if root.field("schema")?.text()? != "filleted_bracket_v1" {
        return Ok(none());
    }
    let report = match crate::interchange::audit(root) {
        Ok(report)
            if report.field("status")?.text()? == "valid"
                && report.field("method")?.text()? == "certified_fixed_extrusion_partition" =>
        {
            report
        }
        Ok(_) | Err(_) => return Ok(none()),
    };
    let root_shell = crate::boundary_shell::shell_from_faces(
        root,
        &report,
        "certified_fixed_extrusion_partition",
    )?;
    let mut root_blocks = BTreeMap::<String, ()>::new();
    for block in root.field("blocks")?.items()? {
        root_blocks.insert(block.field("id")?.text()?.to_owned(), ());
    }
    let mut root_faces = BTreeMap::<
        (String, String),
        (String, Option<(usize, crate::constraint_system::Ratio)>),
    >::new();
    for face in &root_shell.faces {
        let key = (face.block.clone(), face.side.clone());
        if root_faces
            .insert(
                key,
                (
                    face.feature.clone(),
                    crate::host_planar_faces::exact_axis_plane(face)
                        .map(|(axis, coordinate, _)| (axis, coordinate)),
                ),
            )
            .is_some()
        {
            return Err("root construction-face provenance is ambiguous");
        }
    }

    shell
        .faces
        .iter()
        .map(|face| {
            let Some(source) = source_block_id(&face.block, &root_blocks) else {
                return Ok(None);
            };
            let Some((owner, Some(root_plane))) =
                root_faces.get(&(source.to_owned(), face.side.clone()))
            else {
                return Ok(None);
            };
            if crate::host_planar_faces::exact_axis_plane(face)
                .map(|(axis, coordinate, _)| (axis, coordinate))
                .as_ref()
                != Some(root_plane)
            {
                return Ok(None);
            }
            Ok(Some(owner.clone()))
        })
        .collect()
}
