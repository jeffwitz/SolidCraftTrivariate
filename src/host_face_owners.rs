//! Resolve inherited boundary patches to explicit source construction faces.
//!
//! This first implementation covers the matched bracket's audited root. It
//! uses the root face inventory and the inherited block suffix map; it never
//! treats STEP labels or SolidCraft record indices as semantic identity.

use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    json::Json,
};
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

/// Exact axis-aligned plane carrier `(axis, coordinate numerator, denominator)`.
/// The result is available only for a nondegenerate tensor patch.
fn axis_plane(face: &ShellFace) -> Option<(usize, i128, i128)> {
    let [p, q] = face.degrees;
    if p == 0 || q == 0 {
        return None;
    }
    let first = *face.controls.first()?;
    let weight = i128::from(first[3]);
    if weight == 0 {
        return None;
    }
    let mut fixed_axis = None;
    for axis in 0..3 {
        let coordinate = i128::from(first[axis]);
        if face.controls.iter().all(|h| {
            i128::from(h[axis]).checked_mul(weight) == coordinate.checked_mul(i128::from(h[3]))
        }) {
            if fixed_axis.is_some() {
                return None;
            }
            fixed_axis = Some((axis, coordinate));
        }
    }
    let (axis, mut numerator) = fixed_axis?;
    let a = (axis + 1) % 3;
    let b = (axis + 2) % 3;
    let at = |i: usize, j: usize| face.controls[i * (q + 1) + j];
    let origin = at(0, 0);
    let delta = |h: [i64; 4], coordinate: usize| {
        i128::from(h[coordinate])
            .checked_mul(i128::from(origin[3]))?
            .checked_sub(i128::from(origin[coordinate]).checked_mul(i128::from(h[3]))?)
    };
    let du_a = delta(at(1, 0), a)?;
    let du_b = delta(at(1, 0), b)?;
    let dv_a = delta(at(0, 1), a)?;
    let dv_b = delta(at(0, 1), b)?;
    if du_a
        .checked_mul(dv_b)?
        .checked_sub(du_b.checked_mul(dv_a)?)?
        == 0
    {
        return None;
    }
    let mut denominator = weight;
    let mut x = numerator;
    let mut y = denominator;
    while y != 0 {
        (x, y) = (y, x % y);
    }
    let divisor = x.abs().max(1);
    numerator /= divisor;
    denominator /= divisor;
    if denominator < 0 {
        numerator = -numerator;
        denominator = -denominator;
    }
    Some((axis, numerator, denominator))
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
    let mut root_faces = BTreeMap::<(String, String), (String, Option<(usize, i128, i128)>)>::new();
    for face in &root_shell.faces {
        let key = (face.block.clone(), face.side.clone());
        if root_faces
            .insert(key, (face.feature.clone(), axis_plane(face)))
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
            if axis_plane(face).as_ref() != Some(root_plane) {
                return Ok(None);
            }
            Ok(Some(owner.clone()))
        })
        .collect()
}
