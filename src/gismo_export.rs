//! Geometry-only representation export for native NURBS parents to G+Smo XML.
//!
//! One `TensorNurbs3` geometry is written per parent. Exact source data,
//! geometry-ID mappings, interface/boundary maps and conversion audit are
//! returned as separate JSON artifacts. This module does not certify
//! injectivity, material coverage or analysis admissibility.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

use num_traits::ToPrimitive;

use crate::{
    constraint_system::Ratio,
    json::{object, Json},
    nurbs_body::{BodyStructure, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

/// A G+Smo geometry file and its separate exact native and topology artifacts.
#[derive(Clone, Debug, PartialEq)]
pub struct GismoParentRepresentation {
    /// Standard G+Smo XML containing geometries only.
    pub geometry_xml: String,
    /// Existing exact `native_nurbs_body_v1` body, with parents ID-sorted.
    pub native_body_json: Json,
    /// Explicit G+Smo geometry IDs, native IDs, axes and domains.
    pub geometry_map_json: Json,
    /// C0 interface sides and boundary-region mapping for a reader.
    pub boundary_map_json: Json,
    /// Conversion counters and unqualified geometry/analysis properties.
    pub export_audit_json: Json,
}

fn number(value: impl ToString) -> Json {
    Json::Number(value.to_string())
}

fn text(value: impl Into<String>) -> Json {
    Json::String(value.into())
}

fn array<T>(values: impl IntoIterator<Item = T>, mut encode: impl FnMut(T) -> Json) -> Json {
    Json::Array(values.into_iter().map(&mut encode).collect())
}

fn ratio_json(value: Ratio) -> Json {
    array([value.numerator(), value.denominator()], number)
}

fn interval_json(interval: [Ratio; 2]) -> Json {
    array(interval, ratio_json)
}

fn domain_json(domain: [[Ratio; 2]; 2]) -> Json {
    array(domain, interval_json)
}

fn ratio_f64(numerator: i128, denominator: i128) -> Result<f64, &'static str> {
    let ratio =
        Ratio::new(numerator, denominator).map_err(|_| "invalid rational in native NURBS body")?;
    crate::nurbs_volume::rational(ratio)
        .to_f64()
        .filter(|value| value.is_finite())
        .ok_or("native NURBS value cannot be represented as binary64")
}

fn append_real(output: &mut String, value: f64) -> Result<(), &'static str> {
    if !value.is_finite() {
        return Err("native NURBS value cannot be represented as binary64");
    }
    write!(output, "{value:.17e}").map_err(|_| "G+Smo XML serialization failed")
}

fn append_knot_vector(
    output: &mut String,
    axis: usize,
    parent: &NurbsVolume,
) -> Result<(), &'static str> {
    writeln!(
        output,
        "      <Basis type=\"BSplineBasis\" index=\"{axis}\">\n        <KnotVector degree=\"{}\">",
        parent.degrees[axis]
    )
    .map_err(|_| "G+Smo XML serialization failed")?;
    for (index, knot) in parent.knots[axis].iter().enumerate() {
        if index > 0 {
            output.push(' ');
        }
        append_real(
            output,
            crate::nurbs_volume::rational(*knot)
                .to_f64()
                .filter(|value| value.is_finite())
                .ok_or("native knot cannot be represented as binary64")?,
        )?;
    }
    output.push_str("\n        </KnotVector>\n      </Basis>\n");
    Ok(())
}

/// G+Smo's tensor basis stores axis 0 (u) as its fastest index. The native
/// tensor lattice stores axis 2 (w) fastest, so export loops w, v, then u.
fn gismo_control_order(parent: &NurbsVolume) -> impl Iterator<Item = [i64; 4]> + '_ {
    (0..parent.shape[2]).flat_map(move |w| {
        (0..parent.shape[1]).flat_map(move |v| {
            (0..parent.shape[0]).map(move |u| {
                let index = (u * parent.shape[1] + v) * parent.shape[2] + w;
                parent.controls[index]
            })
        })
    })
}

fn append_geometry(
    output: &mut String,
    gismo_id: u32,
    parent: &NurbsVolume,
) -> Result<(), &'static str> {
    writeln!(
        output,
        "  <Geometry type=\"TensorNurbs3\" id=\"{gismo_id}\">\n    <Basis type=\"TensorNurbsBasis3\">\n      <Basis type=\"TensorBSplineBasis3\">"
    )
    .map_err(|_| "G+Smo XML serialization failed")?;
    for axis in 0..3 {
        append_knot_vector(output, axis, parent)?;
    }
    output.push_str("      </Basis>\n      <weights>\n");

    let max_weight = parent
        .controls
        .iter()
        .map(|control| control[3])
        .max()
        .ok_or("empty native NURBS control lattice")?;
    for (index, control) in gismo_control_order(parent).enumerate() {
        if index > 0 {
            output.push(' ');
        }
        append_real(
            output,
            ratio_f64(i128::from(control[3]), i128::from(max_weight))?,
        )?;
    }
    output.push_str("\n      </weights>\n    </Basis>\n    <coefs geoDim=\"3\">\n");
    for control in gismo_control_order(parent) {
        for (coordinate, numerator) in control[..3].iter().enumerate() {
            if coordinate > 0 {
                output.push(' ');
            }
            append_real(
                output,
                ratio_f64(i128::from(*numerator), i128::from(control[3]))?,
            )?;
        }
        output.push('\n');
    }
    output.push_str("    </coefs>\n  </Geometry>\n");
    Ok(())
}

fn active_domain(parent: &NurbsVolume, axis: usize) -> [Ratio; 2] {
    [
        parent.knots[axis][parent.degrees[axis]],
        parent.knots[axis][parent.shape[axis]],
    ]
}

fn geometry_map_json(parents: &[&NurbsVolume]) -> Json {
    object([
        ("schema", text("gismo_geometry_map_v1")),
        ("geometry_type", text("TensorNurbs3")),
        ("parameter_axes", array(["u", "v", "w"], text)),
        ("native_control_order", text("w_fast_then_v_then_u")),
        ("gismo_control_order", text("u_fast_then_v_then_w")),
        ("gismo_ids", text("zero_based_contiguous_ordinals")),
        ("coordinate_units", text("mm")),
        (
            "parents",
            array(parents.iter().enumerate(), |(index, parent)| {
                object([
                    (
                        "gismo_id",
                        number(u32::try_from(index).expect("parent count checked before mapping")),
                    ),
                    ("native_parent_id", text(&parent.id)),
                    ("degrees", array(parent.degrees, number)),
                    ("shape", array(parent.shape, number)),
                    (
                        "active_domain",
                        array(
                            (0..3).map(|axis| active_domain(parent, axis)),
                            interval_json,
                        ),
                    ),
                    (
                        "knots",
                        array(&parent.knots, |axis| {
                            array(axis.iter().copied(), ratio_json)
                        }),
                    ),
                    (
                        "native_weight_gauge_denominator",
                        number(
                            parent
                                .controls
                                .iter()
                                .map(|control| control[3])
                                .max()
                                .unwrap_or(0),
                        ),
                    ),
                    ("weight_order", text("same_as_gismo_control_order")),
                    ("coordinate_order", text("control_major_xyz")),
                ])
            }),
        ),
    ])
}

fn gismo_id(ids: &BTreeMap<String, u32>, parent_id: &str) -> Result<u32, &'static str> {
    ids.get(parent_id)
        .copied()
        .ok_or("boundary map references an unknown native parent")
}

fn region_is_whole_side(region: &BoundaryRegion, parent: &NurbsVolume) -> bool {
    BoundaryRegion::whole(parent, region.axis, region.upper)
        .is_ok_and(|whole| region.domain == whole.domain)
}

fn side_json(region: &BoundaryRegion, ids: &BTreeMap<String, u32>) -> Result<Json, &'static str> {
    Ok(object([
        ("gismo_id", number(gismo_id(ids, &region.parent_id)?)),
        ("native_parent_id", text(&region.parent_id)),
        ("axis", number(region.axis)),
        ("upper", Json::Bool(region.upper)),
        ("domain", domain_json(region.domain)),
    ]))
}

fn interface_json(
    link: &VolumeInterface,
    ids: &BTreeMap<String, u32>,
) -> Result<Json, &'static str> {
    Ok(object([
        ("first", side_json(&link.first, ids)?),
        ("second", side_json(&link.second, ids)?),
        (
            "orientation",
            object([
                ("swap", Json::Bool(link.orientation.swap)),
                ("flip_first", Json::Bool(link.orientation.flip_first)),
                ("flip_second", Json::Bool(link.orientation.flip_second)),
            ]),
        ),
        ("continuity", text("exact_rational_c0_trace")),
    ]))
}

fn boundary_map_json(
    body: &NurbsBody,
    parents: &[&NurbsVolume],
    ids: &BTreeMap<String, u32>,
) -> Result<Json, &'static str> {
    let mut interface_sides = BTreeSet::new();
    let mut interfaces = Vec::new();
    let mut sorted_interfaces: Vec<_> = body.interfaces.iter().collect();
    sorted_interfaces.sort_by(|first, second| {
        (
            first.first.parent_id.as_str(),
            first.first.axis,
            first.first.upper,
            first.second.parent_id.as_str(),
            first.second.axis,
            first.second.upper,
        )
            .cmp(&(
                second.first.parent_id.as_str(),
                second.first.axis,
                second.first.upper,
                second.second.parent_id.as_str(),
                second.second.axis,
                second.second.upper,
            ))
    });
    for link in sorted_interfaces {
        let first = body.parent(&link.first.parent_id)?;
        let second = body.parent(&link.second.parent_id)?;
        if !region_is_whole_side(&link.first, first) || !region_is_whole_side(&link.second, second)
        {
            return Err("refused:gismo_partial_interface_not_supported_by_multipatch");
        }
        interface_sides.insert((
            link.first.parent_id.clone(),
            link.first.axis,
            link.first.upper,
        ));
        interface_sides.insert((
            link.second.parent_id.clone(),
            link.second.axis,
            link.second.upper,
        ));
        interfaces.push(interface_json(link, ids)?);
    }

    let mut external_sides = Vec::new();
    for parent in parents {
        let id = gismo_id(ids, &parent.id)?;
        for axis in 0..3 {
            for upper in [false, true] {
                if !interface_sides.contains(&(parent.id.clone(), axis, upper)) {
                    external_sides.push(object([
                        ("gismo_id", number(id)),
                        ("native_parent_id", text(&parent.id)),
                        ("axis", number(axis)),
                        ("upper", Json::Bool(upper)),
                    ]));
                }
            }
        }
    }

    let mut design_regions: Vec<_> = body.boundary_regions.iter().collect();
    design_regions.sort_by(|first, second| {
        let prefix = (
            first.region.parent_id.as_str(),
            first.region.axis,
            first.region.upper,
        )
            .cmp(&(
                second.region.parent_id.as_str(),
                second.region.axis,
                second.region.upper,
            ));
        prefix
            .then_with(|| first.region.domain[0][0].cmp_value(&second.region.domain[0][0]))
            .then_with(|| first.region.domain[0][1].cmp_value(&second.region.domain[0][1]))
            .then_with(|| first.region.domain[1][0].cmp_value(&second.region.domain[1][0]))
            .then_with(|| first.region.domain[1][1].cmp_value(&second.region.domain[1][1]))
            .then_with(|| first.feature.cmp(&second.feature))
    });
    let design_regions = design_regions
        .into_iter()
        .map(|region| {
            Ok(object([
                ("side", side_json(&region.region, ids)?),
                ("feature", text(&region.feature)),
                ("lineage", region.lineage.clone()),
                ("metadata", region.metadata.clone()),
            ]))
        })
        .collect::<Result<Vec<_>, &'static str>>()?;

    Ok(object([
        ("schema", text("gismo_boundary_map_v1")),
        (
            "multipatch_requires_whole_side_interfaces",
            Json::Bool(true),
        ),
        ("interfaces", Json::Array(interfaces)),
        ("external_sides", Json::Array(external_sides)),
        ("design_boundary_regions", Json::Array(design_regions)),
    ]))
}

fn audit_json(structure: &BodyStructure, body: &NurbsBody) -> Json {
    object([
        ("schema", text("gismo_export_audit_v1")),
        ("status", text("representation_exported")),
        ("source_schema", text(crate::nurbs_body::codec::SCHEMA)),
        (
            "native_structure",
            object([
                ("status", text("validated")),
                ("parents", number(structure.parents)),
                ("spans", number(structure.spans)),
                ("controls", number(structure.controls)),
                (
                    "compared_interface_cells",
                    number(structure.compared_interface_cells),
                ),
                ("interfaces", number(body.interfaces.len())),
                (
                    "design_boundary_regions",
                    number(body.boundary_regions.len()),
                ),
            ]),
        ),
        (
            "numeric_transfer",
            object([
                ("target_scalar", text("IEEE-754 binary64")),
                ("xml_digits_after_decimal", number(17)),
                (
                    "rational_conversion",
                    text("BigRational to nearest binary64"),
                ),
                (
                    "weight_gauge",
                    text("each parent divides all positive weights by its maximum stored weight"),
                ),
                ("physical_deviation_bound", Json::Null),
            ]),
        ),
        (
            "qualification",
            object([
                (
                    "interface_trace_equality",
                    text("checked exactly during native structural validation"),
                ),
                (
                    "multipatch_interface_scope",
                    text("whole parent sides only"),
                ),
                ("injectivity", text("not assessed by this exporter")),
                ("material_coverage", text("not assessed by this exporter")),
                ("geometric_validity", text("not assessed by this exporter")),
                (
                    "analysis_admissibility",
                    text("not assessed by this exporter"),
                ),
            ]),
        ),
    ])
}

/// Exports a native body representation. Interfaces must occupy complete
/// parent sides so a G+Smo reader can construct `gsMultiPatch` without
/// splitting or changing the native parents. The binary64 XML is not an exact
/// replacement for the rational source and this operation is not a geometry
/// or mechanics qualification.
pub fn export_native_parent_representation(
    body: &NurbsBody,
) -> Result<GismoParentRepresentation, &'static str> {
    let structure = body.validate_structure()?;
    let mut parents: Vec<_> = body.parents.iter().collect();
    parents.sort_by(|first, second| first.id.cmp(&second.id));
    let mut canonical_body = body.clone();
    canonical_body
        .parents
        .sort_by(|first, second| first.id.cmp(&second.id));
    let ids = parents
        .iter()
        .enumerate()
        .map(|(index, parent)| {
            Ok((
                parent.id.clone(),
                u32::try_from(index).map_err(|_| "too many native parents for G+Smo IDs")?,
            ))
        })
        .collect::<Result<BTreeMap<_, _>, &'static str>>()?;

    let mut geometry_xml = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<xml>\n");
    for (index, parent) in parents.iter().enumerate() {
        let gismo_id = u32::try_from(index).map_err(|_| "too many native parents for G+Smo IDs")?;
        append_geometry(&mut geometry_xml, gismo_id, parent)?;
    }
    geometry_xml.push_str("</xml>\n");

    let geometry_map_json = geometry_map_json(&parents);
    let boundary_map_json = boundary_map_json(body, &parents, &ids)?;
    let export_audit_json = audit_json(&structure, body);
    Ok(GismoParentRepresentation {
        geometry_xml,
        native_body_json: canonical_body.to_json(),
        geometry_map_json,
        boundary_map_json,
        export_audit_json,
    })
}
