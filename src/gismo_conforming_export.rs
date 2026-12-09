//! Prototype export of the exact temporary `NurbsBody::conforming_view`.
//!
//! This serializes the view's Bezier cells and explicit incidence sidecar. It
//! deliberately does not enable the CLI `conforming-analysis` mode or qualify
//! an analysis basis / G+Smo DOF map.

use std::collections::{BTreeMap, BTreeSet};

use crate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    gismo_export,
    incidence::Orientation,
    json::{object, Json},
    nurbs_body::NurbsBody,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

type Result<T> = std::result::Result<T, String>;

/// Prototype XML and exact provenance/topology artifacts from a temporary
/// conforming geometry view. The G+Smo interface map is explicit; field-space
/// compatibility is not qualified by this type.
#[derive(Clone, Debug, PartialEq)]
pub struct GismoConformingViewRepresentation {
    pub geometry_xml: String,
    pub geometry_map_json: Json,
    pub boundary_map_json: Json,
    pub export_audit_json: Json,
}

#[derive(Clone, Debug)]
struct ViewCell {
    block: BracketBlock,
    parent_id: String,
    domain: [[Ratio; 2]; 3],
    volume: NurbsVolume,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ViewSide {
    block_id: String,
    axis: usize,
    upper: bool,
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

fn domain3_json(domain: [[Ratio; 2]; 3]) -> Json {
    array(domain, interval_json)
}

fn json_ratio(value: &Json) -> Result<Ratio> {
    let values = value.items().map_err(str::to_owned)?;
    if values.len() != 2 {
        return Err("refused:gismo_conforming_view_invalid_ratio".into());
    }
    let numerator = values[0].number::<i128>().map_err(str::to_owned)?;
    let denominator = values[1].number::<i128>().map_err(str::to_owned)?;
    Ratio::new(numerator, denominator).map_err(str::to_owned)
}

fn json_interval(value: &Json) -> Result<[Ratio; 2]> {
    let values = value.items().map_err(str::to_owned)?;
    if values.len() != 2 {
        return Err("refused:gismo_conforming_view_invalid_interval".into());
    }
    Ok([json_ratio(&values[0])?, json_ratio(&values[1])?])
}

fn json_domain(value: &Json) -> Result<[[Ratio; 2]; 3]> {
    let axes = value.items().map_err(str::to_owned)?;
    if axes.len() != 3 {
        return Err("refused:gismo_conforming_view_invalid_domain".into());
    }
    Ok([
        json_interval(&axes[0])?,
        json_interval(&axes[1])?,
        json_interval(&axes[2])?,
    ])
}

fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn face_domain(cell: &ViewCell, axis: usize) -> [[Ratio; 2]; 2] {
    tangent_axes(axis).map(|tangent| cell.domain[tangent])
}

fn parse_side(value: &Json) -> Result<ViewSide> {
    let fields = value.items().map_err(str::to_owned)?;
    if fields.len() != 2 {
        return Err("refused:gismo_conforming_view_invalid_side".into());
    }
    let block_id = fields[0].text().map_err(str::to_owned)?.to_owned();
    let (axis, upper) =
        crate::bracket_json::decode_side_name(fields[1].text().map_err(str::to_owned)?)
            .map_err(str::to_owned)?;
    Ok(ViewSide {
        block_id,
        axis,
        upper,
    })
}

fn parse_orientation(value: &Json) -> Result<Orientation> {
    Ok(Orientation {
        swap: value
            .field("swap")
            .map_err(str::to_owned)?
            .bool()
            .map_err(str::to_owned)?,
        flip_first: value
            .field("flip_first")
            .map_err(str::to_owned)?
            .bool()
            .map_err(str::to_owned)?,
        flip_second: value
            .field("flip_second")
            .map_err(str::to_owned)?
            .bool()
            .map_err(str::to_owned)?,
    })
}

fn cells_from_view(view: &Json) -> Result<BTreeMap<String, ViewCell>> {
    let mut provenance = BTreeMap::new();
    for row in view
        .field("parent_cells")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?
    {
        let block_id = row
            .field("block")
            .map_err(str::to_owned)?
            .text()
            .map_err(str::to_owned)?
            .to_owned();
        let parent_id = row
            .field("parent")
            .map_err(str::to_owned)?
            .text()
            .map_err(str::to_owned)?
            .to_owned();
        let domain = json_domain(row.field("domain").map_err(str::to_owned)?)?;
        if provenance.insert(block_id, (parent_id, domain)).is_some() {
            return Err("refused:gismo_conforming_view_duplicate_cell_provenance".into());
        }
    }

    let blocks = crate::bracket_json::decode_blocks(view)
        .map_err(|error| format!("refused:gismo_conforming_view_invalid_block:{error}"))?;
    if blocks.len() != provenance.len() {
        return Err("refused:gismo_conforming_view_cell_mapping_count".into());
    }
    let mut cells = BTreeMap::new();
    for block in blocks {
        let (parent_id, domain) = provenance
            .remove(&block.id)
            .ok_or_else(|| "refused:gismo_conforming_view_missing_cell_provenance".to_owned())?;
        let mut volume = NurbsVolume::from_bezier(&block)
            .map_err(|error| format!("refused:gismo_conforming_view_invalid_cell:{error:?}"))?;
        volume.knots = std::array::from_fn(|axis| {
            let p = block.degrees[axis];
            [vec![domain[axis][0]; p + 1], vec![domain[axis][1]; p + 1]].concat()
        });
        volume
            .validate()
            .map_err(|error| format!("refused:gismo_conforming_view_invalid_domain:{error:?}"))?;
        if cells
            .insert(
                block.id.clone(),
                ViewCell {
                    block,
                    parent_id,
                    domain,
                    volume,
                },
            )
            .is_some()
        {
            return Err("refused:gismo_conforming_view_duplicate_cell".into());
        }
    }
    if !provenance.is_empty() {
        return Err("refused:gismo_conforming_view_unmapped_cell_provenance".into());
    }
    Ok(cells)
}

fn geometry_ordinals(cells: &BTreeMap<String, ViewCell>) -> Result<BTreeMap<String, u32>> {
    cells
        .keys()
        .enumerate()
        .map(|(index, id)| {
            Ok((
                id.clone(),
                u32::try_from(index)
                    .map_err(|_| "refused:gismo_conforming_view_too_many_cells".to_owned())?,
            ))
        })
        .collect()
}

fn ordinal<'a>(ordinals: &'a BTreeMap<String, u32>, block_id: &str) -> Result<&'a u32> {
    ordinals
        .get(block_id)
        .ok_or_else(|| "refused:gismo_conforming_view_unknown_interface_cell".into())
}

fn check_trace_degrees(
    first: &ViewSide,
    second: &ViewSide,
    orientation: Orientation,
    cells: &BTreeMap<String, ViewCell>,
) -> Result<()> {
    let a = cells
        .get(&first.block_id)
        .ok_or_else(|| "refused:gismo_conforming_view_unknown_first_cell".to_owned())?;
    let b = cells
        .get(&second.block_id)
        .ok_or_else(|| "refused:gismo_conforming_view_unknown_second_cell".to_owned())?;
    for output_axis in 0..2 {
        let source_axis = if orientation.swap {
            1 - output_axis
        } else {
            output_axis
        };
        let degree_a = a.block.degrees[tangent_axes(first.axis)[output_axis]];
        let degree_b = b.block.degrees[tangent_axes(second.axis)[source_axis]];
        if degree_a != degree_b {
            return Err(format!(
                "refused:gismo_conforming_degree_mismatch:{}:{}:{}:{}",
                first.block_id, second.block_id, degree_a, degree_b
            ));
        }
    }
    Ok(())
}

fn side_json(
    side: &ViewSide,
    cells: &BTreeMap<String, ViewCell>,
    ordinals: &BTreeMap<String, u32>,
) -> Result<Json> {
    let cell = cells
        .get(&side.block_id)
        .ok_or_else(|| "refused:gismo_conforming_view_unknown_side_cell".to_owned())?;
    Ok(object([
        ("gismo_id", number(*ordinal(ordinals, &side.block_id)?)),
        ("temporary_block_id", text(&side.block_id)),
        ("native_parent_id", text(&cell.parent_id)),
        ("axis", number(side.axis)),
        ("upper", Json::Bool(side.upper)),
        ("domain", array(face_domain(cell, side.axis), interval_json)),
    ]))
}

fn parse_interfaces(view: &Json) -> Result<Vec<(ViewSide, ViewSide, Orientation)>> {
    view.field("topology")
        .map_err(str::to_owned)?
        .field("interfaces")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?
        .iter()
        .map(|row| {
            Ok((
                parse_side(row.field("first").map_err(str::to_owned)?)?,
                parse_side(row.field("second").map_err(str::to_owned)?)?,
                parse_orientation(row.field("orientation").map_err(str::to_owned)?)?,
            ))
        })
        .collect()
}

fn interface_map_json(
    view: &Json,
    cells: &BTreeMap<String, ViewCell>,
    ordinals: &BTreeMap<String, u32>,
) -> Result<Vec<Json>> {
    let mut interfaces = Vec::new();
    for (first, second, orientation) in parse_interfaces(view)? {
        check_trace_degrees(&first, &second, orientation, cells)?;
        let parent_interface =
            cells[&first.block_id].parent_id != cells[&second.block_id].parent_id;
        interfaces.push(object([
            ("first", side_json(&first, cells, ordinals)?),
            ("second", side_json(&second, cells, ordinals)?),
            (
                "orientation",
                object([
                    ("swap", Json::Bool(orientation.swap)),
                    ("flip_first", Json::Bool(orientation.flip_first)),
                    ("flip_second", Json::Bool(orientation.flip_second)),
                ]),
            ),
            (
                "kind",
                text(if parent_interface {
                    "source_parent_interface"
                } else {
                    "temporary_cell_partition"
                }),
            ),
            ("continuity", text("exact_rational_c0_trace")),
        ]));
    }
    Ok(interfaces)
}

fn exterior_sides_json(
    view: &Json,
    cells: &BTreeMap<String, ViewCell>,
    ordinals: &BTreeMap<String, u32>,
) -> Result<Vec<Json>> {
    let mut external_sides = Vec::new();
    for value in view
        .field("topology")
        .map_err(str::to_owned)?
        .field("exterior")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?
    {
        external_sides.push(side_json(&parse_side(value)?, cells, ordinals)?);
    }
    Ok(external_sides)
}

fn design_regions_json(
    view: &Json,
    cells: &BTreeMap<String, ViewCell>,
    ordinals: &BTreeMap<String, u32>,
) -> Result<(Vec<Json>, BTreeSet<ViewSide>)> {
    let mut design_boundary_regions = Vec::new();
    let mut semantic_sides = BTreeSet::new();
    for face in view
        .field("design_faces")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?
    {
        let block_id = face
            .field("block")
            .map_err(str::to_owned)?
            .text()
            .map_err(str::to_owned)?;
        let side_name = face
            .field("side")
            .map_err(str::to_owned)?
            .text()
            .map_err(str::to_owned)?;
        let (axis, upper) =
            crate::bracket_json::decode_side_name(side_name).map_err(str::to_owned)?;
        let side = ViewSide {
            block_id: block_id.to_owned(),
            axis,
            upper,
        };
        if !semantic_sides.insert(side.clone()) {
            return Err("refused:gismo_conforming_view_duplicate_design_side".into());
        }
        let mut metadata = match face {
            Json::Object(fields) => fields.clone(),
            _ => return Err("refused:gismo_conforming_view_invalid_design_face".into()),
        };
        for key in ["block", "side", "feature", "lineage", "parent_region"] {
            metadata.remove(key);
        }
        design_boundary_regions.push(object([
            ("side", side_json(&side, cells, ordinals)?),
            (
                "feature",
                face.field("feature").map_err(str::to_owned)?.clone(),
            ),
            (
                "lineage",
                face.field("lineage").map_err(str::to_owned)?.clone(),
            ),
            (
                "source_parent_region",
                face.field("parent_region").map_err(str::to_owned)?.clone(),
            ),
            ("metadata", Json::Object(metadata)),
        ]));
    }
    Ok((design_boundary_regions, semantic_sides))
}

fn check_exterior_design_boundary(view: &Json, semantic_sides: &BTreeSet<ViewSide>) -> Result<()> {
    let external: BTreeSet<_> = view
        .field("topology")
        .map_err(str::to_owned)?
        .field("exterior")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?
        .iter()
        .map(parse_side)
        .collect::<Result<_>>()?;
    if &external != semantic_sides {
        return Err("refused:gismo_conforming_view_boundary_mapping_incomplete".into());
    }
    Ok(())
}

fn boundary_map_json(
    body: &NurbsBody,
    view: &Json,
    cells: &BTreeMap<String, ViewCell>,
    ordinals: &BTreeMap<String, u32>,
) -> Result<Json> {
    let interfaces = interface_map_json(view, cells, ordinals)?;
    let external_sides = exterior_sides_json(view, cells, ordinals)?;
    let (design_boundary_regions, semantic_sides) = design_regions_json(view, cells, ordinals)?;
    check_exterior_design_boundary(view, &semantic_sides)?;

    let mut source_interfaces: Vec<_> = body.interfaces.iter().collect();
    source_interfaces.sort_by(|a, b| interface_sort_key(a).cmp(&interface_sort_key(b)));
    Ok(object([
        ("schema", text("gismo_boundary_map_v1")),
        ("mode", text("conforming-analysis-prototype")),
        (
            "multipatch_requires_whole_side_interfaces",
            Json::Bool(true),
        ),
        ("interfaces", Json::Array(interfaces)),
        ("external_sides", Json::Array(external_sides)),
        (
            "design_boundary_regions",
            Json::Array(design_boundary_regions),
        ),
        (
            "source_parent_interfaces",
            array(source_interfaces, source_interface_json),
        ),
        (
            "source_embedded_edges",
            array(&body.embedded_edges, embedded_edge_json),
        ),
    ]))
}

fn interface_sort_key(link: &VolumeInterface) -> String {
    let region_key = |region: &BoundaryRegion| {
        let domain = region
            .domain
            .iter()
            .flatten()
            .map(|value| format!("{}/{}", value.numerator(), value.denominator()))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            "{}:{}:{}:{}",
            region.parent_id, region.axis, region.upper, domain
        )
    };
    format!(
        "{}|{}|{}|{}|{}",
        region_key(&link.first),
        region_key(&link.second),
        link.orientation.swap,
        link.orientation.flip_first,
        link.orientation.flip_second
    )
}

fn source_region_json(region: &BoundaryRegion) -> Json {
    object([
        ("native_parent_id", text(&region.parent_id)),
        ("axis", number(region.axis)),
        ("upper", Json::Bool(region.upper)),
        ("domain", array(region.domain, interval_json)),
    ])
}

fn source_interface_json(link: &VolumeInterface) -> Json {
    object([
        ("first", source_region_json(&link.first)),
        ("second", source_region_json(&link.second)),
        (
            "orientation",
            object([
                ("swap", Json::Bool(link.orientation.swap)),
                ("flip_first", Json::Bool(link.orientation.flip_first)),
                ("flip_second", Json::Bool(link.orientation.flip_second)),
            ]),
        ),
    ])
}

fn embedded_edge_json(edge: &crate::nurbs_body::EmbeddedDesignEdge) -> Json {
    object([
        (
            "adjacent_design_faces",
            array(&edge.adjacent_design_faces, text),
        ),
        ("piece_index", number(edge.piece_index)),
        (
            "segments",
            array(&edge.segments, |segment| {
                object([
                    ("native_parent_id", text(&segment.parent_id)),
                    ("crease_axis", number(segment.crease_axis)),
                    ("crease", ratio_json(segment.crease)),
                    ("outer_axis", number(segment.outer_axis)),
                    ("outer_upper", Json::Bool(segment.outer_upper)),
                    ("axial_axis", number(segment.axial_axis)),
                    ("source_blocks", array(&segment.source_blocks, text)),
                ])
            }),
        ),
    ])
}

fn geometry_map_json(cells: &BTreeMap<String, ViewCell>, ordinals: &BTreeMap<String, u32>) -> Json {
    let mut entries: Vec<_> = cells.iter().collect();
    entries.sort_by_key(|(id, _)| ordinals[*id]);
    object([
        ("schema", text("gismo_geometry_map_v1")),
        ("mode", text("conforming-analysis-prototype")),
        ("representation", text("temporary_bezier_cells")),
        ("geometry_type", text("TensorNurbs3")),
        ("parameter_axes", array(["u", "v", "w"], text)),
        ("native_control_order", text("w_fast_then_v_then_u")),
        ("gismo_control_order", text("u_fast_then_v_then_w")),
        ("gismo_ids", text("zero_based_contiguous_ordinals")),
        ("coordinate_units", text("mm")),
        (
            "parents",
            array(entries, |(block_id, cell)| {
                let degrees = cell.block.degrees;
                let knots = std::array::from_fn::<_, 3, _>(|axis| {
                    [
                        vec![cell.domain[axis][0]; degrees[axis] + 1],
                        vec![cell.domain[axis][1]; degrees[axis] + 1],
                    ]
                    .concat()
                });
                object([
                    ("gismo_id", number(ordinals[block_id])),
                    ("temporary_block_id", text(block_id)),
                    ("native_parent_id", text(&cell.parent_id)),
                    ("source_parameter_domain", domain3_json(cell.domain)),
                    ("degrees", array(degrees, number)),
                    ("shape", array(degrees.map(|degree| degree + 1), number)),
                    ("active_domain", domain3_json(cell.domain)),
                    (
                        "knots",
                        array(&knots, |axis| array(axis.iter().copied(), ratio_json)),
                    ),
                    (
                        "native_weight_gauge_denominator",
                        number(
                            cell.block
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

fn audit_json(body: &NurbsBody, cells: &BTreeMap<String, ViewCell>, boundary_map: &Json) -> Json {
    object([
        ("schema", text("gismo_export_audit_v1")),
        (
            "status",
            text("conforming_geometry_view_exported_unqualified"),
        ),
        ("mode", text("conforming-analysis-prototype")),
        ("source_schema", text(crate::nurbs_body::codec::SCHEMA)),
        (
            "native_structure",
            object([
                ("status", text("validated_by_conforming_view")),
                ("source_parent_count", number(body.parents.len())),
                ("source_interface_count", number(body.interfaces.len())),
                ("temporary_patch_count", number(cells.len())),
                (
                    "temporary_interface_count",
                    number(
                        boundary_map
                            .field("interfaces")
                            .and_then(Json::items)
                            .map_or(0, |interfaces| interfaces.len()),
                    ),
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
                    text("exact rational view controls to nearest binary64"),
                ),
                (
                    "weight_gauge",
                    text("each temporary cell divides weights by its maximum stored weight"),
                ),
                ("physical_deviation_bound", Json::Null),
            ]),
        ),
        (
            "qualification",
            object([
                (
                    "restriction",
                    text("exact rational Bezier restriction through NurbsBody::conforming_view"),
                ),
                ("temporary_interface_tangent_degree_match", text("checked")),
                (
                    "analysis_space_compatibility",
                    text("not assessed; gsMultiBasis and gsDofMapper are unverified"),
                ),
                ("injectivity", text("not assessed by this prototype")),
                ("material_coverage", text("not assessed by this prototype")),
                ("geometric_validity", text("not assessed by this prototype")),
                (
                    "analysis_admissibility",
                    text("not assessed by this prototype"),
                ),
            ]),
        ),
    ])
}

/// Serializes a temporary exact conforming geometry view without modifying the
/// source body. Faces with unequal tangential polynomial degrees are refused;
/// matching degrees alone do not qualify the G+Smo analysis space.
pub fn export_conforming_geometry_view(
    body: &NurbsBody,
) -> Result<GismoConformingViewRepresentation> {
    body.validate_interface_orientation()
        .map_err(|error| format!("refused:gismo_conforming_interface_orientation:{error}"))?;
    let view = body
        .conforming_view()
        .map_err(|error| format!("refused:gismo_conforming_view:{error}"))?;
    let cells = cells_from_view(&view)?;
    let ordinals = geometry_ordinals(&cells)?;

    let mut geometry_xml = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<xml>\n");
    for (block_id, cell) in &cells {
        let gismo_id = *ordinal(&ordinals, block_id)?;
        gismo_export::append_geometry(&mut geometry_xml, gismo_id, &cell.volume)
            .map_err(|error| format!("refused:gismo_conforming_xml:{error}"))?;
    }
    geometry_xml.push_str("</xml>\n");

    let geometry_map_json = geometry_map_json(&cells, &ordinals);
    let boundary_map_json = boundary_map_json(body, &view, &cells, &ordinals)?;
    let export_audit_json = audit_json(body, &cells, &boundary_map_json);
    Ok(GismoConformingViewRepresentation {
        geometry_xml,
        geometry_map_json,
        boundary_map_json,
        export_audit_json,
    })
}

#[cfg(test)]
mod tests;
