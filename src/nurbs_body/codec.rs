//! Deterministic parent persistence; no audit-cell list is serialized.

use super::*;
use crate::{exact::vector::Coefficient, nurbs_volume::TensorParent};
use crate::{incidence::Orientation, json::object};

pub const SCHEMA: &str = "native_nurbs_body_v1";
type Result<T> = std::result::Result<T, &'static str>;

pub(crate) fn number(value: impl ToString) -> Json {
    Json::Number(value.to_string())
}
pub(crate) fn text(value: impl Into<String>) -> Json {
    Json::String(value.into())
}
pub(crate) fn array<T>(values: impl IntoIterator<Item = T>, f: impl FnMut(T) -> Json) -> Json {
    Json::Array(values.into_iter().map(f).collect())
}
pub(crate) fn ratio(value: Ratio) -> Json {
    array([value.numerator(), value.denominator()], number)
}
pub(crate) fn parse_ratio(value: &Json) -> Result<Ratio> {
    let [n, d] = value.items()? else {
        return Err("expected rational pair");
    };
    let denominator: i128 = d.number()?;
    if denominator <= 0 {
        return Err("nonpositive rational denominator");
    }
    Ratio::new(n.number()?, denominator)
}
/// Authored dimensions can use decimal tokens or exact positive-denominator
/// pairs. Stored knot vectors continue to require the canonical pair format.
pub(crate) fn exact_scalar(value: &Json) -> Result<crate::exact::bezier::Q> {
    match value {
        Json::Array(_) => Ok(crate::nurbs_volume::rational(parse_ratio(value)?)),
        _ => crate::curved_skeleton::decimal(value),
    }
}
pub(crate) fn tuple<T, const N: usize>(
    value: &Json,
    f: impl FnMut(&Json) -> Result<T>,
) -> Result<[T; N]> {
    let items = value.items()?;
    if items.len() != N {
        return Err("invalid tuple size");
    }
    items
        .iter()
        .map(f)
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "invalid tuple size")
}

pub fn parent_json<C: Coefficient>(parent: &TensorParent<C>) -> Json {
    object([
        ("id", text(&parent.id)),
        ("degrees", array(parent.degrees, number)),
        (
            "knots",
            array(&parent.knots, |axis| array(axis.iter().copied(), ratio)),
        ),
        ("shape", array(parent.shape, number)),
        (
            "controls",
            array(&parent.controls, |point| array(point, number)),
        ),
    ])
}

pub fn parse_parent(value: &Json) -> Result<NurbsVolume> {
    parse_tensor_parent(value)
}

/// Decode integer tokens directly at the selected storage width.
pub fn parse_tensor_parent<C: Coefficient>(value: &Json) -> Result<TensorParent<C>> {
    value.keys(&["id", "degrees", "knots", "shape", "controls"])?;
    let parent = TensorParent {
        id: value.field("id")?.text()?.to_owned(),
        degrees: tuple(value.field("degrees")?, Json::number)?,
        knots: tuple(value.field("knots")?, |axis| {
            axis.items()?.iter().map(parse_ratio).collect()
        })?,
        shape: tuple(value.field("shape")?, Json::number)?,
        controls: value
            .field("controls")?
            .items()?
            .iter()
            .map(|point| tuple(point, Json::number))
            .collect::<Result<_>>()?,
    };
    parent
        .validate()
        .map_err(|_| "invalid persisted NURBS parent")?;
    Ok(parent)
}

pub(crate) fn region_json(region: &BoundaryRegion) -> Json {
    object([
        ("parent", text(&region.parent_id)),
        ("axis", number(region.axis)),
        ("upper", Json::Bool(region.upper)),
        (
            "domain",
            array(region.domain, |interval| array(interval, ratio)),
        ),
    ])
}

pub(crate) fn parse_region(value: &Json) -> Result<BoundaryRegion> {
    value.keys(&["parent", "axis", "upper", "domain"])?;
    Ok(BoundaryRegion {
        parent_id: value.field("parent")?.text()?.to_owned(),
        axis: value.field("axis")?.number()?,
        upper: value.field("upper")?.bool()?,
        domain: tuple(value.field("domain")?, |interval| {
            tuple(interval, parse_ratio)
        })?,
    })
}

fn interface_json(link: &VolumeInterface) -> Json {
    let o = link.orientation;
    object([
        ("first", region_json(&link.first)),
        ("second", region_json(&link.second)),
        (
            "orientation",
            object([
                ("swap", Json::Bool(o.swap)),
                ("flip_first", Json::Bool(o.flip_first)),
                ("flip_second", Json::Bool(o.flip_second)),
            ]),
        ),
    ])
}
fn parse_interface(value: &Json) -> Result<VolumeInterface> {
    value.keys(&["first", "second", "orientation"])?;
    let o = value.field("orientation")?;
    o.keys(&["swap", "flip_first", "flip_second"])?;
    Ok(VolumeInterface {
        first: parse_region(value.field("first")?)?,
        second: parse_region(value.field("second")?)?,
        orientation: Orientation {
            swap: o.field("swap")?.bool()?,
            flip_first: o.field("flip_first")?.bool()?,
            flip_second: o.field("flip_second")?.bool()?,
        },
    })
}
fn fold_json(fold: &FoldSegment) -> Json {
    object([
        ("parent", text(&fold.parent_id)),
        ("crease_axis", number(fold.crease_axis)),
        ("crease", ratio(fold.crease)),
        ("outer_axis", number(fold.outer_axis)),
        ("outer_upper", Json::Bool(fold.outer_upper)),
        ("axial_axis", number(fold.axial_axis)),
        ("source_blocks", array(&fold.source_blocks, text)),
    ])
}
fn parse_fold(value: &Json) -> Result<FoldSegment> {
    value.keys(&[
        "parent",
        "crease_axis",
        "crease",
        "outer_axis",
        "outer_upper",
        "axial_axis",
        "source_blocks",
    ])?;
    Ok(FoldSegment {
        parent_id: value.field("parent")?.text()?.to_owned(),
        crease_axis: value.field("crease_axis")?.number()?,
        crease: parse_ratio(value.field("crease")?)?,
        outer_axis: value.field("outer_axis")?.number()?,
        outer_upper: value.field("outer_upper")?.bool()?,
        axial_axis: value.field("axial_axis")?.number()?,
        source_blocks: value
            .field("source_blocks")?
            .items()?
            .iter()
            .map(|id| id.text().map(str::to_owned))
            .collect::<Result<_>>()?,
    })
}
fn edge_json(edge: &EmbeddedDesignEdge) -> Json {
    object([
        (
            "adjacent_design_faces",
            array(&edge.adjacent_design_faces, text),
        ),
        ("piece_index", number(edge.piece_index)),
        ("segments", array(&edge.segments, fold_json)),
    ])
}
fn parse_edge(value: &Json) -> Result<EmbeddedDesignEdge> {
    value.keys(&["adjacent_design_faces", "piece_index", "segments"])?;
    Ok(EmbeddedDesignEdge {
        adjacent_design_faces: tuple(value.field("adjacent_design_faces")?, |id| {
            id.text().map(str::to_owned)
        })?,
        piece_index: value.field("piece_index")?.number()?,
        segments: value
            .field("segments")?
            .items()?
            .iter()
            .map(parse_fold)
            .collect::<Result<_>>()?,
    })
}

impl<C: Coefficient> TensorBody<C> {
    pub fn to_json(&self) -> Json {
        object([
            ("schema", text(SCHEMA)),
            ("parents", array(&self.parents, parent_json)),
            ("interfaces", array(&self.interfaces, interface_json)),
            (
                "boundary_regions",
                array(&self.boundary_regions, |face| {
                    object([
                        ("region", region_json(&face.region)),
                        ("feature", text(&face.feature)),
                        ("lineage", face.lineage.clone()),
                        ("metadata", face.metadata.clone()),
                    ])
                }),
            ),
            ("embedded_edges", array(&self.embedded_edges, edge_json)),
        ])
    }

    pub fn from_json(value: &Json) -> Result<Self> {
        value.keys(&[
            "schema",
            "parents",
            "interfaces",
            "boundary_regions",
            "embedded_edges",
        ])?;
        if value.field("schema")?.text()? != SCHEMA {
            return Err("unknown native parent format");
        }
        let body = Self {
            parents: value
                .field("parents")?
                .items()?
                .iter()
                .map(parse_tensor_parent)
                .collect::<Result<_>>()?,
            interfaces: value
                .field("interfaces")?
                .items()?
                .iter()
                .map(parse_interface)
                .collect::<Result<_>>()?,
            boundary_regions: value
                .field("boundary_regions")?
                .items()?
                .iter()
                .map(|face| {
                    face.keys(&["region", "feature", "lineage", "metadata"])?;
                    Ok(DesignBoundaryRegion {
                        region: parse_region(face.field("region")?)?,
                        feature: face.field("feature")?.text()?.to_owned(),
                        lineage: face.field("lineage")?.clone(),
                        metadata: face.field("metadata")?.clone(),
                    })
                })
                .collect::<Result<_>>()?,
            embedded_edges: value
                .field("embedded_edges")?
                .items()?
                .iter()
                .map(parse_edge)
                .collect::<Result<_>>()?,
        };
        body.validate_structure()?;
        Ok(body)
    }
}
