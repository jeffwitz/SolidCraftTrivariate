//! Canonical trivariate parents, semantic boundary regions and exact incidence.
//!
//! Bezier cells are derived views. Structural validation is separate from the
//! construction-specific proof of global material coverage.

pub(crate) mod assembly;
pub(crate) mod axial_columns;
pub mod codec;
pub(crate) mod geometry;
pub mod layered_section;
mod lineage;
pub mod map_class;
mod planar_links;
pub mod retile;
mod ruled_skin;
pub(crate) use lineage::transported_metadata as transport_face_metadata;
mod source_domain;
mod split_shell;
pub(crate) mod straight_segment;
mod validation;
mod views;
pub(crate) use views::{layer_cells, restricted_controls, transport};

use crate::{
    constraint_system::Ratio,
    json::Json,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::{NurbsVolume, TensorParent},
};

/// A semantic face region; geometry does not manufacture its source lineage.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignBoundaryRegion {
    pub region: BoundaryRegion,
    pub feature: String,
    pub lineage: Json,
    /// Source-face metadata other than the legacy block/side assignment.
    pub metadata: Json,
}

/// One prepared segment of a design crease on a parent boundary face.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoldSegment {
    pub parent_id: String,
    pub crease_axis: usize,
    pub crease: Ratio,
    pub outer_axis: usize,
    pub outer_upper: bool,
    pub axial_axis: usize,
    pub source_blocks: Vec<String>,
}

/// Source edge identity persists after its sharp physical crease is treated.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EmbeddedDesignEdge {
    pub adjacent_design_faces: [String; 2],
    pub piece_index: usize,
    pub segments: Vec<FoldSegment>,
}

pub type NurbsBody = TensorBody<i64>;
pub type WideNurbsBody = TensorBody<i128>;

#[derive(Debug, Clone, PartialEq)]
pub struct TensorBody<C> {
    pub parents: Vec<TensorParent<C>>,
    pub interfaces: Vec<VolumeInterface>,
    pub boundary_regions: Vec<DesignBoundaryRegion>,
    pub embedded_edges: Vec<EmbeddedDesignEdge>,
}

/// Diagnostics do not silently promote structural validation to injectivity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BodyStructure {
    pub parents: usize,
    pub spans: usize,
    pub controls: usize,
    pub compared_interface_cells: usize,
}

impl<C> TensorBody<C> {
    pub fn parent(&self, id: &str) -> Result<&TensorParent<C>, &'static str> {
        self.parents
            .iter()
            .find(|parent| parent.id == id)
            .ok_or("unknown NURBS parent")
    }
}

impl NurbsBody {
    /// Read a regular legacy complex without changing any source parent ID.
    /// Legacy singular models keep their existing reader; this adapter refuses
    /// unrepresented collapsed-region metadata rather than discarding it.
    pub fn from_legacy(model: &Json) -> Result<Self, &'static str> {
        let audit = crate::complex_audit::audit_native_model(model)?;
        Self::from_audited_legacy(model, &audit)
    }

    pub(crate) fn from_audited_legacy(
        model: &Json,
        audit: &crate::complex_audit::ComplexAudit,
    ) -> Result<Self, &'static str> {
        if !audit.incidence.collapsed.is_empty() {
            return Err("collapsed legacy regions require the singular-parent adapter");
        }
        let origin = crate::edge_treatment_complex::frame_origin_z_mm(model)?;
        let parents = crate::bracket_json::decode_blocks(model)?
            .iter()
            .map(|block| {
                let mut parent =
                    NurbsVolume::from_bezier(block).map_err(|_| "invalid legacy parent")?;
                for point in &mut parent.controls {
                    point[2] = (i128::from(point[2]) + i128::from(origin) * i128::from(point[3]))
                        .try_into()
                        .map_err(|_| "world-frame parent storage overflow")?;
                }
                Ok(parent)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let whole = |side: &crate::incidence::BlockSide| BoundaryRegion {
            parent_id: side.block.clone(),
            axis: side.axis,
            upper: side.upper,
            domain: [[Ratio::zero(), Ratio::one()]; 2],
        };
        let interfaces = audit
            .incidence
            .interfaces
            .iter()
            .map(|link| VolumeInterface {
                first: whole(&link.first),
                second: whole(&link.second),
                orientation: link.orientation,
            })
            .collect();
        let boundary_regions = model
            .field("design_faces")?
            .items()?
            .iter()
            .map(|face| {
                let (axis, upper) =
                    crate::bracket_json::decode_side_name(face.field("side")?.text()?)?;
                let Json::Object(mut metadata) = face.clone() else {
                    return Err("invalid design face");
                };
                for key in ["block", "side", "feature", "lineage"] {
                    metadata.remove(key);
                }
                Ok(DesignBoundaryRegion {
                    region: BoundaryRegion {
                        parent_id: face.field("block")?.text()?.to_owned(),
                        axis,
                        upper,
                        domain: [[Ratio::zero(), Ratio::one()]; 2],
                    },
                    feature: face.field("feature")?.text()?.to_owned(),
                    lineage: face.field("lineage").cloned().unwrap_or(Json::Null),
                    metadata: Json::Object(metadata),
                })
            })
            .collect::<Result<Vec<_>, &'static str>>()?;
        let body = Self {
            parents,
            interfaces,
            boundary_regions,
            embedded_edges: Vec::new(),
        };
        body.validate_structure()?;
        Ok(body)
    }
}
