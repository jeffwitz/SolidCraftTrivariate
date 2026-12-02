//! Constant-profile edits of one canonical folded NURBS parent.
//!
//! The caller owns semantic selection and whole-body clearance. In particular,
//! an added-material result is only a locally certified candidate until its
//! swept contact triangle has been checked against the other parents.

mod geometry;
mod profile;

use crate::{
    constraint_system::Ratio,
    edge_ops::EdgeOperation,
    exact::{bezier::Q, frame::Point3},
    local_edge_span_profile::{LocalEdgeProfile, ProfileRefusal},
    nurbs_volume::{NurbsVolume, NurbsVolumeError},
    spatial_certificate::SpatialCertificate,
};

pub use profile::edit_canonical_fold;

#[derive(Debug, Clone, PartialEq)]
pub enum FoldEditError {
    Parent(NurbsVolumeError),
    UnsupportedParent,
    InvalidSourceSection,
    IrrationalMetricFrame,
    Profile(ProfileRefusal),
    ContactOutsideFold,
    TailNotMonotone,
    TreatmentTouchesUnchangedBoundary,
    CoefficientOverflow,
    UnprovedSpan {
        domain: [[Ratio; 2]; 3],
        certificate: SpatialCertificate,
    },
}

impl From<NurbsVolumeError> for FoldEditError {
    fn from(error: NurbsVolumeError) -> Self {
        Self::Parent(error)
    }
}

impl From<ProfileRefusal> for FoldEditError {
    fn from(error: ProfileRefusal) -> Self {
        Self::Profile(error)
    }
}

type Result<T> = std::result::Result<T, FoldEditError>;

/// A local proof; this does not assert clearance from unrelated body parents.
#[derive(Debug, Clone, PartialEq)]
pub struct FoldCertificate {
    pub spans: Vec<([[Ratio; 2]; 3], SpatialCertificate)>,
    pub method: &'static str,
}

#[derive(Debug, Clone, PartialEq)]
pub struct EditedFold {
    pub parent: NurbsVolume,
    pub operation: EdgeOperation,
    pub corner: Point3,
    pub contacts: [Point3; 2],
    /// Translation over the entire axial parameter domain.
    pub sweep: Point3,
    pub edge_height: Q,
    /// This triangle times sweep bounds all changed material.
    pub contact_triangle: [Point3; 3],
    pub material_added: bool,
    pub right_angle: bool,
    pub contact_knots: [Ratio; 2],
    /// True exactly when the entire parent admits removal of the old crease.
    pub variant_a: bool,
    pub crease_removal_refusal: Option<NurbsVolumeError>,
    /// The metric profile has origin corner and this orthonormal planar basis.
    pub metric_basis: [Point3; 2],
    pub metric_profile: LocalEdgeProfile,
    pub circle_center: Option<Point3>,
    pub circle_radius: Option<Q>,
    pub certificate: FoldCertificate,
}
