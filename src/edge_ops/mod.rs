//! Frozen, family-independent API for native chamfer and fillet operations.
//!
//! These types describe a request and its complete outcome. Geometry
//! constructors live in submodules and must not mutate the request operand.

pub(crate) mod cartesian_axes;
pub mod concentric;
pub(crate) mod curved_band;
pub(crate) mod curved_cap;
pub(crate) mod curved_collar;
pub(crate) mod curved_collar_assembly;
pub(crate) mod curved_collar_parent;
pub(crate) mod curved_parent_edit;
pub(crate) mod curved_rim_certificate;
pub(crate) mod curved_volume;
pub mod curves;
pub(crate) mod exterior_parent_edit;
pub(crate) mod history;
pub mod local_edge_span;
pub mod offset;
pub mod offset_approx;
pub mod offset_clearance;
pub mod offset_nurbs;
pub mod offset_validity;
mod parent_orientation;
pub mod request;
pub mod rolling;
pub mod trihedral;
pub use request::{classify_request, treat_edges};

use crate::json::Json;

/// Exact rational scalar. Lengths in requests and bounds use millimeters;
/// volume changes use cubic millimeters. The denominator must be positive.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RationalMeasure {
    pub numerator: i128,
    pub denominator: i128,
}

impl RationalMeasure {
    /// Returns whether this value is a strictly positive rational.
    pub const fn is_positive(self) -> bool {
        self.numerator > 0 && self.denominator > 0
    }
}

/// Whether a request targets a design edge, all creases on a design face, or a
/// vertex junction. Edge identity is the persistent pair of adjacent design
/// faces plus the piece index along their common boundary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SelectionTarget {
    Edge {
        adjacent_design_faces: [String; 2],
        piece_index: usize,
    },
    Face {
        design_face: String,
    },
    /// Four explicit outer cap creases. Inner loops of the cap are excluded.
    OuterCapEdges {
        design_face: String,
        lateral_faces: [String; 4],
    },
    Vertex {
        design_vertex: String,
    },
}

/// Persistent selection plus an optional request to expand through a G1
/// tangent chain. `None` asks the resolver to use its documented default.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeTreatmentSelection {
    pub target: SelectionTarget,
    pub include_tangent_chain: Option<bool>,
}

/// Requested geometric operation. Distances are exact rational millimeters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeOperation {
    Fillet {
        radius_mm: RationalMeasure,
    },
    Chamfer {
        setback_first_mm: RationalMeasure,
        setback_second_mm: RationalMeasure,
    },
}

/// Regularity policy for the returned geometry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegularityMode {
    /// Geometry-first admission. A constructor may declare and document
    /// parameter-boundary singularities when it separately proves physical
    /// validity, exact conformity, closure, coverage, and absence of folds or
    /// overlap. This mode does not qualify a mechanical field space.
    Geometric,
    /// Reserved for a future, explicit analysis-qualification request. This
    /// mode does not gate or alter geometry-first CAD construction.
    Analysis,
}

/// One complete native operation request. The operand is an audited native
/// model in the current kernel interchange representation.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeTreatmentRequest {
    pub operand: Json,
    pub selection: EdgeTreatmentSelection,
    pub operation: EdgeOperation,
    pub regularity: RegularityMode,
    /// If absent, use the shared 1 µm `APPROX` default. Values above 10 µm
    /// require this field to be explicitly supplied.
    pub approximation_override_mm: Option<RationalMeasure>,
}

/// Kernel-recognized boundary edge class.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeClass {
    /// Tensor boundary curve with a frame defined by the two incident faces.
    T,
    /// Extrusion-parallel crease between lateral swept faces.
    V,
    /// Cap-to-lateral crease.
    C,
    /// Pocket-floor-to-wall crease.
    F,
    /// Unsupported/general case pending a qualified construction.
    X,
}

/// Source-curve classification recorded for each treated chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurveType {
    Line,
    CircularArc,
    RationalSpline,
    Other,
}

/// Whether the construction is exact or uses a certified approximation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConstructionAccuracy {
    Exact,
    CertifiedApproximation,
}

/// Status of a named geometric certificate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CertificateStatus {
    Valid,
    Negative,
    Indeterminate,
}

/// Why a vertex fan cannot yet be assembled as one treatment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JunctionKind {
    NonManifoldFan,
    UnsupportedCreaseCount,
    IncompatibleTreatmentSizes,
    UncertifiedMiter,
    UnsupportedCornerGeometry,
    FeatureIntersection,
}

/// A certificate tied to an explicit domain and method.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CertificateRecord {
    pub name: String,
    pub domain: String,
    pub method: String,
    pub status: CertificateStatus,
    pub bound: Option<RationalMeasure>,
}

/// A contact singularity declared by the construction. The description uses
/// exact block-local parameter equations (for example `u=0, v=1`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SingularSetRecord {
    pub block_id: String,
    pub parameter_equation: String,
}

/// Evidence recorded for one resolved crease chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainConstructionReport {
    pub chain_id: String,
    pub class: EdgeClass,
    pub curve_type: CurveType,
    pub accuracy: ConstructionAccuracy,
    pub approximation_bound_mm: Option<RationalMeasure>,
    pub approximation_method: Option<String>,
    pub regularity: RegularityMode,
    pub singular_sets: Vec<SingularSetRecord>,
    pub certificates: Vec<CertificateRecord>,
    pub affected_blocks: Vec<String>,
    /// Knot insertions propagated outside the directly edited parents or blocks.
    pub knot_closure_size: usize,
    /// Signed material-volume change in cubic millimeters. When the exact
    /// value is irrational (for example a circular fillet), this is a
    /// rational representative whose certified absolute error is recorded in
    /// `signed_volume_error_bound_mm3`.
    pub signed_volume_change_mm3: RationalMeasure,
    pub signed_volume_error_bound_mm3: Option<RationalMeasure>,
}

/// Evidence attached to a successfully constructed complete model.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ConstructionReport {
    pub chains: Vec<ChainConstructionReport>,
}

/// Typed refusal reasons. Extend only through the campaign coordinator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RefusalCode {
    LineageUnavailable,
    OperandNotNative,
    HostIdentificationFailed,
    UnsupportedEdgeClass,
    OffsetNotCertifiable,
    SizeExceedsLocalLimit,
    InteractionWithFeature,
    JunctionUnsupported { kind: JunctionKind },
    ClosureBudgetExceeded,
    SectionPlannerRefused,
    CertificateNegative,
    CertificateIndeterminate,
    ArithmeticOverflow,
    AnalysisModeUnavailable,
}

/// Measured quantity that caused a refusal, where one is available.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MeasuredQuantity {
    pub name: String,
    pub value: RationalMeasure,
    pub units: String,
    pub limit: Option<RationalMeasure>,
}

/// Details for an atomic refusal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RefusalDetails {
    pub crease_chains: Vec<String>,
    pub measured_quantity: Option<MeasuredQuantity>,
    pub explanation: String,
}

/// Complete result of an edge-treatment request.
#[derive(Debug, Clone, PartialEq)]
pub enum EdgeTreatmentOutcome {
    Accepted {
        model: Json,
        report: ConstructionReport,
    },
    Refused {
        code: RefusalCode,
        details: RefusalDetails,
        /// Exact input state. A refusal never publishes a partial candidate.
        previous_model: Json,
    },
}
