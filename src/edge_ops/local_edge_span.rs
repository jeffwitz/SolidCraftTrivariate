//! Reusable local construction pieces for knot-inserted edge treatments.

pub use crate::local_edge_span_profile as profile;
pub use crate::local_edge_span_propagation as propagation;
pub(crate) mod apply;
pub mod cap_edge;
pub mod corner;
pub(crate) mod metric_frame;
pub mod selection;
pub mod tile;
