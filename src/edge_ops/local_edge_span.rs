//! Reusable local construction pieces for knot-inserted edge treatments.

pub use crate::local_edge_span_profile as profile;
pub use crate::local_edge_span_propagation as propagation;
pub(crate) mod apply;
pub mod cap_edge;
mod chamfer_support;
pub mod corner;
pub(crate) mod metric_frame;
pub mod selection;
pub(crate) mod terminal_fan;
pub(crate) mod terminal_tile;
pub mod tile;
