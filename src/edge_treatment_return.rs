//! Offset a registered circular return and its two tangent straight runs.
//!
//! The legacy bracket stores the arc as two rational spans with frozen
//! weights. Homothety about its design center preserves those coefficients,
//! including their original round-off. Moving the adjacent straight runs by
//! the same distance preserves their common tangent throughout the edit.

use crate::boundary_shell::BoundaryShell;
use crate::json::Json;
use std::collections::BTreeSet;

/// Homogeneous XY displacement per millimetre of profile inset. The common
/// denominator is the design radius. The extrusion height is handled by the
/// cap sweep, independently of this cross-section construction.
pub(crate) struct CircularReturn {
    pub upper: bool,
    pub radius: i64,
    center: [i64; 2],
    arc_controls: BTreeSet<[i64; 3]>,
}

fn project_xy(h: [i64; 4]) -> [i64; 3] {
    let mut divisor = h[3];
    for coordinate in &h[..2] {
        let mut a = coordinate.rem_euclid(divisor);
        while a != 0 {
            (divisor, a) = (a, divisor % a);
        }
    }
    [h[0] / divisor, h[1] / divisor, h[3] / divisor]
}

impl CircularReturn {
    /// The fixed bracket schema is audited before shell construction. Its
    /// inside fillet is a quarter circle about (14,14), tangent at (8,14)
    /// and (14,8). Use actual source controls for both arc halves.
    pub fn identify(model: &Json, shell: &BoundaryShell, edges: &[usize]) -> Option<Self> {
        if !matches!(
            model.field("schema").ok()?.text().ok()?,
            "filleted_bracket_v1" | "parameterized_bracket_v1"
        ) || edges.is_empty()
        {
            return None;
        }
        let mut controls = BTreeSet::new();
        let mut upper_cap = None;
        for &edge_index in edges {
            let edge = shell.edges.get(edge_index)?;
            let z_plane = |z| {
                edge.controls
                    .iter()
                    .all(|h| i128::from(h[2]) == z * i128::from(h[3]))
            };
            let upper = if z_plane(40) {
                true
            } else if z_plane(0) {
                false
            } else {
                return None;
            };
            if upper_cap
                .replace(upper)
                .is_some_and(|previous| previous != upper)
            {
                return None;
            }
            if !shell.faces.iter().any(|f| {
                f.feature == "inside_fillet"
                    && f.loop_edges.iter().any(|&(index, _)| index == edge_index)
            }) {
                return None;
            }
            controls.extend(edge.controls.iter().copied().map(project_xy));
        }
        // Both tangent contacts must belong to the selected connected chain.
        if !controls.contains(&[8, 14, 1]) || !controls.contains(&[14, 8, 1]) {
            return None;
        }
        Some(Self {
            upper: upper_cap?,
            center: [14, 14],
            radius: 6,
            arc_controls: controls,
        })
    }

    pub fn direction(&self, h: [i64; 4]) -> [i128; 2] {
        let w = i128::from(h[3]);
        let xy = [i128::from(h[0]), i128::from(h[1])];
        let center = self.center.map(|c| i128::from(c) * w);
        if self.arc_controls.contains(&project_xy(h)) {
            return [xy[0] - center[0], xy[1] - center[1]];
        }
        let radius = i128::from(self.radius) * w;
        std::array::from_fn(|i| {
            let along = 1 - i;
            if xy[i] == center[i] - radius && xy[along] >= center[along] {
                -radius
            } else {
                0
            }
        })
    }
}
