//! Condition the STEP presentation only. Both 3D curves and surface
//! carriers are independent; there are no p-curves tied to their clocks.
use crate::boundary_shell::ShellFace;

pub(super) enum Gauge {
    Uniform(i64),
    ByRail { axis: usize, maxima: [i64; 2] },
}

/// A positive-weight segment with endpoint ratio r has endpoint speed
/// ratio r². If even the closest possible pair from the two rails has
/// r² > 1/epsilon, the entire ruling is poorly conditioned in binary64.
/// This is a representation switch, not a geometric tolerance.
fn separated(min: [i64; 2], max: [i64; 2]) -> bool {
    let bits = (f64::MANTISSA_DIGITS - 1) / 2;
    (0..2).any(|k| i128::from(min[k]) > (i128::from(max[1 - k]) << bits))
}

/// The two rails of a segment are points. Both can take unit weight;
/// keep the existing gauge for well-conditioned or higher-degree edges.
pub(super) fn balance_segment(controls: &[[i64; 4]]) -> bool {
    let [a, b] = controls else { return false };
    let w = [a[3], b[3]];
    separated(w, w)
}

impl Gauge {
    /// Only one-span faces admit the substitution without moving any knot.
    pub(super) fn for_face(face: &ShellFace, max_weight: i64) -> Self {
        if face.knots.is_none() {
            for axis in 0..2 {
                if face.degrees[axis] != 1 {
                    continue;
                }
                let mut min = [i64::MAX; 2];
                let mut max = [0; 2];
                for (i, p) in face.controls.iter().enumerate() {
                    let rail = if axis == 0 {
                        i / (face.degrees[1] + 1)
                    } else {
                        i % 2
                    };
                    min[rail] = min[rail].min(p[3]);
                    max[rail] = max[rail].max(p[3]);
                }
                if separated(min, max) {
                    return Self::ByRail { axis, maxima: max };
                }
            }
        }
        Self::Uniform(max_weight)
    }

    fn divisor(&self, u: usize, v: usize) -> i64 {
        match *self {
            Self::Uniform(d) => d,
            Self::ByRail { axis, maxima } => maxima[[u, v][axis]],
        }
    }

    /// Dividing each entire homogeneous rail by its maximum a or b is
    /// the positive change of coordinate t = a s / (b (1-s) + a s).
    /// Keep the Euclidean poles and every transverse coordinate unchanged.
    pub(super) fn weight(&self, u: usize, v: usize, w: i64) -> f64 {
        w as f64 / self.divisor(u, v) as f64
    }
}

#[cfg(test)]
mod tests;
