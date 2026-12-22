//! Shared integer rails of the guarded bore families. No recipe dispatch,
//! block naming, normalization or certification here. Private coordinates
//! bound the homogeneous products independently of recipe validation.
use crate::exact::quadratic_half;

pub(crate) const QUADRANTS: [&str; 4] = ["east", "north", "west", "south"];

#[derive(Clone, Copy)]
pub(crate) enum Rail {
    Circle(i32),
    Guard(i32),
    // Half diagonal r/2, parameterized exactly as the bilinear core edge.
    Core(i32),
}

impl Rail {
    pub(crate) fn arc(self, quadrant: usize, half: usize) -> [[i128; 3]; 3] {
        let mut points = match self {
            Self::Circle(radius) => {
                let r = i128::from(radius);
                [[2 * r, 0, 2], [2 * r, 2 * r, 2], [0, 4 * r, 4]]
            }
            Self::Guard(g) | Self::Core(g) => {
                let g = i128::from(g);
                let w = if matches!(self, Self::Guard(_)) { 2 } else { 4 };
                [[2 * g, 0, w], [g, g, w], [0, 2 * g, w]]
            }
        };
        // Opposite endpoint gauges differ. Reflection plus reversal on odd
        // quadrants keeps the radial clock identical across sector seams.
        if quadrant % 2 == 1 {
            points.reverse();
        }
        let oriented = points.map(|[x, y, w]| match quadrant {
            0 => [x, y, w],
            1 => [-x, y, w],
            2 => [-x, -y, w],
            3 => [x, -y, w],
            _ => unreachable!("invalid quadrant"),
        });
        quadratic_half(oriented, half == 1)
    }
}

/// The whole-height fixed gauge and the height-cleared slab gauge have
/// different storage contracts even when the two geometries coincide.
pub(crate) enum Sweep {
    Whole {
        height: i32,
        shift: [i32; 2],
    },
    Slab {
        height: i32,
        shift: [i32; 2],
        z: [i32; 2],
    },
}

impl Sweep {
    // Exact half restriction commutes with the common affine lift. Each
    // split rail has weights <= 16 and |x|, |y| <= 16 * 2^31. Even at
    // extremal signed i32 inputs every product/sum fits below 2^68.
    fn lift(&self, center: [i32; 2], [x, y, w]: [i128; 3]) -> [[i128; 4]; 2] {
        let [cx, cy] = center.map(i128::from);
        let (scale, shift, levels) = match *self {
            Self::Whole { height, shift } => (1, shift, [(0, 0), (height, 1)]),
            Self::Slab { height, shift, z } => (i128::from(height), shift, z.map(|t| (t, t))),
        };
        let [dx, dy] = shift.map(i128::from);
        levels.map(|(z, t)| {
            let tw = i128::from(t) * w;
            [
                scale * (cx * w + x) + dx * tw,
                scale * (cy * w + y) + dy * tw,
                scale * i128::from(z) * w,
                scale * w,
            ]
        })
    }

    pub(crate) fn sector(
        &self,
        center: [i32; 2],
        rails: [Rail; 2],
        quadrant: usize,
        half: usize,
    ) -> Vec<[i128; 4]> {
        let rails = rails.map(|r| r.arc(quadrant, half));
        let mut controls = Vec::with_capacity(12);
        for u in 0..3 {
            for rail in &rails {
                controls.extend(self.lift(center, rail[u]));
            }
        }
        controls
    }

    pub(crate) fn core(&self, center: [i32; 2], radius: i32, quadrant: usize) -> Vec<[i128; 4]> {
        let r = i128::from(radius);
        // P00, P01, P10, P11. Unlike the unequal conic gauges the core
        // uses proper quarter turns, not reflections or parameter reversal.
        let mut controls = Vec::with_capacity(8);
        for [x, y] in [[2 * r, 0], [r, -r], [r, r], [0, 0]] {
            let [x, y] = match quadrant {
                0 => [x, y],
                1 => [-y, x],
                2 => [-x, -y],
                3 => [y, -x],
                _ => unreachable!("invalid quadrant"),
            };
            controls.extend(self.lift(center, [x, y, 4]));
        }
        controls
    }
}

#[cfg(test)]
mod tests;
