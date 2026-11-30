//! Exact preparation of a convex orthogonal corner for local edge treatments.

use crate::{bracket::BracketBlock, constraint_system::Ratio, sketch_quads::cross};

/// Build the two collapsed-prism blocks over the ordered planar vertices
/// `[C, B, A, D]`, extruded between `z0` and `z1`.
///
/// The shared diagonal is `C-A`; the exterior corner rails are `C-B` and
/// `C-D`. If the supplied ordering or extrusion direction would reverse the
/// Jacobian, the collapsed `u` face is moved from the lower to the upper end.
pub fn prepare_convex_corner(
    vertices: [[i64; 2]; 4],
    z0: i64,
    z1: i64,
    ids: [String; 2],
) -> Result<[BracketBlock; 2], &'static str> {
    if z0 == z1 {
        return Err("corner extrusion height is zero");
    }
    if ids[0].is_empty() || ids[1].is_empty() || ids[0] == ids[1] {
        return Err("corner block identities must be distinct and nonempty");
    }

    let orientation = strict_convex_orientation(vertices)?;
    let layer_sign = (z1 as i128 - z0 as i128).signum();
    let reverse_u = orientation * layer_sign < 0;
    let [c, b, a, d] = vertices;
    let first = if reverse_u {
        [b, a, c, c]
    } else {
        [c, c, b, a]
    };
    let second = if reverse_u {
        [a, d, c, c]
    } else {
        [c, c, a, d]
    };

    Ok([
        make_prism(ids[0].clone(), first, z0, z1),
        make_prism(ids[1].clone(), second, z0, z1),
    ])
}

/// Return +1 for counter-clockwise and -1 for clockwise strict convex order.
fn strict_convex_orientation(vertices: [[i64; 2]; 4]) -> Result<i128, &'static str> {
    for first in 0..4 {
        for second in first + 1..4 {
            if vertices[first] == vertices[second] {
                return Err("corner vertices are not distinct");
            }
        }
    }

    let points = vertices
        .into_iter()
        .map(|point| {
            Ok([
                Ratio::new(i128::from(point[0]), 1)?,
                Ratio::new(i128::from(point[1]), 1)?,
            ])
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    let mut turn_sign = 0_i128;
    for index in 0..4 {
        let turn = cross(
            points[index],
            points[(index + 1) % 4],
            points[(index + 2) % 4],
        )?;
        let sign = i128::from(turn.numerator().signum());
        if sign == 0 || (turn_sign != 0 && sign != turn_sign) {
            return Err("corner vertices are not in strict convex order");
        }
        turn_sign = sign;
    }
    Ok(turn_sign)
}

fn make_prism(id: String, points: [[i64; 2]; 4], z0: i64, z1: i64) -> BracketBlock {
    let mut controls = Vec::with_capacity(8);
    for point in points {
        for z in [z0, z1] {
            controls.push([point[0], point[1], z, 1]);
        }
    }
    BracketBlock {
        id,
        degrees: [1, 1, 1],
        controls,
    }
}

#[cfg(test)]
mod tests {
    use super::prepare_convex_corner;
    use crate::bracket::BracketBlock;
    use crate::incidence::{enumerate_faces, BlockSide};

    fn ids() -> [String; 2] {
        ["corner-t1".into(), "corner-t2".into()]
    }

    fn square_ccw() -> [[i64; 2]; 4] {
        [[0, 0], [1, 0], [1, 1], [0, 1]]
    }

    fn regular_boundary_jacobian_sign(block: &BracketBlock, collapsed_upper: bool) -> i128 {
        let point = |i: usize, j: usize, k: usize| block.controls[(i * 2 + j) * 2 + k];
        let row0_start = point(0, 0, 0);
        let row0_end = point(0, 1, 0);
        let row1_start = point(1, 0, 0);
        let row1_end = point(1, 1, 0);
        let (du, dv) = if collapsed_upper {
            (
                [row1_start[0] - row0_start[0], row1_start[1] - row0_start[1]],
                [row0_end[0] - row0_start[0], row0_end[1] - row0_start[1]],
            )
        } else {
            (
                [row1_start[0] - row0_start[0], row1_start[1] - row0_start[1]],
                [row1_end[0] - row1_start[0], row1_end[1] - row1_start[1]],
            )
        };
        let dz = i128::from(point(0, 0, 1)[2]) - i128::from(point(0, 0, 0)[2]);
        (i128::from(du[0]) * i128::from(dv[1]) - i128::from(du[1]) * i128::from(dv[0])) * dz
    }

    #[test]
    fn prepared_corner_has_two_collapses_one_diagonal_and_eight_exterior_sides() {
        let blocks = prepare_convex_corner(square_ccw(), 0, 2, ids()).unwrap();
        let incidence = enumerate_faces(&blocks).unwrap();
        assert_eq!(blocks[0].degrees, [1, 1, 1]);
        assert_eq!(blocks[1].degrees, [1, 1, 1]);
        assert_eq!(incidence.collapsed.len(), 2);
        assert_eq!(incidence.interfaces.len(), 1);
        assert_eq!(incidence.exterior.len(), 8);
        assert_eq!(
            incidence.interfaces[0].first,
            BlockSide {
                block: "corner-t1".into(),
                axis: 1,
                upper: true,
            }
        );
        assert_eq!(
            incidence.interfaces[0].second,
            BlockSide {
                block: "corner-t2".into(),
                axis: 1,
                upper: false,
            }
        );
        assert!(incidence.collapsed.iter().all(|face| face.side.axis == 0));
        assert!(incidence.collapsed.iter().all(|face| !face.side.upper));

        // The noncollapsed outer rails are exactly the original C-B and C-D
        // prisms, and the shared diagonal has one incidence pair only.
        assert!(incidence.exterior.contains(&BlockSide {
            block: "corner-t1".into(),
            axis: 1,
            upper: false,
        }));
        assert!(incidence.exterior.contains(&BlockSide {
            block: "corner-t2".into(),
            axis: 1,
            upper: true,
        }));
        for (k, z) in [(0, 0), (1, 2)] {
            assert_eq!(blocks[0].controls[(0 * 2 + 0) * 2 + k], [0, 0, z, 1]);
            assert_eq!(blocks[0].controls[(1 * 2 + 0) * 2 + k], [1, 0, z, 1]);
            assert_eq!(blocks[1].controls[(0 * 2 + 1) * 2 + k], [0, 0, z, 1]);
            assert_eq!(blocks[1].controls[(1 * 2 + 1) * 2 + k], [0, 1, z, 1]);
        }
    }

    #[test]
    fn orientation_and_layer_direction_choose_the_collapsed_u_end() {
        let square_cw = [[0, 0], [0, 1], [1, 1], [1, 0]];
        for (vertices, z0, z1, expected_upper) in [
            (square_ccw(), 0, 2, false),
            (square_cw, 0, 2, true),
            (square_ccw(), 2, 0, true),
            (square_cw, 2, 0, false),
        ] {
            let blocks = prepare_convex_corner(vertices, z0, z1, ids()).unwrap();
            let incidence = enumerate_faces(&blocks).unwrap();
            assert_eq!(incidence.collapsed.len(), 2);
            assert!(incidence
                .collapsed
                .iter()
                .all(|face| face.side.upper == expected_upper));
            assert!(blocks
                .iter()
                .all(|block| regular_boundary_jacobian_sign(block, expected_upper) > 0));
            assert_eq!(incidence.interfaces.len(), 1);
            assert_eq!(incidence.exterior.len(), 8);
        }
    }

    #[test]
    fn rejects_concave_crossed_collinear_and_zero_height_inputs() {
        let concave = [[0, 0], [2, 0], [1, 1], [0, 2]];
        let crossed = [[0, 0], [2, 2], [0, 2], [2, 0]];
        let collinear = [[0, 0], [1, 0], [2, 0], [0, 1]];
        for invalid in [concave, crossed, collinear] {
            assert!(prepare_convex_corner(invalid, 0, 1, ids()).is_err());
        }
        assert_eq!(
            prepare_convex_corner(square_ccw(), 1, 1, ids()).unwrap_err(),
            "corner extrusion height is zero"
        );
    }

    #[test]
    fn rejects_orientation_arithmetic_overflow() {
        let high = i64::MAX;
        let low = i64::MIN;
        let huge = [[low, low], [high, low], [high, high], [low, high]];
        assert_eq!(
            prepare_convex_corner(huge, 0, 1, ids()).unwrap_err(),
            "rational multiplication overflow"
        );
    }
}
