//! Exact mitered perimeter, with a quadratic ramp on each clear skirt.
//! The plan precedes both the mixed partition and construction of its basis.
use super::*;
use crate::{edge_ops::EdgeOperation, section_patches::NativeOperation};

pub(super) struct Round {
    pub r: Q,
    pub inner: Q,
    pub rear: Q,
    pub bounds: Bounds,
}

pub(super) fn radius(base: &Json, edit: &Json) -> Result<Q> {
    let NativeOperation::CapTreatment {
        selection,
        entities,
        operation: EdgeOperation::Fillet { radius_mm: m },
    } = native_edit_json::edit_from_json(edit)?.operation
    else {
        return Err("mixed_unsupported_treatment");
    };
    if !m.is_positive()
        || !selection.upper
        || !entities.is_empty()
        || selection.wall_feature != format!("outer/{}", base.field("outer")?.field("id")?.text()?)
    {
        return Err("mixed_requires_top_perimeter");
    }
    Ok(Q::new(m.numerator.into(), m.denominator.into()))
}

impl Round {
    pub fn plan(rows: &[Strip], b: &Bounds, floor: &Q, r: Q) -> Result<Self> {
        let width = &r + &r;
        let highest = rows
            .iter()
            .filter_map(|s| s.walls[1].get(1))
            .flat_map(|(_, g)| g)
            .max()
            .ok_or(NO)?;
        let front = rows
            .iter()
            .filter_map(|s| s.walls[0].get(1))
            .flat_map(|(_, g)| g)
            .max()
            .ok_or(NO)?;
        let rear = if floor == &b[2][0] {
            let wall = rows
                .iter()
                .filter_map(|s| s.walls[0].first())
                .flat_map(|(_, g)| g)
                .min()
                .ok_or(NO)?;
            (wall + &b[2][0] + &width) / Q::from_integer(2.into())
        } else {
            floor.clone()
        };
        if r <= Q::zero()
            || &b[1][1] - highest <= r
            || &rear - &b[2][0] <= width
            || &b[2][1] - front <= width
        {
            return Err("mixed_round_clearance");
        }
        let inner = (front + &b[2][1] - width) / Q::from_integer(2.into());
        Ok(Self {
            r,
            inner,
            rear,
            bounds: b.clone(),
        })
    }

    pub fn exterior(&self, x: &mut Graph, row: &Strip) -> Result<()> {
        if x[0] == self.bounds[0][0] || x[3] == self.bounds[0][1] {
            if row.walls.iter().any(|a| !a.is_empty()) || &x[3] - &x[0] <= &self.r + &self.r {
                return Err("mixed_round_side_clearance");
            }
            // No profile in the end strip. Use an affine sweep coordinate.
            let delta = (&x[3] - &x[0]) / Q::from_integer(3.into());
            x[1] = &x[0] + &delta;
            x[2] = &x[3] - delta;
        }
        Ok(())
    }

    // Subtract the integral of the change in rectangular area on the
    // quarter circle. Return the rational and pi coefficients separately.
    pub fn volume(&self, v: Q) -> (Q, Q) {
        let s = &self.bounds;
        let a = (&s[0][1] - &s[0][0] + &s[2][1] - &s[2][0]) * &self.r * &self.r;
        let c = &self.r * &self.r * &self.r;
        (
            v - &a - &a + Q::new(20.into(), 3.into()) * &c,
            a / Q::from_integer(2.into()) - &c - &c,
        )
    }

    pub fn warp(&self, p: &Piece, cell: &mut Cell) {
        if p.bands[0][1][0] != self.bounds[1][1] {
            return;
        }
        let x = if p.x[0] == self.bounds[0][0] {
            1
        } else if p.x[3] == self.bounds[0][1] {
            -1
        } else {
            0
        };
        let z = if p.bands[1][0][0] == self.bounds[2][0] {
            1
        } else if p.bands[1][1][0] == self.bounds[2][1] {
            -1
        } else {
            0
        };
        if x == 0 && z == 0 {
            return;
        }
        let base = std::mem::take(&mut cell.net);
        cell.weights.clear();
        // Circle parameter u=t/(2-t). Common denominator w=1-t+t²/2.
        // Entries below are degree-three Bernstein coefficients times six
        // of ((1-t)w, tw, t²/2, (1-t)t²/2).
        for i in 0..4 {
            let l = match x {
                1 => [3, 1, 0, 0][i],
                -1 => [0, 0, 1, 3][i],
                _ => 0,
            };
            for [a, b, r, h] in [[6, 0, 0, 0], [2, 2, 0, 0], [1, 2, 1, 1], [0, 3, 3, 0]] {
                for k in 0..3 {
                    let m = if (z == 1 && k == 0) || (z == -1 && k == 2) {
                        3
                    } else {
                        0
                    };
                    let mut point: Point = std::array::from_fn(|_| Q::zero());
                    for (dy, v) in [a, b].into_iter().enumerate() {
                        for (dz, u) in [2 - k, k].into_iter().enumerate() {
                            if v * u != 0 {
                                let w = Q::new((v * u).into(), (2 * (a + b)).into());
                                for (p, c) in point.iter_mut().zip(&base[i * 4 + dy * 2 + dz]) {
                                    *p += &w * c;
                                }
                            }
                        }
                    }
                    // Raised ramps l/3, m/3. At a miter the height
                    // ramp is their union, so both faces use one circle.
                    for (p, w) in point.iter_mut().zip([
                        3 * x * l * r,
                        (3 * l + 3 * m - l * m) * h,
                        3 * z * m * r,
                    ]) {
                        *p += &self.r * Q::new(w.into(), (9 * (a + b)).into());
                    }
                    cell.net.push(point);
                    cell.weights.push(Q::new((a + b).into(), 6.into()));
                }
            }
        }
    }
}
