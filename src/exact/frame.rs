//! Rational affine coordinates in a physical plane; no sampled predicates.

use super::{
    bezier::Q,
    vector::{cross3_q, dot3_q},
};
use num_traits::Zero;

pub type Point3 = [Q; 3];

pub fn difference(a: &Point3, b: &Point3) -> Point3 {
    std::array::from_fn(|i| &a[i] - &b[i])
}

/// Intersection of the normal through one end of a chord with the
/// perpendicular bisector plane. The orientation refers to the first point.
pub(crate) fn normal_center(
    point: &Point3,
    normal: &Point3,
    chord: &Point3,
) -> Option<(Point3, bool)> {
    let d = dot3_q(normal, chord);
    if d.is_zero() {
        return None;
    }
    let agrees = d < Q::zero();
    let t = dot3_q(chord, chord) / (&d + &d);
    Some((std::array::from_fn(|i| &point[i] + &t * &normal[i]), agrees))
}

#[derive(Debug, Clone)]
pub struct PlanarFrame {
    pub origin: Point3,
    pub first: Point3,
    pub second: Point3,
    gram: [Q; 3],
    determinant: Q,
}

impl PlanarFrame {
    pub fn new(origin: Point3, first: Point3, second: Point3) -> Result<Self, &'static str> {
        let gram = [
            dot3_q(&first, &first),
            dot3_q(&first, &second),
            dot3_q(&second, &second),
        ];
        let determinant = &gram[0] * &gram[2] - &gram[1] * &gram[1];
        if determinant <= Q::zero() {
            return Err("degenerate planar frame");
        }
        Ok(Self {
            origin,
            first,
            second,
            gram,
            determinant,
        })
    }

    pub fn coordinates(&self, point: &Point3) -> Result<[Q; 2], &'static str> {
        let delta = difference(point, &self.origin);
        let a = dot3_q(&delta, &self.first);
        let b = dot3_q(&delta, &self.second);
        let uv = [
            (&a * &self.gram[2] - &b * &self.gram[1]) / &self.determinant,
            (&b * &self.gram[0] - &a * &self.gram[1]) / &self.determinant,
        ];
        if self.point(&uv) != *point {
            return Err("point outside exact plane");
        }
        Ok(uv)
    }

    pub fn point(&self, uv: &[Q; 2]) -> Point3 {
        std::array::from_fn(|i| {
            &self.origin[i] + &uv[0] * &self.first[i] + &uv[1] * &self.second[i]
        })
    }

    pub fn normal(&self) -> Point3 {
        cross3_q(&self.first, &self.second)
    }
}

/// Barycentre of the face of a simplex containing the root and a subset
/// of its other vertices, numbered by skipping the root.
pub(crate) fn simplex(vertices: &[Point3], root: usize, bits: usize) -> Point3 {
    let mut sum = vertices[root].clone();
    let mut n = 1;
    for (i, p) in vertices
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != root)
        .map(|(_, p)| p)
        .enumerate()
    {
        if bits & (1 << i) != 0 {
            for k in 0..3 {
                sum[k] += &p[k];
            }
            n += 1;
        }
    }
    sum.map(|x| x / Q::from_integer(n.into()))
}
