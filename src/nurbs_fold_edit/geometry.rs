use super::*;
use crate::exact::{
    frame::difference,
    planar::{self, Point},
    polynomial::rational_sqrt,
    spline_tensor::index,
    vector::{cross3_q, dot3_q},
};
use num_traits::Zero;

pub(super) struct SourceFold {
    pub corner: Point3,
    pub outer: [Point3; 3],
    pub inner: [Point3; 3],
    pub basis: [Point3; 2],
    pub axial_translations: Vec<Point3>,
    pub height: Q,
    pub extents: [Q; 2],
    pub material_added: bool,
    pub right_angle: bool,
}

impl SourceFold {
    pub fn project(&self, point: &Point3) -> Point {
        let relative = difference(point, &self.corner);
        self.basis.each_ref().map(|axis| dot3_q(&relative, axis))
    }

    pub fn lift(&self, h: &[Q; 3]) -> [Q; 4] {
        std::array::from_fn(|axis| {
            if axis == 3 {
                h[2].clone()
            } else {
                &self.corner[axis] * &h[2]
                    + &self.basis[0][axis] * &h[0]
                    + &self.basis[1][axis] * &h[1]
            }
        })
    }
}

fn unit(v: &Point3) -> Result<(Point3, Q)> {
    let length = rational_sqrt(&dot3_q(v, v)).ok_or(FoldEditError::IrrationalMetricFrame)?;
    if length <= Q::zero() {
        return Err(FoldEditError::IrrationalMetricFrame);
    }
    Ok((std::array::from_fn(|axis| &v[axis] / &length), length))
}

fn source_points(parent: &NurbsVolume) -> Result<([Point3; 3], [Point3; 3], Vec<Point3>)> {
    parent.validate()?;
    let zero = Ratio::zero();
    let one = Ratio::one();
    let two = Ratio::new(2, 1).unwrap();
    if parent.degrees != [1, 1, 1]
        || parent.knots[0] != [zero, zero, one, two, two]
        || parent.knots[1] != [zero, zero, one, one]
        || parent
            .controls
            .iter()
            .any(|h| h[3] != parent.controls[0][3])
    {
        return Err(FoldEditError::UnsupportedParent);
    }
    let at = |u, v, w| {
        let h = parent.controls[index(parent.shape, [u, v, w])];
        std::array::from_fn::<_, 3, _>(|axis| Q::new(h[axis].into(), h[3].into()))
    };
    let inner = std::array::from_fn(|u| at(u, 0, 0));
    let outer = std::array::from_fn(|u| at(u, 1, 0));
    let translations: Vec<_> = (0..parent.shape[2])
        .map(|w| difference(&at(0, 0, w), &inner[0]))
        .collect();
    for (w, translation) in translations.iter().enumerate() {
        for u in 0..3 {
            for v in 0..2 {
                if difference(&at(u, v, w), &at(u, v, 0)) != *translation {
                    return Err(FoldEditError::UnsupportedParent);
                }
            }
        }
    }
    Ok((inner, outer, translations))
}

fn simple_boundary(points: &[Point]) -> bool {
    let count = points.len();
    for i in 0..count {
        if points[i] == points[(i + 1) % count] {
            return false;
        }
        for j in i + 1..count {
            if j == i + 1 || (i == 0 && j == count - 1) {
                continue;
            }
            if planar::segments_intersect(
                &points[i],
                &points[(i + 1) % count],
                &points[j],
                &points[(j + 1) % count],
            ) {
                return false;
            }
        }
    }
    true
}

pub(super) fn source(parent: &NurbsVolume) -> Result<SourceFold> {
    let (inner, outer, axial_translations) = source_points(parent)?;
    let (normal, height) = unit(axial_translations.last().unwrap())?;
    let (first, extent_first) = unit(&difference(&outer[0], &outer[1]))?;
    let (_, extent_second) = unit(&difference(&outer[2], &outer[1]))?;
    let second = cross3_q(&normal, &first);
    if !dot3_q(&normal, &first).is_zero()
        || inner
            .iter()
            .chain(&outer)
            .any(|p| !dot3_q(&difference(p, &outer[1]), &normal).is_zero())
        || axial_translations.windows(2).any(|pair| {
            let step = difference(&pair[1], &pair[0]);
            cross3_q(&step, &normal).iter().any(|v| !v.is_zero())
                || dot3_q(&step, &normal) <= Q::zero()
        })
    {
        return Err(FoldEditError::UnsupportedParent);
    }
    let mut source = SourceFold {
        corner: outer[1].clone(),
        outer,
        inner,
        basis: [first, second],
        axial_translations,
        height,
        extents: [extent_first, extent_second],
        material_added: false,
        right_angle: false,
    };
    let i = source.inner.each_ref().map(|p| source.project(p));
    let o = source.outer.each_ref().map(|p| source.project(p));
    for k in 0..2 {
        let quad = [
            i[k].clone(),
            i[k + 1].clone(),
            o[k + 1].clone(),
            o[k].clone(),
        ];
        if planar::quad_determinants(&quad)
            .iter()
            .any(|v| v <= &Q::zero())
        {
            return Err(FoldEditError::InvalidSourceSection);
        }
    }
    if !simple_boundary(&[
        i[0].clone(),
        i[1].clone(),
        i[2].clone(),
        o[2].clone(),
        o[1].clone(),
        o[0].clone(),
    ]) {
        return Err(FoldEditError::InvalidSourceSection);
    }
    source.material_added = planar::cross2(&o[0], &o[2]) < Q::zero();
    source.right_angle = (&o[0][0] * &o[2][0] + &o[0][1] * &o[2][1]).is_zero();
    Ok(source)
}

fn inside_triangle(point: &Point, triangle: &[Point; 3]) -> bool {
    let signs: [Q; 3] =
        std::array::from_fn(|i| planar::orient(&triangle[i], &triangle[(i + 1) % 3], point));
    signs.iter().all(|v| v >= &Q::zero()) || signs.iter().all(|v| v <= &Q::zero())
}

/// The positive-weight conic/chord is inside its contact triangle. Separating
/// this triangle from every unchanged boundary segment proves that replacing
/// the old two corner rails leaves a simple, degree-one section boundary.
pub(super) fn contact_clearance(source: &SourceFold, contacts: &[Point; 2]) -> Result<()> {
    let i = source.inner.each_ref().map(|p| source.project(p));
    let o = source.outer.each_ref().map(|p| source.project(p));
    let zero = [Q::zero(), Q::zero()];
    for k in 0..2 {
        let endpoint = &o[k * 2];
        if contacts[k] == zero
            || contacts[k] == *endpoint
            || !planar::on_segment(&zero, endpoint, &contacts[k])
        {
            return Err(FoldEditError::ContactOutsideFold);
        }
    }
    let triangle = [contacts[0].clone(), zero, contacts[1].clone()];
    let unchanged = [
        [&i[0], &i[1]],
        [&i[1], &i[2]],
        [&i[2], &o[2]],
        [&o[0], &i[0]],
    ];
    for [a, b] in unchanged {
        if inside_triangle(a, &triangle)
            || inside_triangle(b, &triangle)
            || (0..3)
                .any(|j| planar::segments_intersect(a, b, &triangle[j], &triangle[(j + 1) % 3]))
        {
            return Err(FoldEditError::TreatmentTouchesUnchangedBoundary);
        }
    }
    Ok(())
}
