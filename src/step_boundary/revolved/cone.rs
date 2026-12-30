//! Recover a possible axis from two end sections. Corners and tangents
//! only propose a support. The whole bivariate net must obey its equation.
use super::*;

struct Section {
    center: Point3,
    direction: Point3,
    radial: Point3,
    reference: Point3,
    radius: Q,
}

fn section(face: &ShellFace<i128>, d: usize, start: usize) -> Option<Section> {
    let stride = [face.degrees[1] + 1, 1][d];
    let p = point(face.controls[start]);
    let tangent = difference(&point(face.controls[start + stride]), &p);
    let far = point(face.controls[start + face.degrees[d] * stride]);
    let chord = difference(&far, &p);
    let direction = cross3_q(&tangent, &chord);
    let n = cross3_q(&direction, &tangent);
    let (center, _) = normal_center(&p, &n, &chord)?;
    let radial = difference(&p, &center);
    let extent = difference(&far, &center);
    let reference = std::array::from_fn(|i| &radial[i] + &extent[i]);
    let radius = rational_sqrt(&dot3_q(&radial, &radial))?;
    if radius.is_zero() {
        return None;
    }
    Some(Section {
        center,
        direction,
        radial,
        reference,
        radius,
    })
}

fn candidate(face: &ShellFace<i128>, d: usize) -> Option<Round> {
    if face.degrees[d] < 2 {
        return None;
    }
    let v = face.degrees[1];
    let lower = section(face, d, 0)?;
    let upper = section(face, d, [v, face.degrees[0] * (v + 1)][d])?;
    if lower.radius == upper.radius {
        return None;
    }
    let displacement = difference(&upper.center, &lower.center);
    if [&lower, &upper].iter().any(|s| {
        cross3_q(&s.direction, &displacement)
            .iter()
            .any(|n| !n.is_zero())
    }) {
        return None;
    }
    let h = rational_sqrt(&dot3_q(&displacement, &displacement))?;
    if h.is_zero() {
        return None;
    }
    let length = if lower.radius < upper.radius { h } else { -h };
    let axis = displacement.map(|p| p / &length);
    let slope = (upper.radius - &lower.radius) / length;
    let p = point(face.controls[0]);
    let normal = cross3_q(
        &difference(&point(face.controls[v + 1]), &p),
        &difference(&point(face.controls[1]), &p),
    );
    let sense = dot3_q(&normal, &lower.radial);
    if sense.is_zero() {
        return None;
    }
    Some(Round {
        center: lower.center,
        radius: lower.radius,
        reference: lower.reference,
        agrees: sense.is_positive(),
        taper: Some((axis, slope)),
    })
}

pub(super) fn support(face: &ShellFace<i128>) -> Option<Round> {
    if !supported_net(face) {
        return None;
    }
    (0..2)
        .filter_map(|d| candidate(face, d))
        .find(|c| c.proves(face))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recognize_tapers_in_moved_frames_without_relying_on_feature_names() {
        let mut seed = 0x5beaae_u32;
        for i in 0..50usize {
            let mut draw = || {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                i128::from(seed)
            };
            let origin: [i128; 3] = std::array::from_fn(|_| draw() % 701 - 350);
            let scale = 1 + draw() % 11;
            let dr = 1 + draw() % 8;
            let height = 1 + draw() % 9;
            let r = 1 + draw() % 29;
            let rising = i % 2 == 0;
            let transposed = i % 4 < 2;
            let mut controls = vec![];
            for a in 0..3 {
                for b in 0..3 {
                    let (u, v) = if transposed { (b, a) } else { (a, b) };
                    let [x, y, w] = [[1, 0, 1], [1, 1, 1], [0, 2, 2]][u];
                    let radius = r + dr * (if rising { v } else { 2 - v }) as i128;
                    let (x, y, z) = (x * radius, y * radius, w * height * v as i128);
                    let mut h = [3 * x + 4 * z, 5 * y, 3 * z - 4 * x, w];
                    h[..3].rotate_left(i % 3);
                    for k in 0..3 {
                        h[k] = h[k] * scale + origin[k] * w;
                    }
                    controls.push(h);
                }
            }
            let mut face = ShellFace {
                feature: String::new(),
                block: String::new(),
                side: String::new(),
                degrees: [2; 2],
                controls,
                loop_edges: vec![],
                loop_sides: vec![],
                same_sense: true,
                knots: None,
            };
            let checked = support(&face).unwrap();
            assert_eq!(checked.center, origin.map(|x| Q::from_integer(x.into())));
            assert_eq!(checked.agrees, !transposed);
            assert_eq!(
                checked.taper.as_ref().unwrap().1,
                Q::new(dr.into(), height.into())
            );
            let radius = if rising { r } else { r + dr * 2 };
            assert_eq!(checked.radius, Q::from_integer((5 * scale * radius).into()));
            // The two rim curves, normals at the corners and all four
            // bounding edges are unchanged by this perturbation.
            face.controls[4][i % 3] += 1;
            assert!(support(&face).is_none());
        }
    }
}
