//! Recomputed local certificates for rational ruled strips and normal tiles.
//!
//! These are orientation/parameter-map certificates. Closed-chain continuity,
//! unchanged source boundary and the degree-one collar coverage proof belong
//! to the assembled operation, not to an isolated cell certificate.

use super::{normal_area_density, normal_tile, powers, unit_direction, Curve};
use crate::{
    bracket::BracketBlock,
    exact::{
        bezier::{evaluate as evaluate_curve, restrict, Q},
        polynomial::{
            add, certify_strict_positive_bernstein, degree, is_zero, mul, power_to_bernstein,
            scale, sub,
        },
        projective::primitive_tensor,
        vector::{dot3_q, encode_homogeneous_q},
    },
    spatial_certificate::CollapsedFaceDeclaration,
};
use num_traits::{One, Signed, Zero};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurvedPieceKind {
    RuledStrip,
    NormalFillet,
    NormalChamfer,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CurvedPieceCertificate {
    pub kind: CurvedPieceKind,
    pub collapsed_face: Option<CollapsedFaceDeclaration>,
    /// Radius of an exact normal-template restriction, relative to its outer
    /// profile. Ruled strips have no radial profile and report None.
    pub radial_lower_bound: Option<Q>,
    pub method: &'static str,
}

/// Recognize and prove the map directly from the stored homogeneous net.
/// No constructor tag or provenance string is trusted by this predicate.
pub(crate) fn certify_curved_piece(block: &BracketBlock) -> Option<CurvedPieceCertificate> {
    if block.degrees[0] == 0
        || block.degrees[1] != 1
        || !matches!(block.degrees[2], 1 | 2)
        || block.controls.len() != (block.degrees[0] + 1) * 2 * (block.degrees[2] + 1)
        || block.controls.iter().any(|h| h[3] <= 0)
    {
        return None;
    }
    certify_template(block).or_else(|| certify_strip(block))
}

fn curve(block: &BracketBlock, radial: usize, last: usize) -> Curve {
    let q = block.degrees[2];
    (0..=block.degrees[0])
        .map(|s| {
            block.controls[(s * 2 + radial) * (q + 1) + last].map(|v| Q::from_integer(v.into()))
        })
        .collect()
}

fn point(h: &[Q; 4]) -> [Q; 3] {
    std::array::from_fn(|k| &h[k] / &h[3])
}

fn shift(c: &Curve, v: &[Q; 3]) -> Curve {
    c.iter()
        .map(|h| {
            std::array::from_fn(|k| {
                if k == 3 {
                    h[3].clone()
                } else {
                    &h[k] + &v[k] * &h[3]
                }
            })
        })
        .collect()
}

fn constant_difference(a: &Curve, b: &Curve) -> Option<[Q; 3]> {
    let (a0, b0) = (point(&a[0]), point(&b[0]));
    let delta: [Q; 3] = std::array::from_fn(|k| &b0[k] - &a0[k]);
    let (a, b) = (powers(a).ok()?, powers(b).ok()?);
    let weight = mul(&a[3], &b[3]);
    (0..3)
        .all(|k| {
            is_zero(&sub(
                &sub(&mul(&b[k], &a[3]), &mul(&a[k], &b[3])),
                &scale(&weight, &delta[k]),
            ))
        })
        .then_some(delta)
}

fn common_plane(a: &Curve, b: &Curve, normal: &[Q; 3]) -> bool {
    let origin = point(&a[0]);
    a.iter().chain(b).all(|h| {
        let relative = std::array::from_fn(|k| &h[k] - &origin[k] * &h[3]);
        dot3_q(&relative, normal).is_zero()
    })
}

fn positive_polynomial(p: &[Q]) -> bool {
    let coefficients = match power_to_bernstein(&p.to_vec(), degree(&p.to_vec())) {
        Ok(c) => c,
        Err(_) => return false,
    };
    certify_strict_positive_bernstein(&coefficients, 4096, 32).is_ok()
}

/// The ruled chart determinant is affine in the radial coordinate. Prove its
/// two endpoint polynomials positive, allowing a constant back curve to carry
/// the exact factor (1-v). This is a whole-span identity and sign proof.
pub(crate) fn chart_orientation(a: &Curve, b: &Curve, normal: &[Q; 3]) -> Option<bool> {
    if !common_plane(a, b, normal) {
        return None;
    }
    let density = normal_area_density(a, b, normal).ok()?;
    let upper = add(&density.constant_numerator, &density.linear_numerator);
    if !positive_polynomial(&density.constant_numerator) {
        return None;
    }
    if positive_polynomial(&upper) {
        Some(false)
    } else if is_zero(&upper) && constant_curve(b) {
        Some(true)
    } else {
        None
    }
}

fn constant_curve(c: &Curve) -> bool {
    let origin = point(&c[0]);
    c.iter().all(|h| (0..3).all(|k| h[k] == &origin[k] * &h[3]))
}

fn certify_strip(block: &BracketBlock) -> Option<CurvedPieceCertificate> {
    if block.degrees[2] != 1 {
        return None;
    }
    let (a, b) = (curve(block, 0, 0), curve(block, 1, 0));
    let e = constant_difference(&a, &curve(block, 0, 1))?;
    if constant_difference(&b, &curve(block, 1, 1))? != e {
        return None;
    }
    // Equal axial weights and the two translation identities above give a
    // true extrusion. Radially this is Euclidean interpolation at
    // alpha = v Wb / ((1-v) Wa + v Wb). Its v derivative is Wa Wb / W^2 > 0
    // everywhere; the extra longitudinal derivative is parallel to the
    // radial column. Thus orientation and the chart image are unchanged.
    let mut projective = false;
    for row in block.controls.chunks_exact(4) {
        projective |= row[0][3] != row[2][3];
        if row[0][3] != row[1][3] || row[2][3] != row[3][3] {
            return None;
        }
    }
    let (n, _) = unit_direction(&e).ok()?;
    let collapsed = chart_orientation(&a, &b, &n)?;
    Some(CurvedPieceCertificate {
        kind: CurvedPieceKind::RuledStrip,
        collapsed_face: collapsed.then_some(CollapsedFaceDeclaration {
            face_axis: 1,
            upper: true,
            collapse_axis: 0,
        }),
        radial_lower_bound: None,
        method: if projective {
            "positive-weight ruled extrusion; monotone radial substitution and exact endpoint Jacobian polynomials"
        } else {
            "stored Euclidean ruled extrusion; exact positive radial-endpoint Jacobian polynomials"
        },
    })
}

fn certify_template(block: &BracketBlock) -> Option<CurvedPieceCertificate> {
    let q = block.degrees[2];
    let (centre, lower) = polar_centre(block)?;
    let offset = curve(block, 1, q);
    let e = constant_difference(&offset, &centre)?;
    let (n, size) = unit_direction(&e).ok()?;
    let source = shift(&curve(block, 1, 0), &e.map(|v| -v));
    if chart_orientation(&source, &offset, &n)? {
        return None;
    }
    let expected = normal_tile(block.id.clone(), &source, &offset, &n, &size, q == 2).ok()?;
    let descendant = radial_restriction(&expected.block, &[lower.clone(), Q::one()])?;
    if !same_map(block, &descendant) {
        return None;
    }
    Some(CurvedPieceCertificate {
        kind: if q == 2 { CurvedPieceKind::NormalFillet } else { CurvedPieceKind::NormalChamfer },
        collapsed_face: lower.is_zero().then_some(CollapsedFaceDeclaration {
            face_axis: 1, upper: false, collapse_axis: 2,
        }),
        radial_lower_bound: Some(lower),
        method: "stored rational normal-template radial restriction; exact positive normal-chart Jacobian and polar-profile inverse",
    })
}

/// Recover a centre common to all radial rulings from the two profile-end
/// rulings. Extrapolation parameter t=-a/(b-a) gives normalized lower radius
/// a/b. Full-net reconstruction checks the other rulings independently.
fn polar_centre(block: &BracketBlock) -> Option<(Curve, Q)> {
    let q = block.degrees[2];
    let (inner, outer) = (curve(block, 0, 0), curve(block, 1, 0));
    let (last_inner, last_outer) = (curve(block, 0, q), curve(block, 1, q));
    for row in block.controls.chunks_exact(2 * (q + 1)) {
        if (0..=q).any(|theta| row[theta][3] != row[q + 1 + theta][3]) {
            return None;
        }
    }
    let (a, b, c, d) = (
        point(&inner[0]),
        point(&outer[0]),
        point(&last_inner[0]),
        point(&last_outer[0]),
    );
    let delta: [Q; 3] = std::array::from_fn(|k| (&b[k] - &a[k]) - (&d[k] - &c[k]));
    let coordinate = (0..3).find(|&k| !delta[k].is_zero())?;
    let t = (&c[coordinate] - &a[coordinate]) / &delta[coordinate];
    if t.is_positive() || (0..3).any(|k| &c[k] - &a[k] != &t * &delta[k]) {
        return None;
    }
    let lower = -&t / (Q::one() - &t);
    let centre = inner
        .iter()
        .zip(&outer)
        .map(|(a, b)| evaluate_curve(&[a.clone(), b.clone()], &t))
        .collect();
    Some((centre, lower))
}

pub(super) fn radial_restriction(block: &BracketBlock, interval: &[Q; 2]) -> Option<BracketBlock> {
    let [p, radial, q] = block.degrees;
    if radial != 1 {
        return None;
    }
    let mut controls = vec![[Q::zero(), Q::zero(), Q::zero(), Q::zero()]; block.controls.len()];
    for s in 0..=p {
        for theta in 0..=q {
            let a = block.controls[(s * 2) * (q + 1) + theta].map(|v| Q::from_integer(v.into()));
            let b =
                block.controls[(s * 2 + 1) * (q + 1) + theta].map(|v| Q::from_integer(v.into()));
            let line = restrict(&[a, b], &interval[0], &interval[1]).ok()?;
            for radial in 0..=1 {
                controls[(s * 2 + radial) * (q + 1) + theta] = line[radial].clone();
            }
        }
    }
    Some(BracketBlock {
        id: block.id.clone(),
        degrees: block.degrees,
        controls: encode_homogeneous_q(&controls).ok()?,
    })
}

fn same_map(a: &BracketBlock, b: &BracketBlock) -> bool {
    let canonical = |block: &BracketBlock| {
        let net = block
            .controls
            .iter()
            .map(|h| h.map(|v| Q::from_integer(v.into())))
            .collect::<Vec<_>>();
        let (degrees, controls) = primitive_tensor(block.degrees, &net).ok()?;
        let gauge = controls[0][3].clone();
        let controls = controls
            .into_iter()
            .map(|h| h.map(|v| v / &gauge))
            .collect::<Vec<_>>();
        Some((degrees, controls))
    };
    match (canonical(a), canonical(b)) {
        (Some(a), Some(b)) => a == b,
        _ => false,
    }
}
