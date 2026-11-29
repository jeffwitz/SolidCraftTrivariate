//! Exact local fillet and chamfer constructors for an orthogonal prism corner.
//!
//! This is a kernel operation, independent of any application adapter. It
//! replaces the upper-right convex corner of a rectangular prism with two
//! rational trivariate charts. The result is a complete partition of the
//! remaining prism for the declared one-edge family; it does not yet resolve
//! multi-edge vertex fans or arbitrary curved source edges.

use crate::{
    bracket::BracketBlock,
    incidence::enumerate_faces,
    spatial_certificate::{certify_spatial, CertificateStatus},
};

type Error = &'static str;
type HPoint = [i128; 3]; // (x*w, y*w, w), in the common rational length scale

/// A positive rational length in millimetres.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RationalLength {
    pub numerator: i64,
    pub denominator: i64,
}

impl RationalLength {
    fn validate(self) -> Result<(), Error> {
        if self.numerator <= 0 || self.denominator <= 0 {
            return Err("edge treatment lengths must be positive rationals");
        }
        Ok(())
    }
}

/// Edge operation for a convex 90-degree prism corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeTreatment {
    /// Circular arc tangent to both incident planes, with equal radius.
    Fillet { radius: RationalLength },
    /// Planar bevel with independently specified setbacks on the two planes.
    Chamfer {
        setback_x: RationalLength,
        setback_y: RationalLength,
    },
}

/// Exact removed-volume expression `constant_mm3 + pi_coefficient_mm3 * pi`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VolumeExpression {
    pub constant_numerator: i128,
    pub constant_denominator: i128,
    pub pi_numerator: i128,
    pub pi_denominator: i128,
}

/// Audited local result. `blocks` is the retained material, not the removed
/// wedge. Both blocks use one homogeneous scale and share one complete face.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeTreatmentResult {
    pub blocks: Vec<BracketBlock>,
    pub removed_volume_mm3: VolumeExpression,
    pub common_length_denominator: i128,
}

fn checked_mul(a: i128, b: i128) -> Result<i128, Error> {
    a.checked_mul(b)
        .ok_or("edge treatment homogeneous coordinate overflow")
}

fn extent(bounds: [i64; 2]) -> i128 {
    i128::from(bounds[1]) - i128::from(bounds[0])
}

fn scaled_extent(extent: i128, denominator: i128) -> Result<i128, Error> {
    checked_mul(extent, denominator)
}

fn checked_i64(value: i128) -> Result<i64, Error> {
    i64::try_from(value).map_err(|_| "edge treatment control exceeds i64")
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn common_denominator(lengths: &[RationalLength]) -> Result<i128, Error> {
    let mut denominator = 1_i128;
    for length in lengths {
        length.validate()?;
        let next = i128::from(length.denominator);
        denominator = denominator
            .checked_div(gcd(denominator, next))
            .and_then(|value| value.checked_mul(next))
            .ok_or("edge treatment rational scale overflow")?;
    }
    Ok(denominator)
}

fn scaled_length(length: RationalLength, denominator: i128) -> Result<i128, Error> {
    i128::from(length.numerator)
        .checked_mul(denominator / i128::from(length.denominator))
        .ok_or("edge treatment rational scale overflow")
}

fn add_scaled_point(point: [i64; 2], weight: i128, scale: i128) -> Result<HPoint, Error> {
    Ok([
        checked_mul(checked_mul(i128::from(point[0]), scale)?, weight)?,
        checked_mul(checked_mul(i128::from(point[1]), scale)?, weight)?,
        checked_mul(weight, scale)?,
    ])
}

fn sum(a: HPoint, b: HPoint) -> Result<HPoint, Error> {
    Ok(std::array::from_fn(|i| a[i] + b[i]))
}

fn scale(point: HPoint, factor: i128) -> Result<HPoint, Error> {
    Ok([
        checked_mul(point[0], factor)?,
        checked_mul(point[1], factor)?,
        checked_mul(point[2], factor)?,
    ])
}

/// Split a rational quadratic at one half using homogeneous de Casteljau.
/// The child nets have a single common scale, so their shared point is exact.
fn split_quadratic(curve: [HPoint; 3]) -> Result<[[HPoint; 3]; 2], Error> {
    let a = sum(curve[0], curve[1])?;
    let b = sum(curve[1], curve[2])?;
    let middle = sum(a, b)?;
    Ok([
        [scale(curve[0], 4)?, scale(a, 2)?, middle],
        [middle, scale(b, 2)?, scale(curve[2], 4)?],
    ])
}

fn line_quadratic(a: HPoint, b: HPoint) -> Result<[HPoint; 3], Error> {
    // A quadratic representation of the same rational line segment.
    Ok([scale(a, 2)?, sum(a, b)?, scale(b, 2)?])
}

fn split_line(a: HPoint, b: HPoint) -> Result<[[HPoint; 3]; 2], Error> {
    split_quadratic(line_quadratic(a, b)?)
}

fn outer_curves(bounds: [[i64; 2]; 3], denominator: i128) -> Result<[[HPoint; 3]; 2], Error> {
    let [xmin, xmax] = bounds[0];
    let [ymin, ymax] = bounds[1];
    let x_sum = i128::from(xmin) + i128::from(xmax);
    let y_sum = i128::from(ymin) + i128::from(ymax);
    let outer_x = [
        add_scaled_point([xmin, ymin], 2, denominator)?,
        [
            checked_mul(x_sum, denominator)?,
            checked_mul(2 * i128::from(ymin), denominator)?,
            checked_mul(2, denominator)?,
        ],
        add_scaled_point([xmax, ymin], 2, denominator)?,
    ];
    let outer_y = [
        add_scaled_point([xmin, ymax], 2, denominator)?,
        [
            checked_mul(2 * i128::from(xmin), denominator)?,
            checked_mul(y_sum, denominator)?,
            checked_mul(2, denominator)?,
        ],
        add_scaled_point([xmin, ymin], 2, denominator)?,
    ];
    Ok([outer_x, outer_y])
}

fn arc_controls(
    bounds: [[i64; 2]; 3],
    radius: i128,
    denominator: i128,
) -> Result<[[HPoint; 3]; 2], Error> {
    let x = checked_mul(i128::from(bounds[0][1]), denominator)?;
    let y = checked_mul(i128::from(bounds[1][1]), denominator)?;
    let cx = x
        .checked_sub(radius)
        .ok_or("edge treatment coordinate overflow")?;
    let cy = y
        .checked_sub(radius)
        .ok_or("edge treatment coordinate overflow")?;
    // Quarter circle centered at (x-r,y-r), from the x-face rail to the
    // y-face rail. This rational quadratic is exactly circular and tangent
    // to both rails; the unequal endpoint weights are intentional.
    let curve = [
        [x, cy, denominator],
        [x, y, denominator],
        [
            checked_mul(cx, 2)?,
            checked_mul(y, 2)?,
            checked_mul(2, denominator)?,
        ],
    ];
    let [first, second] = split_quadratic(curve)?;
    Ok([
        first
            .into_iter()
            .rev()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap(),
        second
            .into_iter()
            .rev()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap(),
    ])
}

fn chamfer_controls(
    bounds: [[i64; 2]; 3],
    setback_x: i128,
    setback_y: i128,
    denominator: i128,
) -> Result<[[HPoint; 3]; 2], Error> {
    let x = checked_mul(i128::from(bounds[0][1]), denominator)?;
    let y = checked_mul(i128::from(bounds[1][1]), denominator)?;
    let right = [
        x,
        y.checked_sub(setback_y)
            .ok_or("edge treatment coordinate overflow")?,
        denominator,
    ];
    let top = [
        x.checked_sub(setback_x)
            .ok_or("edge treatment coordinate overflow")?,
        y,
        denominator,
    ];
    let [first, second] = split_line(right, top)?;
    Ok([
        first
            .into_iter()
            .rev()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap(),
        second
            .into_iter()
            .rev()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap(),
    ])
}

fn make_block(
    id: String,
    outer: [HPoint; 3],
    inner: [HPoint; 3],
    z: [i64; 2],
) -> Result<BracketBlock, Error> {
    let mut controls = Vec::with_capacity(12);
    for u in 0..3 {
        for v in [outer[u], inner[u]] {
            if v[2] <= 0 {
                return Err("edge treatment requires positive homogeneous weights");
            }
            for height in z {
                controls.push([
                    checked_i64(v[0])?,
                    checked_i64(v[1])?,
                    checked_i64(checked_mul(i128::from(height), v[2])?)?,
                    checked_i64(v[2])?,
                ]);
            }
        }
    }
    Ok(BracketBlock {
        id,
        degrees: [2, 1, 1],
        controls,
    })
}

/// Construct the retained prism after treating its upper-right vertical edge.
///
/// The input stock bounds are integral millimetres. Treatment dimensions are
/// rational millimetres. The constructor works entirely in homogeneous Rust
/// kernel data and rejects the operation if the requested treatment reaches a
/// neighbouring edge or any exact control cannot be represented.
pub fn treat_orthogonal_prism_corner(
    bounds: [[i64; 2]; 3],
    treatment: EdgeTreatment,
) -> Result<EdgeTreatmentResult, Error> {
    treat_orthogonal_prism_corner_impl(bounds, treatment, false)
}

/// Construct the same exact charts while allowing an indeterminate strict
/// Jacobian certificate at the tangent contact rail. A negative certificate
/// is still rejected. The caller must retain the singular-contact status in
/// its analysis contract; this is not a waiver for arbitrary invalid maps.
pub(crate) fn treat_orthogonal_prism_corner_with_contact_rail(
    bounds: [[i64; 2]; 3],
    treatment: EdgeTreatment,
) -> Result<EdgeTreatmentResult, Error> {
    treat_orthogonal_prism_corner_impl(bounds, treatment, true)
}

fn treat_orthogonal_prism_corner_impl(
    bounds: [[i64; 2]; 3],
    treatment: EdgeTreatment,
    allow_indeterminate_contact_rail: bool,
) -> Result<EdgeTreatmentResult, Error> {
    if bounds.iter().any(|axis| axis[0] >= axis[1]) {
        return Err("edge treatment requires positive stock extents");
    }
    let lengths = match treatment {
        EdgeTreatment::Fillet { radius } => vec![radius],
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => vec![setback_x, setback_y],
    };
    let denominator = common_denominator(&lengths)?;
    let (inner, removed_volume_mm3) = match treatment {
        EdgeTreatment::Fillet { radius } => {
            let r = scaled_length(radius, denominator)?;
            if r >= scaled_extent(extent(bounds[0]), denominator)?
                || r >= scaled_extent(extent(bounds[1]), denominator)?
            {
                return Err("fillet radius must fit strictly inside both stock extents");
            }
            let volume_numerator = r
                .checked_mul(r)
                .and_then(|value| value.checked_mul(extent(bounds[2])))
                .ok_or("fillet volume expression overflow")?;
            let denominator_squared = denominator
                .checked_mul(denominator)
                .ok_or("fillet volume expression overflow")?;
            (
                arc_controls(bounds, r, denominator)?,
                VolumeExpression {
                    constant_numerator: volume_numerator,
                    constant_denominator: denominator_squared,
                    pi_numerator: -volume_numerator,
                    pi_denominator: denominator_squared
                        .checked_mul(4)
                        .ok_or("fillet volume expression overflow")?,
                },
            )
        }
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => {
            let sx = scaled_length(setback_x, denominator)?;
            let sy = scaled_length(setback_y, denominator)?;
            if sx >= scaled_extent(extent(bounds[0]), denominator)?
                || sy >= scaled_extent(extent(bounds[1]), denominator)?
            {
                return Err("chamfer setbacks must fit strictly inside the stock extents");
            }
            let numerator = sx
                .checked_mul(sy)
                .and_then(|value| value.checked_mul(extent(bounds[2])))
                .ok_or("chamfer volume expression overflow")?;
            let volume_denominator = denominator
                .checked_mul(denominator)
                .and_then(|value| value.checked_mul(2))
                .ok_or("chamfer volume expression overflow")?;
            (
                chamfer_controls(bounds, sx, sy, denominator)?,
                VolumeExpression {
                    constant_numerator: numerator,
                    constant_denominator: volume_denominator,
                    pi_numerator: 0,
                    pi_denominator: 1,
                },
            )
        }
    };
    let [outer_x, outer_y] = outer_curves(bounds, denominator)?;
    let [inner_x, inner_y] = inner;
    let blocks = vec![
        make_block(
            "edge_treatment_x_side".into(),
            outer_x,
            inner_x,
            [bounds[2][0], bounds[2][1]],
        )?,
        make_block(
            "edge_treatment_y_side".into(),
            outer_y,
            inner_y,
            [bounds[2][0], bounds[2][1]],
        )?,
    ];
    for block in &blocks {
        let certificate = certify_spatial(block.degrees, &block.controls, Default::default());
        if certificate.status != CertificateStatus::Valid
            && !(allow_indeterminate_contact_rail
                && certificate.status == CertificateStatus::Indeterminate)
        {
            return Err(match certificate.status {
                CertificateStatus::Invalid => {
                    "edge treatment chart has a nonpositive closed-cube Jacobian"
                }
                CertificateStatus::Indeterminate => {
                    "edge treatment chart Jacobian certificate is indeterminate"
                }
                CertificateStatus::Valid => unreachable!(),
            });
        }
    }
    let incidence = enumerate_faces(&blocks).map_err(|_| "edge treatment face audit failed")?;
    if incidence.interfaces.len() != 1 {
        return Err("edge treatment blocks do not share exactly one complete face");
    }
    Ok(EdgeTreatmentResult {
        blocks,
        removed_volume_mm3,
        common_length_denominator: denominator,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn homogeneous_eval(curve: [HPoint; 3], t: f64) -> [f64; 2] {
        let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
        let mut h = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                h[j] += b[i] * curve[i][j] as f64;
            }
        }
        [h[0] / h[2], h[1] / h[2]]
    }

    #[test]
    fn standard_fillet_arc_is_exactly_circular_and_tangent_to_both_rails() {
        let bounds = [[-2, 18], [3, 31], [0, 9]];
        let d = 2;
        let r = 7;
        let [right_to_mid, mid_to_top] = arc_controls(bounds, r, d).unwrap();
        let physical_radius = r as f64 / d as f64;
        let center = [18.0 - physical_radius, 31.0 - physical_radius];
        for curve in [&right_to_mid, &mid_to_top] {
            for i in 0..=32 {
                let p = homogeneous_eval(*curve, i as f64 / 32.0);
                let distance = (p[0] - center[0]).hypot(p[1] - center[1]);
                assert!((distance - physical_radius).abs() < 1e-12);
            }
        }
        assert_eq!(right_to_mid[2][0] * d, (18 * d) * right_to_mid[2][2]);
        assert_eq!(mid_to_top[0][1] * d, (31 * d) * mid_to_top[0][2]);
        // Tangency is exact in the homogeneous endpoint jets: constant x at
        // the right contact, constant y at the top contact.
        assert_eq!(
            right_to_mid[1][0] * right_to_mid[2][2],
            right_to_mid[2][0] * right_to_mid[1][2]
        );
        assert_eq!(
            mid_to_top[0][1] * mid_to_top[1][2],
            mid_to_top[1][1] * mid_to_top[0][2]
        );
    }
}
