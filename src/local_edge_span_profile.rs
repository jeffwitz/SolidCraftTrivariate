//! Generic exact two-dimensional profiles for one local edge span.
//!
//! The input rails are oriented away from one common corner.  The module does
//! not know a recipe, feature or model name: a profile is admitted only from
//! the supplied tangent directions and exact rational lengths.  A fillet is
//! admitted for rational unit directions. Fillets are exact rational conics
//! for every such non-parallel frame.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

/// A point in the local two-dimensional treatment plane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point2 {
    pub x: i128,
    pub y: i128,
}

/// An oriented tangent direction, expressed in the input integer grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Vector2 {
    pub x: i128,
    pub y: i128,
}

/// One incident tangent/segment. `direction` points away from `corner`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TangentSegment {
    pub name: String,
    pub corner: Point2,
    pub direction: Vector2,
    /// Optional finite segment length. `None` denotes an unbounded tangent
    /// ray; when present, the contact setback must lie on the segment.
    pub extent: Option<RationalLength>,
}

/// A positive exact rational length.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RationalLength {
    pub numerator: i128,
    pub denominator: i128,
}

impl RationalLength {
    pub const fn new(numerator: i128, denominator: i128) -> Self {
        Self {
            numerator,
            denominator,
        }
    }

    fn validate(self) -> Result<(), ProfileRefusal> {
        if self.numerator <= 0 || self.denominator <= 0 {
            return Err(ProfileRefusal::NonPositiveLength);
        }
        Ok(())
    }
}

/// Which side of the first oriented rail contains the material wedge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MaterialOrientation {
    LeftOfFirstRail,
    RightOfFirstRail,
}

/// Requested exact local operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProfileOperation {
    Fillet {
        radius: RationalLength,
    },
    Chamfer {
        distance_first: RationalLength,
        distance_second: RationalLength,
    },
}

/// A model-independent profile request.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LocalEdgeProfileRequest {
    pub first: TangentSegment,
    pub second: TangentSegment,
    pub operation: ProfileOperation,
    pub material: MaterialOrientation,
}

/// Stable refusal reasons for this standalone constructor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProfileRefusal {
    EmptyRailName,
    RailsHaveDifferentCorners,
    ZeroDirection,
    ArithmeticOverflow,
    ParallelRails,
    IrrationalUnitDirection,
    MaterialWedgeOrientation,
    NonPositiveLength,
    ContactOutsideSegment,
    HomogeneousControlOverflow,
}

/// The exact profile class emitted by the constructor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProfileKind {
    FilletConic,
    ChamferSegment,
}

/// Homogeneous `(x*w, y*w, w)` control in one common integer gauge.
pub type HomogeneousControl = [i128; 3];

/// A named contact rail and the profile endpoint lying on it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContactRail {
    pub name: String,
    pub endpoint: HomogeneousControl,
}

/// Explicit approximation statement. This constructor emits only exact
/// profiles, hence the bound is always zero and the method is recorded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ApproximationBound {
    pub upper_bound: RationalLength,
    pub method: &'static str,
}

/// Result of constructing one profile span.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LocalEdgeProfile {
    pub kind: ProfileKind,
    pub controls: Vec<HomogeneousControl>,
    pub approximation: ApproximationBound,
    pub contact_rails: [ContactRail; 2],
    pub material: MaterialOrientation,
}

#[derive(Clone, Debug)]
struct UnitDirection {
    x: Q,
    y: Q,
}

fn rational(value: i128) -> Q {
    Q::from_integer(BigInt::from(value))
}

fn unit_direction(direction: Vector2) -> Result<UnitDirection, ProfileRefusal> {
    if direction.x == 0 && direction.y == 0 {
        return Err(ProfileRefusal::ZeroDirection);
    }
    let x = BigInt::from(direction.x);
    let y = BigInt::from(direction.y);
    let norm_squared = (&x * &x + &y * &y)
        .to_biguint()
        .ok_or(ProfileRefusal::ArithmeticOverflow)?;
    let norm = norm_squared.sqrt();
    if &norm * &norm != norm_squared {
        return Err(ProfileRefusal::IrrationalUnitDirection);
    }
    if norm.is_zero() {
        return Err(ProfileRefusal::ZeroDirection);
    }
    Ok(UnitDirection {
        x: Q::new(x, BigInt::from(norm.clone())),
        y: Q::new(y, BigInt::from(norm)),
    })
}

fn signed_cross(a: Vector2, b: Vector2) -> Result<i128, ProfileRefusal> {
    let left =
        a.x.checked_mul(b.y)
            .ok_or(ProfileRefusal::ArithmeticOverflow)?;
    let right =
        a.y.checked_mul(b.x)
            .ok_or(ProfileRefusal::ArithmeticOverflow)?;
    left.checked_sub(right)
        .ok_or(ProfileRefusal::ArithmeticOverflow)
}

fn scaled(point: Point2, direction: &UnitDirection, distance: RationalLength) -> [Q; 2] {
    let factor = Q::new(
        BigInt::from(distance.numerator),
        BigInt::from(distance.denominator),
    );
    scaled_by(point, direction, &factor)
}

fn scaled_by(point: Point2, direction: &UnitDirection, factor: &Q) -> [Q; 2] {
    [
        rational(point.x) + factor.clone() * direction.x.clone(),
        rational(point.y) + factor.clone() * direction.y.clone(),
    ]
}

fn check_extent_rational(segment: &TangentSegment, distance: &Q) -> Result<(), ProfileRefusal> {
    if distance <= &Q::zero() {
        return Err(ProfileRefusal::NonPositiveLength);
    }
    if let Some(extent) = segment.extent {
        extent.validate()?;
        let available = Q::new(
            BigInt::from(extent.numerator),
            BigInt::from(extent.denominator),
        );
        if distance > &available {
            return Err(ProfileRefusal::ContactOutsideSegment);
        }
    }
    Ok(())
}

fn check_extent(segment: &TangentSegment, distance: RationalLength) -> Result<(), ProfileRefusal> {
    distance.validate()?;
    if let Some(extent) = segment.extent {
        extent.validate()?;
        let requested = Q::new(
            BigInt::from(distance.numerator),
            BigInt::from(distance.denominator),
        );
        let available = Q::new(
            BigInt::from(extent.numerator),
            BigInt::from(extent.denominator),
        );
        if requested > available {
            return Err(ProfileRefusal::ContactOutsideSegment);
        }
    }
    Ok(())
}

fn weighted(point: &[Q; 2], w: &Q) -> [Q; 3] {
    [
        point[0].clone() * w.clone(),
        point[1].clone() * w.clone(),
        w.clone(),
    ]
}

fn integer_gauge(points: &[[Q; 3]]) -> Result<Vec<HomogeneousControl>, ProfileRefusal> {
    let denominator = points
        .iter()
        .flatten()
        .fold(BigInt::one(), |gcd, value| gcd.lcm(value.denom()));
    let mut integer_points = Vec::with_capacity(points.len());
    for point in points {
        let mut output = [BigInt::zero(), BigInt::zero(), BigInt::zero()];
        for (slot, value) in output.iter_mut().zip(point) {
            *slot = value.numer() * (&denominator / value.denom());
        }
        integer_points.push(output);
    }
    let common = integer_points
        .iter()
        .flatten()
        .fold(BigInt::zero(), |gcd, value| gcd.gcd(&value.abs()));
    if common.is_zero() {
        return Err(ProfileRefusal::HomogeneousControlOverflow);
    }
    integer_points
        .into_iter()
        .map(|point| {
            let values = point.map(|value| value / &common);
            if values[2] <= BigInt::zero() {
                return Err(ProfileRefusal::HomogeneousControlOverflow);
            }
            values
                .map(|value| {
                    value
                        .to_i128()
                        .ok_or(ProfileRefusal::HomogeneousControlOverflow)
                })
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| ProfileRefusal::HomogeneousControlOverflow)
        })
        .collect()
}

fn validate_request(
    request: &LocalEdgeProfileRequest,
) -> Result<(UnitDirection, UnitDirection), ProfileRefusal> {
    if request.first.name.is_empty() || request.second.name.is_empty() {
        return Err(ProfileRefusal::EmptyRailName);
    }
    if request.first.corner != request.second.corner {
        return Err(ProfileRefusal::RailsHaveDifferentCorners);
    }
    let first = unit_direction(request.first.direction)?;
    let second = unit_direction(request.second.direction)?;
    let cross = signed_cross(request.first.direction, request.second.direction)?;
    if cross == 0 {
        return Err(ProfileRefusal::ParallelRails);
    }
    let material_on_left = matches!(request.material, MaterialOrientation::LeftOfFirstRail);
    if (cross > 0) != material_on_left {
        return Err(ProfileRefusal::MaterialWedgeOrientation);
    }
    Ok((first, second))
}

fn build_chamfer(
    request: &LocalEdgeProfileRequest,
    first: &UnitDirection,
    second: &UnitDirection,
    distance_first: RationalLength,
    distance_second: RationalLength,
) -> Result<LocalEdgeProfile, ProfileRefusal> {
    check_extent(&request.first, distance_first)?;
    check_extent(&request.second, distance_second)?;
    let a = scaled(request.first.corner, first, distance_first);
    let b = scaled(request.second.corner, second, distance_second);
    let controls = integer_gauge(&[
        [a[0].clone(), a[1].clone(), rational(1)],
        [b[0].clone(), b[1].clone(), rational(1)],
    ])?;
    Ok(LocalEdgeProfile {
        kind: ProfileKind::ChamferSegment,
        contact_rails: [
            ContactRail {
                name: request.first.name.clone(),
                endpoint: controls[0],
            },
            ContactRail {
                name: request.second.name.clone(),
                endpoint: controls[1],
            },
        ],
        controls,
        approximation: ApproximationBound {
            upper_bound: RationalLength::new(0, 1),
            method: "exact rational line segment",
        },
        material: request.material,
    })
}

fn build_fillet(
    request: &LocalEdgeProfileRequest,
    first: &UnitDirection,
    second: &UnitDirection,
    radius: RationalLength,
) -> Result<LocalEdgeProfile, ProfileRefusal> {
    let (request, first, second) = canonical_fillet_request(request, first, second);
    let request = &request;
    radius.validate()?;
    let dot = first.x.clone() * second.x.clone() + first.y.clone() * second.y.clone();
    let cross = first.x.clone() * second.y.clone() - first.y.clone() * second.x.clone();
    let sine = cross.abs();
    let radius_q = Q::new(
        BigInt::from(radius.numerator),
        BigInt::from(radius.denominator),
    );
    let setback = radius_q * (Q::one() + dot.clone()) / sine;
    check_extent_rational(&request.first, &setback)?;
    check_extent_rational(&request.second, &setback)?;
    let a = scaled_by(request.first.corner, &first, &setback);
    let b = scaled_by(request.second.corner, &second, &setback);
    // The arc subtends pi-theta, hence w1^2/(w0*w2)=sin(theta/2)^2.
    // With w0=w1=1 this gives w2=2/(1-cos(theta)); at 90 degrees the
    // existing [1,1,2] control gauge is preserved exactly.
    let second_weight = Q::from_integer(BigInt::from(2)) / (Q::one() - dot);
    let corner = [
        rational(request.first.corner.x),
        rational(request.first.corner.y),
    ];
    let controls = integer_gauge(&[
        weighted(&a, &Q::one()),
        weighted(&corner, &Q::one()),
        weighted(&b, &second_weight),
    ])?;
    Ok(LocalEdgeProfile {
        kind: ProfileKind::FilletConic,
        contact_rails: [
            ContactRail {
                name: request.first.name.clone(),
                endpoint: controls[0],
            },
            ContactRail {
                name: request.second.name.clone(),
                endpoint: controls[2],
            },
        ],
        controls,
        approximation: ApproximationBound {
            upper_bound: RationalLength::new(0, 1),
            method: "exact rational circular conic",
        },
        material: request.material,
    })
}

fn canonical_fillet_request(
    request: &LocalEdgeProfileRequest,
    first: &UnitDirection,
    second: &UnitDirection,
) -> (LocalEdgeProfileRequest, UnitDirection, UnitDirection) {
    let key = |rail: &TangentSegment| {
        (
            rail.name.clone(),
            rail.direction.x,
            rail.direction.y,
            rail.corner.x,
            rail.corner.y,
            rail.extent
                .map(|length| (length.numerator, length.denominator)),
        )
    };
    if key(&request.first) <= key(&request.second) {
        return (request.clone(), first.clone(), second.clone());
    }
    let mut canonical = request.clone();
    std::mem::swap(&mut canonical.first, &mut canonical.second);
    canonical.material = match request.material {
        MaterialOrientation::LeftOfFirstRail => MaterialOrientation::RightOfFirstRail,
        MaterialOrientation::RightOfFirstRail => MaterialOrientation::LeftOfFirstRail,
    };
    (canonical, second.clone(), first.clone())
}

/// Construct one exact local fillet or chamfer profile.
pub fn construct_local_edge_profile(
    request: &LocalEdgeProfileRequest,
) -> Result<LocalEdgeProfile, ProfileRefusal> {
    let (first, second) = validate_request(request)?;
    match request.operation {
        ProfileOperation::Fillet { radius } => build_fillet(request, &first, &second, radius),
        ProfileOperation::Chamfer {
            distance_first,
            distance_second,
        } => build_chamfer(request, &first, &second, distance_first, distance_second),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rail(name: &str, x: i128, y: i128) -> TangentSegment {
        TangentSegment {
            name: name.into(),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x, y },
            extent: None,
        }
    }

    fn point(control: HomogeneousControl) -> [Q; 2] {
        [
            Q::new(BigInt::from(control[0]), BigInt::from(control[2])),
            Q::new(BigInt::from(control[1]), BigInt::from(control[2])),
        ]
    }

    fn assert_circle(controls: &[HomogeneousControl], center: [Q; 2], radius: Q) {
        // The homogenized circle residual has degree at most four. Checking
        // all five power-basis coefficients proves the identity on the span.
        // Convert each homogeneous quadratic from Bernstein to power basis.
        let power = |axis: usize| {
            [
                Q::from_integer(BigInt::from(controls[0][axis])),
                Q::from_integer(BigInt::from(2 * (controls[1][axis] - controls[0][axis]))),
                Q::from_integer(BigInt::from(
                    controls[0][axis] - 2 * controls[1][axis] + controls[2][axis],
                )),
            ]
        };
        let w = power(2);
        let x = power(0)
            .iter()
            .zip(w.iter())
            .map(|(x, w)| x.clone() - center[0].clone() * w.clone())
            .collect::<Vec<_>>();
        let y = power(1)
            .iter()
            .zip(w.iter())
            .map(|(y, w)| y.clone() - center[1].clone() * w.clone())
            .collect::<Vec<_>>();
        let mut residual = vec![Q::zero(); 5];
        for i in 0..3 {
            for j in 0..3 {
                residual[i + j] += x[i].clone() * x[j].clone() + y[i].clone() * y[j].clone()
                    - radius.clone().pow(2) * w[i].clone() * w[j].clone();
            }
        }
        assert!(
            residual.iter().all(Zero::is_zero),
            "circle residual: {residual:?}"
        );
    }

    fn half(controls: &[HomogeneousControl]) -> [Q; 2] {
        let denominator = Q::from_integer(
            BigInt::from(controls[0][2])
                + BigInt::from(2 * controls[1][2])
                + BigInt::from(controls[2][2]),
        );
        [
            Q::from_integer(
                BigInt::from(controls[0][0])
                    + BigInt::from(2 * controls[1][0])
                    + BigInt::from(controls[2][0]),
            ) / denominator.clone(),
            Q::from_integer(
                BigInt::from(controls[0][1])
                    + BigInt::from(2 * controls[1][1])
                    + BigInt::from(controls[2][1]),
            ) / denominator,
        ]
    }

    #[test]
    fn axis_fillet_is_an_exact_named_quarter_conic() {
        let request = LocalEdgeProfileRequest {
            first: rail("first", 1, 0),
            second: rail("second", 0, 1),
            operation: ProfileOperation::Fillet {
                radius: RationalLength::new(2, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        };
        let profile = construct_local_edge_profile(&request).unwrap();
        assert_eq!(profile.kind, ProfileKind::FilletConic);
        assert_eq!(profile.approximation.upper_bound, RationalLength::new(0, 1));
        assert_eq!(profile.contact_rails[0].name, "first");
        assert_eq!(profile.contact_rails[1].name, "second");
        assert_eq!(
            point(profile.controls[0]),
            [Q::new(2.into(), 1.into()), Q::zero()]
        );
        assert_eq!(
            point(profile.controls[2]),
            [Q::zero(), Q::new(2.into(), 1.into())]
        );
        assert_eq!(point(profile.controls[1]), [Q::zero(), Q::zero()]);
        assert_eq!(profile.controls, vec![[2, 0, 1], [0, 0, 1], [0, 4, 2]]);
        let midpoint = half(&profile.controls);
        let center = [Q::new(2.into(), 1.into()), Q::new(2.into(), 1.into())];
        let radius_squared = (midpoint[0].clone() - center[0].clone()).pow(2)
            + (midpoint[1].clone() - center[1].clone()).pow(2);
        assert_eq!(radius_squared, Q::new(4.into(), 1.into()));
    }

    #[test]
    fn pythagorean_rotated_frame_is_exact_and_scale_invariant() {
        let request = LocalEdgeProfileRequest {
            first: rail("a", 3, 4),
            second: rail("b", -4, 3),
            operation: ProfileOperation::Fillet {
                radius: RationalLength::new(5, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        };
        let profile = construct_local_edge_profile(&request).unwrap();
        assert_eq!(profile.kind, ProfileKind::FilletConic);
        assert!(profile.controls.iter().all(|control| control[2] > 0));
        assert_eq!(
            profile.approximation.method,
            "exact rational circular conic"
        );
    }

    #[test]
    fn acute_and_obtuse_rational_angles_make_exact_tangent_circles() {
        for (vx, vy, setback, center) in [
            (
                3,
                4,
                Q::from_integer(4.into()),
                [Q::from_integer(4.into()), Q::from_integer(2.into())],
            ),
            (
                -3,
                4,
                Q::from_integer(1.into()),
                [Q::from_integer(1.into()), Q::from_integer(2.into())],
            ),
        ] {
            let request = LocalEdgeProfileRequest {
                first: rail("a", 1, 0),
                second: rail("b", vx, vy),
                operation: ProfileOperation::Fillet {
                    radius: RationalLength::new(2, 1),
                },
                material: MaterialOrientation::LeftOfFirstRail,
            };
            let profile = construct_local_edge_profile(&request).unwrap();
            let reversed = LocalEdgeProfileRequest {
                first: request.second.clone(),
                second: request.first.clone(),
                operation: request.operation,
                material: MaterialOrientation::RightOfFirstRail,
            };
            assert_eq!(
                construct_local_edge_profile(&reversed).unwrap().controls,
                profile.controls
            );
            let a = point(profile.controls[0]);
            let b = point(profile.controls[2]);
            assert_eq!(a[0], setback);
            assert_eq!(a[1], Q::zero());
            let u = unit_direction(request.first.direction).unwrap();
            let v = unit_direction(request.second.direction).unwrap();
            let center_a = [
                center[0].clone() - a[0].clone(),
                center[1].clone() - a[1].clone(),
            ];
            let center_b = [
                center[0].clone() - b[0].clone(),
                center[1].clone() - b[1].clone(),
            ];
            assert_eq!(
                center_a[0].clone() * u.x + center_a[1].clone() * u.y,
                Q::zero()
            );
            assert_eq!(
                center_b[0].clone() * v.x + center_b[1].clone() * v.y,
                Q::zero()
            );
            assert_circle(&profile.controls, center, Q::from_integer(2.into()));
        }
    }

    #[test]
    fn extent_is_checked_against_angular_setback() {
        let mut request = LocalEdgeProfileRequest {
            first: rail("a", 1, 0),
            second: rail("b", 3, 4),
            operation: ProfileOperation::Fillet {
                radius: RationalLength::new(2, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        };
        request.first.extent = Some(RationalLength::new(3, 1));
        assert_eq!(
            construct_local_edge_profile(&request),
            Err(ProfileRefusal::ContactOutsideSegment)
        );
    }

    #[test]
    fn seeded_rational_angles_are_pose_and_scale_invariant() {
        for scale in 1_i128..=4 {
            for quarter_turn in 0..4 {
                let rotate = |x: i128, y: i128| match quarter_turn {
                    0 => (x, y),
                    1 => (-y, x),
                    2 => (-x, -y),
                    _ => (y, -x),
                };
                let corner = Point2 {
                    x: 17 * scale,
                    y: -11 * scale,
                };
                let (ux, uy) = rotate(scale, 0);
                let (vx, vy) = rotate(3 * scale, 4 * scale);
                let request = LocalEdgeProfileRequest {
                    first: TangentSegment {
                        name: "a".into(),
                        corner,
                        direction: Vector2 { x: ux, y: uy },
                        extent: None,
                    },
                    second: TangentSegment {
                        name: "b".into(),
                        corner,
                        direction: Vector2 { x: vx, y: vy },
                        extent: None,
                    },
                    operation: ProfileOperation::Fillet {
                        radius: RationalLength::new(2 * scale, 1),
                    },
                    material: MaterialOrientation::LeftOfFirstRail,
                };
                let profile = construct_local_edge_profile(&request).unwrap();
                let (cx, cy) = rotate(4 * scale, 2 * scale);
                assert_circle(
                    &profile.controls,
                    [rational(corner.x + cx), rational(corner.y + cy)],
                    rational(2 * scale),
                );
            }
        }
    }

    #[test]
    fn asymmetric_chamfer_is_an_exact_segment() {
        let request = LocalEdgeProfileRequest {
            first: rail("rail-A", 1, 0),
            second: rail("rail-B", 0, 1),
            operation: ProfileOperation::Chamfer {
                distance_first: RationalLength::new(2, 1),
                distance_second: RationalLength::new(3, 2),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        };
        let profile = construct_local_edge_profile(&request).unwrap();
        assert_eq!(profile.kind, ProfileKind::ChamferSegment);
        assert_eq!(profile.controls.len(), 2);
        assert_eq!(
            point(profile.controls[0]),
            [Q::new(2.into(), 1.into()), Q::zero()]
        );
        assert_eq!(
            point(profile.controls[1]),
            [Q::zero(), Q::new(3.into(), 2.into())]
        );
    }

    #[test]
    fn noncertifiable_frames_and_invalid_orientation_are_refused() {
        let irrational = LocalEdgeProfileRequest {
            first: rail("a", 1, 1),
            second: rail("b", -1, 1),
            operation: ProfileOperation::Fillet {
                radius: RationalLength::new(1, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        };
        assert_eq!(
            construct_local_edge_profile(&irrational),
            Err(ProfileRefusal::IrrationalUnitDirection)
        );

        let wrong_side = LocalEdgeProfileRequest {
            first: rail("a", 1, 0),
            second: rail("b", 0, 1),
            operation: ProfileOperation::Chamfer {
                distance_first: RationalLength::new(1, 1),
                distance_second: RationalLength::new(1, 1),
            },
            material: MaterialOrientation::RightOfFirstRail,
        };
        assert_eq!(
            construct_local_edge_profile(&wrong_side),
            Err(ProfileRefusal::MaterialWedgeOrientation)
        );
    }
}
