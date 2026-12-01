//! Outward-rounded Bernstein certificate for local regularity of complete
//! rational trivariate Bézier maps on the closed unit cube.
//!
//! This certifies only the sign of the Jacobian determinant. It does not
//! establish injectivity, boundary compatibility, or partition of a solid.

use crate::{
    exact::{
        normalize_homogeneous_points, polynomial::tensor_boundary_division_terms,
        tensor_jacobian::point_collapsed_quotient_has_zero_boundary_plane,
    },
    planar::{binomial_ratio, Interval},
};
use num_bigint::BigInt;

/// Explicit search limits. The leaf budget counts terminal regions in the
/// binary subdivision tree; `max_depth` bounds the number of cuts on a path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CertificateBudget {
    pub max_leaves: usize,
    pub max_depth: u8,
}

impl Default for CertificateBudget {
    fn default() -> Self {
        Self {
            max_leaves: 4096,
            max_depth: 20,
        }
    }
}

/// Final status for the local determinant sign.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CertificateStatus {
    /// Every leaf has a rigorously positive determinant lower bound.
    Valid,
    /// A dyadic corner is rigorously nonpositive, or the input is invalid.
    Invalid,
    /// The requested conclusion was not proved within the arithmetic/budget.
    Indeterminate,
}

/// One exact dyadic interval `[numerator/2^depth,(numerator+1)/2^depth]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DyadicInterval {
    pub numerator: u32,
    pub depth: u8,
}

/// Parameter box for one Bernstein leaf, in `(u,v,w)` order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DyadicBox {
    pub axes: [DyadicInterval; 3],
}

/// A closed-box corner where a nonpositive determinant is proved.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonPositiveWitness {
    pub domain: DyadicBox,
    /// `false` selects the lower endpoint; `true` the upper endpoint.
    pub upper_corner: [bool; 3],
    /// Conservative upper bound for `det(DX)` in mm³ at the witness.
    pub determinant_upper_bound_mm3: f64,
}

/// Auditable status, bound, witness localization, and actual search use.
#[derive(Debug, Clone, PartialEq)]
pub struct SpatialCertificate {
    pub status: CertificateStatus,
    /// Conservative positive lower bound, present only for `Valid`.
    pub determinant_lower_bound_mm3: Option<f64>,
    /// Localized nonpositive point, present when a witness is established.
    pub witness: Option<NonPositiveWitness>,
    pub leaves_used: usize,
    pub max_depth_reached: u8,
    pub reason: Option<&'static str>,
}

/// Parameter-boundary face declared to collapse along one of its tangent axes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CollapsedFaceDeclaration {
    pub face_axis: usize,
    pub upper: bool,
    pub collapse_axis: usize,
}

/// Result of the exact face-collapse check plus strict quotient-sign proof.
/// `geometric_validity` is a local orientation result; it does not claim
/// global injectivity, boundary closure, or material coverage.
#[derive(Debug, Clone, PartialEq)]
pub struct CollapsedSpatialCertificate {
    pub geometric_validity: CollapsedGeometryStatus,
    pub map_regularity: CollapsedMapRegularity,
    pub analysis_admissibility: AnalysisAdmissibility,
    pub quotient_jacobian_lower_bound: Option<f64>,
    pub leaves_used: usize,
    pub max_depth_reached: u8,
    pub reason: Option<&'static str>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CollapsedGeometryStatus {
    /// Exact collapse is proved and the Jacobian has the declared orientation
    /// away from the face. Global injectivity and coverage remain external.
    LocalOrientationValid,
    Invalid,
    Indeterminate,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CollapsedMapRegularity {
    StrictAwayFromFace {
        face_axis: usize,
        upper: bool,
        collapse_axis: usize,
        vanishing_order: u8,
    },
    /// Local orientation is certified away from a face whose image is one
    /// point. This does not claim global injectivity or solid coverage.
    StrictAwayFromPointFace {
        face_axis: usize,
        upper: bool,
        vanishing_order: u8,
    },
    Invalid,
    Indeterminate,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisAdmissibility {
    /// This geometric certificate does not qualify a field space or its
    /// singular integrals for analysis.
    Unresolved { reason: &'static str },
}

#[derive(Clone)]
struct TensorBernstein {
    degrees: [usize; 3],
    values: Vec<Interval>,
}

impl TensorBernstein {
    fn flat([i, j, k]: [usize; 3], d: [usize; 3]) -> usize {
        (i * (d[1] + 1) + j) * (d[2] + 1) + k
    }

    fn get(&self, p: [usize; 3]) -> Interval {
        self.values[Self::flat(p, self.degrees)]
    }

    fn derivative(&self, axis: usize) -> Self {
        let mut degrees = self.degrees;
        let degree = degrees[axis];
        degrees[axis] -= 1;
        let mut values = Vec::with_capacity((degrees[0] + 1) * (degrees[1] + 1) * (degrees[2] + 1));
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    let p = [i, j, k];
                    let mut next = p;
                    next[axis] += 1;
                    values.push(
                        self.get(next)
                            .sub(self.get(p))
                            .mul(Interval::exact(degree as f64)),
                    );
                }
            }
        }
        Self { degrees, values }
    }

    fn add(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.degrees, rhs.degrees);
        Self {
            degrees: self.degrees,
            values: self
                .values
                .iter()
                .zip(&rhs.values)
                .map(|(a, b)| a.add(*b))
                .collect(),
        }
    }

    fn negate(&self) -> Self {
        Self {
            degrees: self.degrees,
            values: self
                .values
                .iter()
                .map(|v| v.mul(Interval::exact(-1.0)))
                .collect(),
        }
    }

    fn divide_by_boundary_parameter(&self, axis: usize, upper: bool) -> Result<Self, &'static str> {
        // The exact control-net identity is checked before this call. The
        // stored values here are outward interval enclosures of the exact
        // homogeneous Jacobian numerator, so applying the rational Bernstein
        // factors produces an outward enclosure of the exact quotient.
        let (degrees, terms) = tensor_boundary_division_terms(self.degrees, axis, upper)?;
        let mut values =
            vec![Interval::exact(0.0); (degrees[0] + 1) * (degrees[1] + 1) * (degrees[2] + 1)];
        for (target, source, numerator, denominator) in terms {
            let factor = Interval::exact(numerator as f64).div(Interval::exact(denominator as f64));
            values[target] = self.values[source].mul(factor);
        }
        Ok(Self { degrees, values })
    }

    fn product(&self, rhs: &Self) -> Self {
        let degree = std::array::from_fn(|a| self.degrees[a] + rhs.degrees[a]);
        let count = (degree[0] + 1) * (degree[1] + 1) * (degree[2] + 1);
        let mut values = vec![Interval::exact(0.0); count];
        for i in 0..=self.degrees[0] {
            for j in 0..=self.degrees[1] {
                for k in 0..=self.degrees[2] {
                    let a = [i, j, k];
                    for m in 0..=rhs.degrees[0] {
                        for n in 0..=rhs.degrees[1] {
                            for q in 0..=rhs.degrees[2] {
                                let b = [m, n, q];
                                let factor = binomial_ratio(self.degrees[0], i, rhs.degrees[0], m)
                                    .mul(binomial_ratio(self.degrees[1], j, rhs.degrees[1], n))
                                    .mul(binomial_ratio(self.degrees[2], k, rhs.degrees[2], q));
                                let term = self.get(a).mul(rhs.get(b)).mul(factor);
                                let out = [i + m, j + n, k + q];
                                let index = Self::flat(out, degree);
                                values[index] = values[index].add(term);
                            }
                        }
                    }
                }
            }
        }
        Self {
            degrees: degree,
            values,
        }
    }

    fn bisect(&self, axis: usize) -> [Self; 2] {
        let mut children = [
            Self {
                degrees: self.degrees,
                values: vec![Interval::exact(0.0); self.values.len()],
            },
            Self {
                degrees: self.degrees,
                values: vec![Interval::exact(0.0); self.values.len()],
            },
        ];
        let n = self.degrees[axis];
        let other: Vec<usize> = (0..3).filter(|a| *a != axis).collect();
        for a in 0..=self.degrees[other[0]] {
            for b in 0..=self.degrees[other[1]] {
                let mut line = Vec::with_capacity(n + 1);
                for t in 0..=n {
                    let mut p = [0; 3];
                    p[axis] = t;
                    p[other[0]] = a;
                    p[other[1]] = b;
                    line.push(self.get(p));
                }
                for depth in 0..=n {
                    let mut lp = [0; 3];
                    lp[axis] = depth;
                    lp[other[0]] = a;
                    lp[other[1]] = b;
                    children[0].values[Self::flat(lp, self.degrees)] = line[0];
                    let mut rp = [0; 3];
                    rp[axis] = n - depth;
                    rp[other[0]] = a;
                    rp[other[1]] = b;
                    children[1].values[Self::flat(rp, self.degrees)] = line[n - depth];
                    for t in 0..(n - depth) {
                        line[t] = line[t].add(line[t + 1]).mul(Interval::exact(0.5));
                    }
                }
            }
        }
        children
    }

    fn variation_axis(&self) -> usize {
        let mut scores = [0.0_f64; 3];
        for axis in 0..3 {
            if self.degrees[axis] == 0 {
                continue;
            }
            let other: Vec<usize> = (0..3).filter(|a| *a != axis).collect();
            for a in 0..=self.degrees[other[0]] {
                for b in 0..=self.degrees[other[1]] {
                    for t in 0..self.degrees[axis] {
                        let mut p = [0; 3];
                        p[axis] = t;
                        p[other[0]] = a;
                        p[other[1]] = b;
                        let mut q = p;
                        q[axis] += 1;
                        let x = self.get(p);
                        let y = self.get(q);
                        let xm = x.lo * 0.5 + x.hi * 0.5;
                        let ym = y.lo * 0.5 + y.hi * 0.5;
                        scores[axis] = scores[axis].max((ym - xm).abs());
                    }
                }
            }
        }
        (0..3)
            .filter(|a| self.degrees[*a] > 0)
            .max_by(|a, b| scores[*a].total_cmp(&scores[*b]))
            .unwrap_or(0)
    }

    fn corner_nonpositive(&self) -> Option<([bool; 3], Interval)> {
        for mask in 0..8 {
            let p = std::array::from_fn(|axis| {
                if mask & (1 << axis) == 0 {
                    0
                } else {
                    self.degrees[axis]
                }
            });
            let value = self.get(p);
            if value.hi <= 0.0 {
                return Some((std::array::from_fn(|axis| mask & (1 << axis) != 0), value));
            }
        }
        None
    }
}

#[derive(Clone, Copy)]
struct SearchNode {
    domain: DyadicBox,
    depth: u8,
}

/// Certify the Jacobian determinant of one complete homogeneous map.
///
/// Controls are ordered with the last parameter varying fastest and stored as
/// `[X,Y,Z,W]` integer coefficients. Every input is enclosed after exact
/// binary scaling by `2^-63`; Bernstein products and subdivision use outward
/// intervals. The determinant lower bound uses the physical unit represented
/// by the control ratios (mm³ for native bracket blocks). The routine makes no
/// global injectivity claim.
pub fn certify_spatial(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    budget: CertificateBudget,
) -> SpatialCertificate {
    let invalid = |reason| SpatialCertificate {
        status: CertificateStatus::Invalid,
        determinant_lower_bound_mm3: None,
        witness: None,
        leaves_used: 0,
        max_depth_reached: 0,
        reason: Some(reason),
    };
    let indeterminate = |reason, leaves, depth| SpatialCertificate {
        status: CertificateStatus::Indeterminate,
        determinant_lower_bound_mm3: None,
        witness: None,
        leaves_used: leaves,
        max_depth_reached: depth,
        reason: Some(reason),
    };
    if !supported_degree_family(degrees) {
        return invalid("unsupported degree family or control count");
    }
    let count = (degrees[0] + 1)
        .checked_mul(degrees[1] + 1)
        .and_then(|x| x.checked_mul(degrees[2] + 1));
    if count != Some(controls.len()) {
        return invalid("unsupported degree family or control count");
    }
    if controls.iter().any(|c| c[3] <= 0) {
        return invalid("homogeneous weights must be strictly positive i64");
    }
    if budget.max_leaves == 0 || budget.max_depth > 31 {
        return indeterminate("invalid search budget", 0, 0);
    }

    let (numerator, w) = homogeneous_jacobian(degrees, controls);
    certify_positive_numerator(numerator, w, budget)
}

fn certify_positive_numerator(
    numerator: TensorBernstein,
    w: TensorBernstein,
    budget: CertificateBudget,
) -> SpatialCertificate {
    let indeterminate = |reason, leaves, depth| SpatialCertificate {
        status: CertificateStatus::Indeterminate,
        determinant_lower_bound_mm3: None,
        witness: None,
        leaves_used: leaves,
        max_depth_reached: depth,
        reason: Some(reason),
    };
    let w_lower = w.values.iter().map(|x| x.lo).fold(f64::INFINITY, f64::min);
    let w_upper = w
        .values
        .iter()
        .map(|x| x.hi)
        .fold(f64::NEG_INFINITY, f64::max);
    let w_range = Interval {
        lo: w_lower,
        hi: w_upper,
    };
    if !w_range.finite() || w_lower <= 0.0 {
        return indeterminate("positive-weight interval enclosure failed", 0, 0);
    }
    let w4 = w_range.mul(w_range).mul(w_range).mul(w_range);
    if !w4.finite() || w4.lo <= 0.0 {
        return indeterminate("weight fourth-power enclosure failed", 0, 0);
    }

    let start = SearchNode {
        domain: DyadicBox {
            axes: [DyadicInterval {
                numerator: 0,
                depth: 0,
            }; 3],
        },
        depth: 0,
    };
    let mut stack = vec![(numerator, start)];
    let mut leaves = 0usize;
    let mut leaves_created = 1usize;
    let mut max_depth = 0u8;
    let mut lower_numerator = f64::INFINITY;
    while let Some((poly, node)) = stack.pop() {
        max_depth = max_depth.max(node.depth);
        if let Some((corner, value)) = poly.corner_nonpositive() {
            let quotient = Interval::exact(value.hi).div(w4);
            if !quotient.finite() {
                return indeterminate("witness quotient is nonfinite", leaves_created, max_depth);
            }
            let determinant_upper_bound_mm3 = if value.hi == 0.0 { 0.0 } else { quotient.hi };
            return SpatialCertificate {
                status: CertificateStatus::Invalid,
                determinant_lower_bound_mm3: None,
                witness: Some(NonPositiveWitness {
                    domain: node.domain,
                    upper_corner: corner,
                    determinant_upper_bound_mm3,
                }),
                leaves_used: leaves_created,
                max_depth_reached: max_depth,
                reason: Some("a dyadic corner has a nonpositive determinant upper bound"),
            };
        }
        let min_lower = poly
            .values
            .iter()
            .map(|x| x.lo)
            .fold(f64::INFINITY, f64::min);
        if min_lower > 0.0 {
            lower_numerator = lower_numerator.min(min_lower);
            leaves += 1;
            continue;
        }
        if node.depth >= budget.max_depth {
            return indeterminate(
                "depth budget exhausted before positivity was proved",
                leaves_created,
                max_depth,
            );
        }
        if leaves_created >= budget.max_leaves {
            return indeterminate(
                "leaf budget exhausted before positivity was proved",
                leaves_created,
                max_depth,
            );
        }
        let axis = poly.variation_axis();
        if node.domain.axes[axis].depth >= 31 {
            return indeterminate(
                "dyadic domain depth exceeds supported locator",
                leaves_created,
                max_depth,
            );
        }
        let [left, right] = poly.bisect(axis);
        let old = node.domain.axes[axis];
        let mut left_domain = node.domain;
        let mut right_domain = node.domain;
        let Some(left_numerator) = old.numerator.checked_mul(2) else {
            return indeterminate("dyadic locator overflow", leaves_created, max_depth);
        };
        let Some(right_numerator) = left_numerator.checked_add(1) else {
            return indeterminate("dyadic locator overflow", leaves_created, max_depth);
        };
        left_domain.axes[axis] = DyadicInterval {
            numerator: left_numerator,
            depth: old.depth + 1,
        };
        right_domain.axes[axis] = DyadicInterval {
            numerator: right_numerator,
            depth: old.depth + 1,
        };
        let child_depth = node.depth + 1;
        stack.push((
            right,
            SearchNode {
                domain: right_domain,
                depth: child_depth,
            },
        ));
        stack.push((
            left,
            SearchNode {
                domain: left_domain,
                depth: child_depth,
            },
        ));
        leaves_created += 1;
    }
    if leaves == 0 || !lower_numerator.is_finite() {
        return indeterminate(
            "no finite positive Bernstein lower bound",
            leaves_created,
            max_depth,
        );
    }
    let lower = Interval::exact(lower_numerator).div(w4);
    if !lower.finite() || lower.lo <= 0.0 {
        return indeterminate(
            "determinant quotient is not strictly positive",
            leaves_created,
            max_depth,
        );
    }
    SpatialCertificate {
        status: CertificateStatus::Valid,
        determinant_lower_bound_mm3: Some(lower.lo),
        witness: None,
        leaves_used: leaves_created,
        max_depth_reached: max_depth,
        reason: None,
    }
}

/// Certify one declared collapsed boundary face. The collapse direction is a
/// tangent axis of that face. Every control row along that direction must be
/// projectively equal, and the positive projective scales must have an exact
/// rank-one factorization across the two tangent axes (or an equivalent exact
/// map identity). Together these prove that the Euclidean map is independent
/// of the declared parameter on the face, hence the homogeneous Jacobian
/// numerator vanishes there. Its outward-rounded Bernstein net is divided by
/// the corresponding boundary parameter factor; strict positivity of the
/// quotient proves first-order vanishing and local orientation away from the
/// face.
///
/// The result does not prove global injectivity or coverage, and deliberately
/// leaves analysis admissibility unresolved.
pub fn certify_with_collapsed_face(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    collapsed: CollapsedFaceDeclaration,
    budget: CertificateBudget,
) -> CollapsedSpatialCertificate {
    if let Err(reason) = validate_collapsed_input(degrees, controls, collapsed) {
        return invalid_collapsed(reason);
    }
    if budget.max_leaves == 0 || budget.max_depth > 31 {
        return indeterminate_collapsed("invalid search budget", 0, 0);
    }

    let (numerator, weights) = homogeneous_jacobian(degrees, controls);
    let quotient =
        match numerator.divide_by_boundary_parameter(collapsed.face_axis, collapsed.upper) {
            Ok(quotient) => quotient,
            Err(reason) => return invalid_collapsed(reason),
        };
    let certificate = certify_positive_numerator(quotient, weights, budget);
    collapsed_certificate_from_quotient(certificate, collapsed)
}

/// Certify local orientation for a parameter face whose entire image is one
/// point. The homogeneous Jacobian numerator has an exact second-order factor
/// in the normal boundary parameter: both independent tangent derivatives
/// vanish on the point face. Dividing by that factor and proving strict
/// positivity of the quotient admits a geometrically valid point singularity
/// without claiming anything about an analysis space.
pub fn certify_with_point_collapsed_face(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    face_axis: usize,
    upper: bool,
    budget: CertificateBudget,
) -> CollapsedSpatialCertificate {
    if let Err(reason) = validate_point_collapsed_input(degrees, controls, face_axis, upper) {
        return invalid_collapsed(reason);
    }
    if budget.max_leaves == 0 || budget.max_depth > 31 {
        return indeterminate_collapsed("invalid search budget", 0, 0);
    }

    match point_collapsed_quotient_has_zero_boundary_plane(degrees, controls, face_axis, upper) {
        Ok(true) => {
            return indeterminate_collapsed(
                "point-face quotient vanishes on a parameter boundary; higher-order or additional boundary singularity is unresolved",
                0,
                0,
            );
        }
        Ok(false) => {}
        Err(_) => {
            return indeterminate_collapsed(
                "exact point-face quotient boundary classification could not be completed",
                0,
                0,
            );
        }
    }

    let (numerator, weights) = homogeneous_jacobian(degrees, controls);
    let quotient = match numerator
        .divide_by_boundary_parameter(face_axis, upper)
        .and_then(|first| first.divide_by_boundary_parameter(face_axis, upper))
    {
        Ok(quotient) => quotient,
        Err(reason) => return invalid_collapsed(reason),
    };
    let certificate = certify_positive_numerator(quotient, weights, budget);
    point_face_certificate_from_quotient(certificate, face_axis, upper)
}

fn validate_point_collapsed_input(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    face_axis: usize,
    upper: bool,
) -> Result<(), &'static str> {
    let count = degrees
        .iter()
        .try_fold(1usize, |value, degree| value.checked_mul(degree + 1));
    if !supported_degree_family(degrees)
        || count != Some(controls.len())
        || controls.iter().any(|point| point[3] <= 0)
    {
        return Err("unsupported degree family, control count, or nonpositive weight");
    }
    if face_axis >= 3 || degrees[face_axis] == 0 {
        return Err("invalid point-collapsed face declaration");
    }
    let shape = degrees.map(|degree| degree + 1);
    let fixed = if upper { degrees[face_axis] } else { 0 };
    let mut image = Vec::new();
    for i in 0..shape[0] {
        for j in 0..shape[1] {
            for k in 0..shape[2] {
                let index = [i, j, k];
                if index[face_axis] == fixed {
                    let flat = (i * shape[1] + j) * shape[2] + k;
                    image.push(controls[flat].map(i128::from));
                }
            }
        }
    }
    let normalized = normalize_homogeneous_points(&image)
        .map_err(|_| "invalid projective control on point-collapsed face")?;
    if normalized.windows(2).any(|pair| pair[0] != pair[1]) {
        return Err("PointFaceNotCollapsedExactly");
    }
    Ok(())
}

fn point_face_certificate_from_quotient(
    certificate: SpatialCertificate,
    face_axis: usize,
    upper: bool,
) -> CollapsedSpatialCertificate {
    let unresolved_analysis = AnalysisAdmissibility::Unresolved {
        reason: "the singular field-space coefficients and integrals are not qualified",
    };
    match certificate.status {
        CertificateStatus::Valid => CollapsedSpatialCertificate {
            geometric_validity: CollapsedGeometryStatus::LocalOrientationValid,
            map_regularity: CollapsedMapRegularity::StrictAwayFromPointFace {
                face_axis,
                upper,
                vanishing_order: 2,
            },
            analysis_admissibility: unresolved_analysis,
            quotient_jacobian_lower_bound: certificate.determinant_lower_bound_mm3,
            leaves_used: certificate.leaves_used,
            max_depth_reached: certificate.max_depth_reached,
            reason: None,
        },
        CertificateStatus::Invalid => {
            let exact_zero_on_parameter_boundary =
                certificate.witness.as_ref().is_some_and(|witness| {
                    witness.determinant_upper_bound_mm3 == 0.0
                        && (0..3).any(|axis| {
                            let interval = witness.domain.axes[axis];
                            (interval.numerator == 0 && !witness.upper_corner[axis])
                                || (u64::from(interval.numerator) + 1 == (1_u64 << interval.depth)
                                    && witness.upper_corner[axis])
                        })
                });
            if exact_zero_on_parameter_boundary {
                indeterminate_collapsed(
                    "point-face quotient vanishes on a parameter boundary; higher-order or additional boundary singularity is unresolved",
                    certificate.leaves_used,
                    certificate.max_depth_reached,
                )
            } else {
                CollapsedSpatialCertificate {
                    geometric_validity: CollapsedGeometryStatus::Invalid,
                    map_regularity: CollapsedMapRegularity::Invalid,
                    analysis_admissibility: unresolved_analysis,
                    quotient_jacobian_lower_bound: None,
                    leaves_used: certificate.leaves_used,
                    max_depth_reached: certificate.max_depth_reached,
                    reason: certificate.reason,
                }
            }
        }
        CertificateStatus::Indeterminate => indeterminate_collapsed(
            certificate
                .reason
                .unwrap_or("point-face quotient certificate indeterminate"),
            certificate.leaves_used,
            certificate.max_depth_reached,
        ),
    }
}

fn validate_collapsed_input(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    collapsed: CollapsedFaceDeclaration,
) -> Result<(), &'static str> {
    let count = degrees
        .iter()
        .try_fold(1usize, |value, degree| value.checked_mul(degree + 1));
    if !supported_degree_family(degrees)
        || count != Some(controls.len())
        || controls.iter().any(|point| point[3] <= 0)
    {
        return Err("unsupported degree family, control count, or nonpositive weight");
    }
    if collapsed.face_axis >= 3
        || collapsed.collapse_axis >= 3
        || collapsed.face_axis == collapsed.collapse_axis
        || degrees[collapsed.face_axis] == 0
        || degrees[collapsed.collapse_axis] == 0
    {
        return Err("invalid collapsed-face declaration");
    }
    exactly_collapsed_on_face(degrees, controls, collapsed)
}

fn collapsed_certificate_from_quotient(
    certificate: SpatialCertificate,
    collapsed: CollapsedFaceDeclaration,
) -> CollapsedSpatialCertificate {
    let unresolved_analysis = AnalysisAdmissibility::Unresolved {
        reason: "the singular field-space coefficients and integrals are not qualified",
    };
    match certificate.status {
        CertificateStatus::Valid => CollapsedSpatialCertificate {
            geometric_validity: CollapsedGeometryStatus::LocalOrientationValid,
            map_regularity: CollapsedMapRegularity::StrictAwayFromFace {
                face_axis: collapsed.face_axis,
                upper: collapsed.upper,
                collapse_axis: collapsed.collapse_axis,
                vanishing_order: 1,
            },
            analysis_admissibility: unresolved_analysis,
            quotient_jacobian_lower_bound: certificate.determinant_lower_bound_mm3,
            leaves_used: certificate.leaves_used,
            max_depth_reached: certificate.max_depth_reached,
            reason: None,
        },
        CertificateStatus::Invalid => CollapsedSpatialCertificate {
            geometric_validity: CollapsedGeometryStatus::Invalid,
            map_regularity: CollapsedMapRegularity::Invalid,
            analysis_admissibility: unresolved_analysis,
            quotient_jacobian_lower_bound: None,
            leaves_used: certificate.leaves_used,
            max_depth_reached: certificate.max_depth_reached,
            reason: certificate.reason,
        },
        CertificateStatus::Indeterminate => indeterminate_collapsed(
            certificate
                .reason
                .unwrap_or("collapsed quotient certificate indeterminate"),
            certificate.leaves_used,
            certificate.max_depth_reached,
        ),
    }
}

fn invalid_collapsed(reason: &'static str) -> CollapsedSpatialCertificate {
    CollapsedSpatialCertificate {
        geometric_validity: CollapsedGeometryStatus::Invalid,
        map_regularity: CollapsedMapRegularity::Invalid,
        analysis_admissibility: AnalysisAdmissibility::Unresolved {
            reason: "the singular field-space coefficients and integrals are not qualified",
        },
        quotient_jacobian_lower_bound: None,
        leaves_used: 0,
        max_depth_reached: 0,
        reason: Some(reason),
    }
}

fn indeterminate_collapsed(
    reason: &'static str,
    leaves: usize,
    depth: u8,
) -> CollapsedSpatialCertificate {
    CollapsedSpatialCertificate {
        geometric_validity: CollapsedGeometryStatus::Indeterminate,
        map_regularity: CollapsedMapRegularity::Indeterminate,
        analysis_admissibility: AnalysisAdmissibility::Unresolved {
            reason: "the singular field-space coefficients and integrals are not qualified",
        },
        quotient_jacobian_lower_bound: None,
        leaves_used: leaves,
        max_depth_reached: depth,
        reason: Some(reason),
    }
}

fn supported_degree_family(degrees: [usize; 3]) -> bool {
    matches!(
        degrees,
        [1, 1, 1]
            | [2, 1, 1]
            | [2, 2, 1]
            | [1, 2, 1]
            | [1, 1, 2]
            | [1, 2, 2]
            | [2, 2, 2]
            | [3..=5, 1, 1]
            | [3, 1, 2]
            | [2, 1, 2]
            | [1, 3, 1]
            | [3, 2, 1]
            | [2, 3, 1]
            | [3, 3, 1]
    )
}

fn exactly_collapsed_on_face(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    collapsed: CollapsedFaceDeclaration,
) -> Result<(), &'static str> {
    let [_u, v, w] = degrees;
    let fixed = if collapsed.upper {
        degrees[collapsed.face_axis]
    } else {
        0
    };
    let Some(varying_axis) =
        (0..3).find(|axis| *axis != collapsed.face_axis && *axis != collapsed.collapse_axis)
    else {
        return Err("invalid collapsed-face declaration");
    };
    let collapse_degree = degrees[collapsed.collapse_axis];
    let varying_degree = degrees[varying_axis];
    let mut scales = vec![vec![BigInt::from(0); collapse_degree + 1]; varying_degree + 1];
    let mut face_curve = Vec::with_capacity(varying_degree + 1);
    for varying in 0..=varying_degree {
        let mut points = Vec::with_capacity(degrees[collapsed.collapse_axis] + 1);
        for along in 0..=degrees[collapsed.collapse_axis] {
            let mut index = [0; 3];
            index[collapsed.face_axis] = fixed;
            index[collapsed.collapse_axis] = along;
            index[varying_axis] = varying;
            let flat = (index[0] * (v + 1) + index[1]) * (w + 1) + index[2];
            points.push(controls[flat].map(i128::from));
        }
        let Ok(normalized) = normalize_homogeneous_points(&points) else {
            return Err("invalid homogeneous point on collapsed face");
        };
        if normalized.windows(2).any(|pair| pair[0] != pair[1]) {
            return Err("CollapsedRowNotExact");
        }
        face_curve.push(normalized[0]);
        for (along, normalized_point) in normalized.iter().enumerate() {
            let original = points[along];
            if normalized_point[3] <= 0 || original[3] % normalized_point[3] != 0 {
                return Err("invalid projective scale on collapsed face");
            }
            scales[varying][along] = BigInt::from(original[3] / normalized_point[3]);
        }
    }
    // Row-wise projective equality alone is insufficient: different positive
    // weight profiles along the collapsed parameter can change a rational
    // surface's cross-row blend. A common separable weight factor
    // lambda(j,k)=a(j)b(k) proves that it cancels from the face quotient.
    let base = &scales[0][0];
    let separable = (0..=varying_degree).all(|j| {
        (0..=collapse_degree).all(|k| &scales[j][k] * base == &scales[j][0] * &scales[0][k])
    });
    if !separable {
        return Err("CollapsedRowNotExact");
    }
    if face_curve.windows(2).all(|pair| pair[0] == pair[1]) {
        return Err("CollapsedFaceReducesToPoint");
    }
    Ok(())
}

fn homogeneous_jacobian(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> (TensorBernstein, TensorBernstein) {
    let components: [TensorBernstein; 4] = std::array::from_fn(|c| TensorBernstein {
        degrees,
        values: controls
            .iter()
            .map(|point| Interval::from_i64_scaled(point[c]))
            .collect(),
    });
    let derivatives: [[TensorBernstein; 3]; 4] = std::array::from_fn(|component| {
        std::array::from_fn(|axis| components[component].derivative(axis))
    });
    // Matrix rows are homogeneous components (X,Y,Z,W), columns are
    // (H_u,H_v,H_w,H), whose determinant equals W^4 det(DX).
    let matrix: [[TensorBernstein; 4]; 4] = std::array::from_fn(|row| {
        [
            derivatives[row][0].clone(),
            derivatives[row][1].clone(),
            derivatives[row][2].clone(),
            components[row].clone(),
        ]
    });
    let [_, _, _, w] = components;
    (determinant(&matrix), w)
}

/// Certify strict positive determinant everywhere except a named v/w edge,
/// where the determinant vanishes identically. All cap controls and the first
/// adjacent wall row must lie in one physical coordinate plane. Their exact
/// homogeneous equalities establish the zero polynomial on the edge.
/// All other numerator coefficients must have strictly positive lower bounds.
pub fn certify_cap_contact(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    wall_upper: bool,
    cap_upper: bool,
    physical_axis: usize,
) -> Result<(), &'static str> {
    let [p, q, r] = degrees;
    if !matches!(degrees, [2, 1, 2] | [3, 1, 2])
        || physical_axis >= 3
        || controls.len() != (p + 1) * (q + 1) * (r + 1)
        || controls.iter().any(|h| h[3] <= 0)
    {
        return Err("unsupported cap contact tensor");
    }
    let wall = if wall_upper { q } else { 0 };
    let cap = if cap_upper { r } else { 0 };
    let point = |i, j, k| controls[(i * (q + 1) + j) * (r + 1) + k];
    let base: [i64; 4] = point(0, wall, cap);
    let on_cap = |h: [i64; 4]| {
        i128::from(h[physical_axis]) * i128::from(base[3])
            == i128::from(base[physical_axis]) * i128::from(h[3])
    };
    for i in 0..=p {
        for j in 0..=q {
            if !on_cap(point(i, j, cap)) {
                return Err("nonplanar contact cap");
            }
        }
        if !on_cap(point(i, wall, 1)) {
            return Err("wall is not tangent to cap");
        }
    }
    let (num, _) = homogeneous_jacobian(degrees, controls);
    let [nu, nv, nw] = num.degrees;
    for i in 0..=nu {
        for j in 0..=nv {
            for k in 0..=nw {
                let b = num.get([i, j, k]);
                let zero =
                    j == (if wall_upper { nv } else { 0 }) && k == (if cap_upper { nw } else { 0 });
                if !b.finite() || (zero && (b.lo > 0.0 || b.hi < 0.0)) || (!zero && b.lo <= 0.0) {
                    return Err("indeterminate contact-rail Bernstein coefficient");
                }
            }
        }
    }
    Ok(())
}

/// Prove positivity on the closed cell except for the returned tensor rails.
/// Exceptions are either exactly collapsed boundary rails or rails whose
/// boundary row and adjacent rows are exactly coplanar.
pub(crate) fn certify_boundary_rails(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Result<Vec<[(usize, bool); 2]>, &'static str> {
    let rails = find_boundary_rails(degrees, controls, false)?;
    if rails.is_empty() {
        return (certify_spatial(degrees, controls, CertificateBudget::default()).status
            == CertificateStatus::Valid)
            .then_some(rails)
            .ok_or("strict sleeve certificate failed");
    }
    let (numerator, _) = homogeneous_jacobian(degrees, controls);
    for i in 0..=numerator.degrees[0] {
        for j in 0..=numerator.degrees[1] {
            for k in 0..=numerator.degrees[2] {
                let index = [i, j, k];
                let on_rail = rails.iter().any(|rail| {
                    rail.iter().all(|&(axis, high)| {
                        index[axis] == if high { numerator.degrees[axis] } else { 0 }
                    })
                });
                let bound = numerator.get(index);
                if !bound.finite()
                    || (on_rail && (bound.lo > 0.0 || bound.hi < 0.0))
                    || (!on_rail && bound.lo <= 0.0)
                {
                    return Err("indeterminate sleeve contact-rail certificate");
                }
            }
        }
    }
    Ok(rails)
}

/// Find stationary planar boundary faces from the face row and its neighboring
/// control row. Their three physical tangent vectors lie in the named plane.
pub(crate) fn stationary_cap_faces(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Vec<(usize, bool, usize)> {
    let mut faces = Vec::new();
    for axis in 0..3 {
        for upper in [false, true] {
            let end = if upper { degrees[axis] } else { 0 };
            let first = if upper {
                controls[controls.len() - 1]
            } else {
                controls[0]
            };
            for physical in 0..3 {
                let planar = controls.iter().enumerate().all(|(slot, h)| {
                    let i = [
                        slot / ((degrees[1] + 1) * (degrees[2] + 1)),
                        slot / (degrees[2] + 1) % (degrees[1] + 1),
                        slot % (degrees[2] + 1),
                    ];
                    i[axis].abs_diff(end) > 1
                        || i128::from(h[physical]) * i128::from(first[3])
                            == i128::from(first[physical]) * i128::from(h[3])
                });
                if planar {
                    faces.push((axis, upper, physical));
                }
            }
        }
    }
    faces
}

/// Permit an inherited stationary parameter endpoint only after proving the
/// same planar contact on the parent and the new net. All coefficients off
/// those faces must have strictly positive outward-rounded lower bounds.
pub(crate) fn certify_inherited_stationary_faces(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    inherited: &[(usize, bool, usize)],
) -> Result<(), &'static str> {
    certify_inherited_stationary_faces_impl(degrees, controls, inherited, false)
}

/// As above, while allowing a separately constructed collapsed boundary rail.
/// The rail candidates are admitted only when its boundary row and the two
/// adjacent tensor rows are exactly coplanar in homogeneous coordinates.
pub(crate) fn certify_inherited_stationary_faces_with_boundary_rail(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    inherited: &[(usize, bool, usize)],
) -> Result<(), &'static str> {
    certify_inherited_stationary_faces_impl(degrees, controls, inherited, true)
}

fn certify_inherited_stationary_faces_impl(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    inherited: &[(usize, bool, usize)],
    allow_boundary_rails: bool,
) -> Result<(), &'static str> {
    // The existing plane may bend with the axial sweep. On an inherited
    // section end, certify that both the section-height coordinate and the
    // sweep coordinate depend only on the axial parameter, through first
    // order transversely. Then both transverse derivatives lie on one line.
    let mut caps = stationary_cap_faces(degrees, controls);
    for &(axis, upper, coord) in inherited {
        if axis == 2 || coord == 2 || caps.contains(&(axis, upper, coord)) {
            continue;
        }
        let end = if upper { degrees[axis] } else { 0 };
        let net = |a: usize, b: usize, k: usize| {
            controls[(a * (degrees[1] + 1) + b) * (degrees[2] + 1) + k]
        };
        let base = |k| {
            if axis == 0 {
                net(end, 0, k)
            } else {
                net(0, end, k)
            }
        };
        let separable = (0..=degrees[0]).all(|i| {
            (0..=degrees[1]).all(|j| {
                if [i, j][axis].abs_diff(end) > 1 {
                    return true;
                }
                let first = net(i, j, 0);
                (0..=degrees[2]).all(|k| {
                    let h = net(i, j, k);
                    [coord, 2, 3].iter().all(|&c| {
                        i128::from(h[c]) * i128::from(base(0)[3])
                            == i128::from(base(k)[c]) * i128::from(first[3])
                    })
                })
            })
        });
        if separable {
            caps.push((axis, upper, coord));
        }
    }
    if caps.is_empty() || caps.iter().any(|cap| !inherited.contains(cap)) {
        return Err("unexpected stationary boundary in cap sweep");
    }
    let rails = if allow_boundary_rails {
        find_boundary_rails(degrees, controls, true)?
    } else {
        Vec::new()
    };
    let (num, _) = homogeneous_jacobian(degrees, controls);
    for i in 0..=num.degrees[0] {
        for j in 0..=num.degrees[1] {
            for k in 0..=num.degrees[2] {
                let q = [i, j, k];
                let zero_face = caps
                    .iter()
                    .any(|&(axis, upper, _)| q[axis] == if upper { num.degrees[axis] } else { 0 });
                let zero_rail = rails.iter().any(|rail| {
                    rail.iter()
                        .all(|&(axis, high)| q[axis] == if high { num.degrees[axis] } else { 0 })
                });
                let zero = zero_face || zero_rail;
                let b = num.get(q);
                if !b.finite() || (zero && (b.lo > 0.0 || b.hi < 0.0)) || (!zero && b.lo <= 0.0) {
                    return Err("inherited cap Jacobian factor is indeterminate");
                }
            }
        }
    }
    Ok(())
}

fn find_boundary_rails(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    exact_collapsed_only: bool,
) -> Result<Vec<[(usize, bool); 2]>, &'static str> {
    if degrees.iter().any(|&p| !(1..=8).contains(&p))
        || controls.len() != degrees.iter().map(|p| p + 1).product::<usize>()
        || controls.iter().any(|h| h[3] <= 0)
    {
        return Err("unsupported boundary-rail certificate tensor");
    }
    let at = |i: [usize; 3]| controls[(i[0] * (degrees[1] + 1) + i[1]) * (degrees[2] + 1) + i[2]];
    let mut rails = Vec::new();
    for along in 0..3 {
        let a = (along + 1) % 3;
        let b = (along + 2) % 3;
        for ah in [false, true] {
            for bh in [false, true] {
                let mut base = [0; 3];
                base[a] = if ah { degrees[a] } else { 0 };
                base[b] = if bh { degrees[b] } else { 0 };
                let origin = at(base);
                let constant_point = (0..=degrees[along]).all(|k| {
                    let mut i = base;
                    i[along] = k;
                    let h = at(i);
                    i128::from(h[0]) * i128::from(origin[3])
                        == i128::from(origin[0]) * i128::from(h[3])
                        && i128::from(h[1]) * i128::from(origin[3])
                            == i128::from(origin[1]) * i128::from(h[3])
                        && i128::from(h[2]) * i128::from(origin[3])
                            == i128::from(origin[2]) * i128::from(h[3])
                });
                let coplanar = (0..3).any(|coord| {
                    (0..=degrees[along]).all(|k| {
                        [None, Some((a, ah)), Some((b, bh))].iter().all(|step| {
                            let mut i = base;
                            i[along] = k;
                            if let Some((axis, high)) = *step {
                                i[axis] = if high { degrees[axis] - 1 } else { 1 };
                            }
                            let h = at(i);
                            i128::from(h[coord]) * i128::from(origin[3])
                                == i128::from(origin[coord]) * i128::from(h[3])
                        })
                    })
                });
                if constant_point || (!exact_collapsed_only && coplanar) {
                    rails.push([(a, ah), (b, bh)]);
                }
            }
        }
    }
    Ok(rails)
}

fn determinant(matrix: &[[TensorBernstein; 4]; 4]) -> TensorBernstein {
    let mut permutations = Vec::with_capacity(24);
    permute([0, 1, 2, 3], 0, &mut permutations);
    let base_degrees = matrix[0][3].degrees;
    let target: [usize; 3] = std::array::from_fn(|a| 4 * base_degrees[a] - 1);
    let mut result = TensorBernstein {
        degrees: target,
        values: vec![Interval::exact(0.0); (target[0] + 1) * (target[1] + 1) * (target[2] + 1)],
    };
    for permutation in permutations {
        let mut term = matrix[permutation[0]][0].clone();
        for col in 1..4 {
            term = term.product(&matrix[permutation[col]][col]);
        }
        let inversions = (0..4)
            .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
            .filter(|(i, j)| permutation[*i] > permutation[*j])
            .count();
        result = result.add(&if inversions % 2 == 0 {
            term
        } else {
            term.negate()
        });
    }
    result
}

fn permute(values: [usize; 4], depth: usize, out: &mut Vec<[usize; 4]>) {
    if depth == 4 {
        out.push(values);
        return;
    }
    for i in depth..4 {
        let mut next = values;
        next.swap(depth, i);
        permute(next, depth + 1, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn affine_controls(scale: i64) -> Vec<[i64; 4]> {
        (0..8)
            .map(|i| {
                [
                    ((i as i64 >> 2) & 1) * scale,
                    2 * ((i as i64 >> 1) & 1) * scale,
                    3 * (i as i64 & 1) * scale,
                    scale,
                ]
            })
            .collect()
    }

    fn affine_controls_degree(degrees: [usize; 3]) -> Vec<[i64; 4]> {
        let mut controls = Vec::new();
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    controls.push([
                        6 * (i as i64) / degrees[0] as i64,
                        6 * (j as i64) / degrees[1] as i64,
                        6 * (k as i64) / degrees[2] as i64,
                        6,
                    ]);
                }
            }
        }
        controls
    }

    fn near_singular_map(off_diagonal: i64) -> Vec<[i64; 4]> {
        let scale = 16_384_i64;
        let diagonal = [-5_120_i64, 11_264_i64];
        (0..8)
            .map(|i| {
                let u = ((i >> 2) & 1) as usize;
                let v = ((i >> 1) & 1) as i64;
                let w = (i & 1) as i64;
                [
                    (u as i64) * scale,
                    diagonal[u] * v + 16 * w,
                    off_diagonal * v + diagonal[u] * w,
                    scale,
                ]
            })
            .collect()
    }

    fn collapsed_linear_controls() -> Vec<[i64; 4]> {
        (0..8)
            .map(|slot| {
                let i = slot / 4;
                let j = slot / 2 % 2;
                let k = slot % 2;
                [i * (1 - j), i * j, k, 1]
            })
            .collect()
    }

    fn upper_collapsed_linear_controls() -> Vec<[i64; 4]> {
        (0..8)
            .map(|slot| {
                let i = slot / 4;
                let j = slot / 2 % 2;
                let k = slot % 2;
                [(1 - i) * j, (1 - i) * (1 - j), k, 1]
            })
            .collect()
    }

    fn collapsed_map_with_needing_subdivision_quotient() -> Vec<[i64; 4]> {
        let g = [0_i64, 10_001, 2, 10_003];
        let mut controls = Vec::new();
        for i in 0..=1 {
            for j in 0..=3 {
                for k in 0..=1 {
                    controls.push([30_000 * i, i * g[j], 30_000 * k, 30_000]);
                }
            }
        }
        controls
    }

    fn contains_dyadic(interval: DyadicInterval, point_num: u32, point_depth: u8) -> bool {
        let common = interval.depth.max(point_depth);
        let lo = (interval.numerator as u64) << (common - interval.depth);
        let hi = ((interval.numerator as u64) + 1) << (common - interval.depth);
        let point = (point_num as u64) << (common - point_depth);
        point >= lo && point <= hi
    }

    fn point_collapsed_cone_controls(
        reverse_z: bool,
        radial_power_two: bool,
    ) -> (Vec<[i64; 4]>, [usize; 3]) {
        if radial_power_two {
            let controls = (0..=2)
                .flat_map(|i| {
                    (0..=1).flat_map(move |j| {
                        (0..=1).map(move |k| {
                            let radial = i64::from(i == 2);
                            [
                                radial,
                                radial * j,
                                radial * k * if reverse_z { -1 } else { 1 },
                                1,
                            ]
                        })
                    })
                })
                .collect();
            (controls, [2, 1, 1])
        } else {
            let controls = (0..=1)
                .flat_map(|i| {
                    (0..=1).flat_map(move |j| {
                        (0..=1).map(move |k| [i, i * j, i * k * if reverse_z { -1 } else { 1 }, 1])
                    })
                })
                .collect();
            (controls, [1, 1, 1])
        }
    }

    #[test]
    fn point_face_cone_has_a_positive_second_order_quotient() {
        let (controls, degrees) = point_collapsed_cone_controls(false, false);
        let certificate = certify_with_point_collapsed_face(
            degrees,
            &controls,
            0,
            false,
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::StrictAwayFromPointFace {
                face_axis: 0,
                upper: false,
                vanishing_order: 2,
            }
        );
    }

    #[test]
    fn upper_point_face_uses_the_one_minus_parameter_factor_twice() {
        let controls = (0..=1_i64)
            .flat_map(|i| {
                (0..=1_i64).flat_map(move |j| {
                    (0..=1_i64).map(move |k| {
                        let radial = 1 - i;
                        [radial, radial * j, -radial * k, 1]
                    })
                })
            })
            .collect::<Vec<_>>();
        let certificate = certify_with_point_collapsed_face(
            [1, 1, 1],
            &controls,
            0,
            true,
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::StrictAwayFromPointFace {
                face_axis: 0,
                upper: true,
                vanishing_order: 2,
            }
        );
    }

    #[test]
    fn higher_order_point_collapse_is_unresolved_not_rejected_as_invalid() {
        // F(u,v,w)=(u^2,u^2 v,u^2 w) is injective for u>0 and has a
        // higher-order boundary singularity at its unique apex.
        let (controls, degrees) = point_collapsed_cone_controls(false, true);
        let certificate = certify_with_point_collapsed_face(
            degrees,
            &controls,
            0,
            false,
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Indeterminate
        );
        assert_eq!(
            certificate.reason,
            Some("point-face quotient vanishes on a parameter boundary; higher-order or additional boundary singularity is unresolved")
        );
        assert_eq!(certificate.leaves_used, 0);
        assert_eq!(certificate.max_depth_reached, 0);
    }

    #[test]
    fn reversed_point_face_cone_is_still_geometrically_invalid() {
        let (controls, degrees) = point_collapsed_cone_controls(true, false);
        let certificate = certify_with_point_collapsed_face(
            degrees,
            &controls,
            0,
            false,
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Invalid
        );
    }

    #[test]
    fn affine_and_projective_scale() {
        let a = certify_spatial([1, 1, 1], &affine_controls(1), CertificateBudget::default());
        let b = certify_spatial([1, 1, 1], &affine_controls(7), CertificateBudget::default());
        assert_eq!(a.status, CertificateStatus::Valid);
        assert_eq!(b.status, CertificateStatus::Valid);
        let alo = a.determinant_lower_bound_mm3.unwrap();
        let blo = b.determinant_lower_bound_mm3.unwrap();
        assert!(alo > 0.0 && alo <= 6.0);
        assert!(blo > 0.0 && blo <= 6.0);
        assert!((alo - blo).abs() < 1e-10);
        assert_eq!(a.leaves_used, 1);
    }

    #[test]
    fn collapsed_face_with_positive_first_order_quotient_is_certified() {
        let certificate = certify_with_collapsed_face(
            [1, 1, 1],
            &collapsed_linear_controls(),
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::StrictAwayFromFace {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
                vanishing_order: 1,
            }
        );
        assert!(certificate.quotient_jacobian_lower_bound.unwrap() > 0.0);
        assert!(matches!(
            certificate.analysis_admissibility,
            AnalysisAdmissibility::Unresolved { .. }
        ));
    }

    #[test]
    fn upper_collapsed_face_uses_one_minus_parameter_factor() {
        let certificate = certify_with_collapsed_face(
            [1, 1, 1],
            &upper_collapsed_linear_controls(),
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: true,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::StrictAwayFromFace {
                face_axis: 0,
                upper: true,
                collapse_axis: 1,
                vanishing_order: 1,
            }
        );
    }

    #[test]
    fn one_quantum_face_miss_is_rejected_by_exact_projective_test() {
        let mut controls = collapsed_linear_controls();
        controls[3][1] = 1;
        let certificate = certify_with_collapsed_face(
            [1, 1, 1],
            &controls,
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Invalid
        );
        assert_eq!(certificate.reason, Some("CollapsedRowNotExact"));
    }

    #[test]
    fn nonseparable_homogeneous_weight_rows_are_not_admitted_as_collapsed() {
        let mut controls = collapsed_linear_controls();
        // Preserve the Euclidean control point, but make the weight factor on
        // one corner of the collapsed face nonseparable in its two tangents.
        let slot = (0 * 2 + 1) * 2 + 1;
        controls[slot] = controls[slot].map(|value| value * 2);
        let certificate = certify_with_collapsed_face(
            [1, 1, 1],
            &controls,
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Invalid
        );
        assert_eq!(certificate.reason, Some("CollapsedRowNotExact"));
    }

    #[test]
    fn second_order_collapse_fails_strict_first_order_quotient() {
        let mut controls = Vec::new();
        for i in 0..=2 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push([
                        i64::from(i == 2 && j == 0),
                        i64::from(i == 2 && j == 1),
                        k as i64,
                        1,
                    ]);
                }
            }
        }
        let certificate = certify_with_collapsed_face(
            [2, 1, 1],
            &controls,
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Indeterminate
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::Indeterminate
        );
    }

    #[test]
    fn positive_quotient_requiring_subdivision_reports_budget_indeterminate() {
        let certificate = certify_with_collapsed_face(
            [1, 3, 1],
            &collapsed_map_with_needing_subdivision_quotient(),
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget {
                max_leaves: 1,
                max_depth: 0,
            },
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::Indeterminate
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::Indeterminate
        );
        assert_eq!(
            certificate.reason,
            Some("depth budget exhausted before positivity was proved")
        );
    }

    #[test]
    fn detects_negative_well_missed_by_quarter_grid_and_localizes_it() {
        let controls = near_singular_map(16);
        let epsilon = 1.0 / 1024.0;
        for numerator in 0..=4 {
            let u = numerator as f64 / 4.0;
            let d = u - 5.0 / 16.0;
            assert!(d * d - epsilon * epsilon > 0.0);
        }
        let cert = certify_spatial(
            [1, 1, 1],
            &controls,
            CertificateBudget {
                max_leaves: 1024,
                max_depth: 16,
            },
        );
        assert_eq!(cert.status, CertificateStatus::Invalid, "{cert:?}");
        let witness = cert.witness.unwrap();
        assert!(witness.determinant_upper_bound_mm3 <= 0.0);
        assert!(
            contains_dyadic(witness.domain.axes[0], 5, 4),
            "{:?}",
            witness.domain.axes[0]
        );
        assert_eq!(
            witness.domain.axes[0],
            DyadicInterval {
                numerator: 4,
                depth: 4
            }
        );
        assert_eq!(
            witness.domain.axes[1],
            DyadicInterval {
                numerator: 0,
                depth: 0
            }
        );
        assert_eq!(
            witness.domain.axes[2],
            DyadicInterval {
                numerator: 0,
                depth: 0
            }
        );
        assert_eq!(witness.upper_corner, [true, false, false]);
        assert!(cert.leaves_used <= 1024 && cert.max_depth_reached <= 16);
    }

    #[test]
    fn certifies_strictly_positive_narrow_minimum_with_bounded_subdivision() {
        let cert = certify_spatial(
            [1, 1, 1],
            &near_singular_map(-16),
            CertificateBudget {
                max_leaves: 4096,
                max_depth: 20,
            },
        );
        assert_eq!(cert.status, CertificateStatus::Valid, "{cert:?}");
        let lower = cert.determinant_lower_bound_mm3.unwrap();
        let exact_min = (1.0_f64 / 1024.0).powi(2);
        assert!(lower > 0.0 && lower <= exact_min);
        assert_eq!(cert.leaves_used, 5);
        assert_eq!(cert.max_depth_reached, 4);
    }

    #[test]
    fn singularity_and_exhaustion_are_indeterminate() {
        let singular = near_singular_map(0);
        let result = certify_spatial(
            [1, 1, 1],
            &singular,
            CertificateBudget {
                max_leaves: 64,
                max_depth: 8,
            },
        );
        assert_eq!(
            result.status,
            CertificateStatus::Indeterminate,
            "{result:?}"
        );
        let limited = certify_spatial(
            [1, 1, 1],
            &near_singular_map(-16),
            CertificateBudget {
                max_leaves: 2,
                max_depth: 1,
            },
        );
        assert_eq!(limited.status, CertificateStatus::Indeterminate);
        assert!(limited.leaves_used <= 2);
        assert!(limited.determinant_lower_bound_mm3.is_none());
    }

    #[test]
    fn certifies_a_single_contact_rail_and_rejects_a_reversed_map() {
        // F(u,v,w)=(u,v,w²+vw) has determinant 2w+v.
        let mut poles = Vec::new();
        for i in 0..=2 {
            for j in 0..=1 {
                for z in [0, j, 2 + 2 * j] {
                    poles.push([i, 2 * j, z, 2]);
                }
            }
        }
        assert_eq!(
            certify_boundary_rails([2, 1, 2], &poles).unwrap(),
            vec![[(1, false), (2, false)]]
        );
        assert!(certify_cap_contact([2, 1, 2], &poles, false, false, 2).is_ok());
        assert!(certify_cap_contact([2, 1, 2], &poles, true, false, 2).is_err());
        for h in &mut poles {
            h[0] = -h[0];
        }
        assert!(certify_boundary_rails([2, 1, 2], &poles).is_err());
        assert!(certify_cap_contact([2, 1, 2], &poles, false, false, 2).is_err());
    }

    #[test]
    fn rejects_invalid_degrees_counts_and_weights() {
        assert_eq!(
            certify_spatial([1, 2, 1], &vec![[0; 4]; 12], CertificateBudget::default()).status,
            CertificateStatus::Invalid
        );
        let mut controls = affine_controls(1);
        controls.pop();
        assert_eq!(
            certify_spatial([1, 1, 1], &controls, CertificateBudget::default()).status,
            CertificateStatus::Invalid
        );
        let mut controls = affine_controls(1);
        controls[0][3] = 0;
        assert_eq!(
            certify_spatial([1, 1, 1], &controls, CertificateBudget::default()).status,
            CertificateStatus::Invalid
        );
    }

    #[test]
    fn certifies_identity_on_supported_degree_families() {
        for degrees in [
            [1, 1, 1],
            [2, 1, 1],
            [2, 2, 1],
            [1, 2, 1],
            [1, 1, 2],
            [1, 2, 2],
            [2, 2, 2],
            [3, 1, 1],
            [1, 3, 1],
        ] {
            let controls = affine_controls_degree(degrees);
            let cert = certify_spatial(degrees, &controls, CertificateBudget::default());
            assert_eq!(
                cert.status,
                CertificateStatus::Valid,
                "{degrees:?}: {cert:?}"
            );
            let lower = cert.determinant_lower_bound_mm3.unwrap();
            assert!(lower > 0.0 && lower <= 1.0);
        }
    }

    #[test]
    fn certifies_shear_depending_on_the_third_parameter() {
        let controls = (0..8)
            .map(|i| {
                let u = ((i >> 2) & 1) as i64;
                let v = ((i >> 1) & 1) as i64;
                let w = (i & 1) as i64;
                [4 * u + 2 * w, 4 * v + w, 4 * w, 4]
            })
            .collect::<Vec<_>>();
        let cert = certify_spatial([1, 1, 1], &controls, CertificateBudget::default());
        assert_eq!(cert.status, CertificateStatus::Valid, "{cert:?}");
        let lower = cert.determinant_lower_bound_mm3.unwrap();
        assert!(lower > 0.0 && lower <= 1.0);
        assert_eq!(cert.leaves_used, 1);
    }

    #[test]
    fn certifies_supported_e6_extruded_bracket_blocks() {
        let blocks = crate::bracket::bracket_blocks().unwrap();
        assert_eq!(blocks.len(), 36);
        for block in blocks {
            let cert =
                certify_spatial(block.degrees, &block.controls, CertificateBudget::default());
            assert_eq!(
                cert.status,
                CertificateStatus::Valid,
                "{}: {cert:?}",
                block.id
            );
            assert!(cert.determinant_lower_bound_mm3.unwrap() > 0.0);
        }
    }
}
