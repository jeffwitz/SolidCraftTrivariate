//! Exact parent-side incidence independent of stored NURBS knot partitions.
//!
//! An interface supplies an affine, separable parameter correspondence. Both
//! traces are compared on temporary common-refinement views; parent controls,
//! knots and identities are never modified. Trace equality does not prove
//! volume injectivity, material coverage or opposition of the two interiors.

use std::{cell::OnceCell, collections::BTreeMap};

use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};

use crate::{
    constraint_system::Ratio,
    exact::vector::Coefficient,
    exact::{
        bezier, projective::rational_tensor_equal, spline::SplineError, spline_tensor::map_axis,
    },
    incidence::Orientation,
    nurbs_volume::{BezierCellView, TensorParent},
};

pub const DEFAULT_INTERFACE_CELL_BUDGET: usize = 4_096;

/// A rectangular region of one complete parent side. The two increasing
/// intervals use the parent's original parameters, in ascending tangent-axis
/// order. Design lineage and treatment ownership are attached by the body.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoundaryRegion {
    pub parent_id: String,
    pub axis: usize,
    pub upper: bool,
    pub domain: [[Ratio; 2]; 2],
}

/// `orientation` transforms the second region into the first one's local
/// coordinates: transpose if `swap`, then reverse the requested output axes.
/// Interval restrictions and affine scale are supplied by the two regions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VolumeInterface {
    pub first: BoundaryRegion,
    pub second: BoundaryRegion,
    pub orientation: Orientation,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CommonKnot {
    /// Parameter in the first region's normalized comparison domain `[0,1]`.
    pub parameter: Ratio,
    pub multiplicity: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InterfaceCertificate {
    pub comparison_degree: [usize; 2],
    /// Union after temporary degree elevation, with maximum multiplicities.
    /// Exact Bezier extraction may further raise these temporary multiplicities.
    pub common_knots: [Vec<CommonKnot>; 2],
    pub compared_cells: usize,
    pub method: &'static str,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InterfaceError {
    InvalidParent {
        parent_id: String,
        reason: String,
    },
    ParentIdentityMismatch,
    InvalidAxis,
    EmptyOrReversedRegion,
    RegionOutsideParent,
    Extraction(String),
    Comparison(String),
    MissingOrAmbiguousCoverage,
    ArithmeticOverflow,
    BudgetExceeded {
        required_cells: usize,
        budget: usize,
    },
    TraceMismatch {
        domain: [[Ratio; 2]; 2],
    },
}

type Result<T> = std::result::Result<T, InterfaceError>;

fn q(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn ratio(value: &Q) -> Result<Ratio> {
    Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or(InterfaceError::ArithmeticOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(InterfaceError::ArithmeticOverflow)?,
    )
    .map_err(|_| InterfaceError::ArithmeticOverflow)
}

pub fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

pub fn source_tangent(orientation: Orientation, output: usize) -> usize {
    if orientation.swap {
        1 - output
    } else {
        output
    }
}

pub fn reversed(orientation: Orientation, output: usize) -> bool {
    if output == 0 {
        orientation.flip_first
    } else {
        orientation.flip_second
    }
}

pub(crate) const IDENTITY: Orientation = Orientation {
    swap: false,
    flip_first: false,
    flip_second: false,
};

impl BoundaryRegion {
    pub fn whole<C: Coefficient>(
        parent: &TensorParent<C>,
        axis: usize,
        upper: bool,
    ) -> Result<Self> {
        Self::on_parent(&Traces::new(parent)?, axis, upper)
    }

    pub(crate) fn on_parent<C: Coefficient>(
        traces: &Traces<'_, C>,
        axis: usize,
        upper: bool,
    ) -> Result<Self> {
        let parent = traces.parent;
        if axis >= 3 {
            return Err(InterfaceError::InvalidAxis);
        }
        Ok(Self {
            parent_id: parent.id.clone(),
            axis,
            upper,
            domain: tangent_axes(axis).map(|a| {
                [
                    parent.knots[a][parent.degrees[a]],
                    parent.knots[a][parent.shape[a]],
                ]
            }),
        })
    }

    pub fn validate<C: Coefficient>(&self, parent: &TensorParent<C>) -> Result<()> {
        self.validate_on(&Traces::new(parent)?)
    }

    pub(crate) fn validate_on<C: Coefficient>(&self, traces: &Traces<'_, C>) -> Result<()> {
        let parent = traces.parent;
        if self.parent_id != parent.id {
            return Err(InterfaceError::ParentIdentityMismatch);
        }
        if self.axis >= 3 {
            return Err(InterfaceError::InvalidAxis);
        }
        for (domain, axis) in self.domain.iter().zip(tangent_axes(self.axis)) {
            let [lo, hi] = *domain;
            if !lo.cmp_value(&hi).is_lt() {
                return Err(InterfaceError::EmptyOrReversedRegion);
            }
            if lo
                .cmp_value(&parent.knots[axis][parent.degrees[axis]])
                .is_lt()
                || hi
                    .cmp_value(&parent.knots[axis][parent.shape[axis]])
                    .is_gt()
            {
                return Err(InterfaceError::RegionOutsideParent);
            }
        }
        Ok(())
    }
}

fn validate_parent<C: Coefficient>(parent: &TensorParent<C>) -> Result<()> {
    parent
        .validate()
        .map_err(|error| InterfaceError::InvalidParent {
            parent_id: parent.id.clone(),
            reason: format!("{error:?}"),
        })
}

pub(crate) fn normalized(value: &Q, interval: &[Ratio; 2], reverse: bool) -> Q {
    if !reverse && interval == &[Ratio::zero(), Ratio::one()] {
        return value.clone();
    }
    let [lo, hi] = interval.map(q);
    let parameter = (value - &lo) / (hi - lo);
    if reverse {
        Q::one() - parameter
    } else {
        parameter
    }
}

fn common_knots<C: Coefficient>(
    first: &TensorParent<C>,
    second: &TensorParent<C>,
    interface: &VolumeInterface,
    degree: [usize; 2],
) -> [BTreeMap<Q, usize>; 2] {
    let mut common = std::array::from_fn(|axis| {
        BTreeMap::from([(Q::zero(), degree[axis] + 1), (Q::one(), degree[axis] + 1)])
    });
    for (parent, region, orientation) in [
        (first, &interface.first, IDENTITY),
        (second, &interface.second, interface.orientation),
    ] {
        let tangents = tangent_axes(region.axis);
        for output in 0..2 {
            let source = source_tangent(orientation, output);
            let axis = tangents[source];
            let mut multiplicities = BTreeMap::new();
            for value in &parent.knots[axis] {
                let local = normalized(
                    &q(*value),
                    &region.domain[source],
                    reversed(orientation, output),
                );
                if local > Q::zero() && local < Q::one() {
                    *multiplicities.entry(local).or_insert(0) += 1;
                }
            }
            for (value, multiplicity) in multiplicities {
                let required = multiplicity + degree[output] - parent.degrees[axis];
                common[output]
                    .entry(value)
                    .and_modify(|m| *m = (*m).max(required))
                    .or_insert(required);
            }
        }
    }
    common
}

struct FacePiece {
    degree: [usize; 2],
    domain: [[Q; 2]; 2],
    controls: Vec<[Q; 4]>,
}

/// One immutable parent, one validation. No cache key can outlive the
/// borrow, and even a periodic interface can reuse its own extraction.
pub(crate) struct Traces<'a, C> {
    parent: &'a TensorParent<C>,
    cells: OnceCell<Result<Vec<BezierCellView<C>>>>,
}
impl<'a, C: Coefficient> Traces<'a, C> {
    pub(crate) fn new(parent: &'a TensorParent<C>) -> Result<Self> {
        validate_parent(parent)?;
        Ok(Self {
            parent,
            cells: OnceCell::new(),
        })
    }
    fn cells(&self) -> Result<&[BezierCellView<C>]> {
        self.cells
            .get_or_init(|| {
                self.parent
                    .extract_bezier()
                    .map_err(|e| InterfaceError::Extraction(format!("{e:?}")))
            })
            .as_deref()
            .map_err(Clone::clone)
    }
}

fn face_pieces<C: Coefficient>(
    traces: &Traces<'_, C>,
    region: &BoundaryRegion,
    orientation: Orientation,
) -> Result<Vec<FacePiece>> {
    let parent = traces.parent;
    let tangents = tangent_axes(region.axis);
    let end = if region.upper {
        parent.shape[region.axis]
    } else {
        parent.degrees[region.axis]
    };
    let boundary = parent.knots[region.axis][end];
    let views = traces.cells()?;
    let mut pieces = Vec::new();
    for view in views {
        if view.domain[region.axis][usize::from(region.upper)] != boundary {
            continue;
        }
        // Clip high-multiplicity faces in parent coordinates first.
        // An empty open intersection cannot contribute an interface cell.
        if tangents.iter().zip(region.domain).any(|(&k, [lo, hi])| {
            let [a, b] = view.domain[k];
            b.cmp_value(&lo).is_le() || a.cmp_value(&hi).is_ge()
        }) {
            continue;
        }
        let degree =
            std::array::from_fn(|a| view.block.degrees[tangents[source_tangent(orientation, a)]]);
        let domain: [[Q; 2]; 2] = std::array::from_fn(|a| {
            let source = source_tangent(orientation, a);
            let reverse = reversed(orientation, a);
            let mut interval = view.domain[tangents[source]]
                .map(|v| normalized(&q(v), &region.domain[source], reverse));
            if reverse {
                interval.swap(0, 1);
            }
            interval
        });
        let mut controls = Vec::new();
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                let mut at = [0; 3];
                at[region.axis] = if region.upper {
                    view.block.degrees[region.axis]
                } else {
                    0
                };
                for (a, value) in [i, j].into_iter().enumerate() {
                    at[tangents[source_tangent(orientation, a)]] = if reversed(orientation, a) {
                        degree[a] - value
                    } else {
                        value
                    };
                }
                let index = (at[0] * (view.block.degrees[1] + 1) + at[1])
                    * (view.block.degrees[2] + 1)
                    + at[2];
                controls.push(
                    view.block.controls[index]
                        .clone()
                        .map(|v| Q::from_integer(v.into())),
                );
            }
        }
        pieces.push(FacePiece {
            degree,
            domain,
            controls,
        });
    }
    Ok(pieces)
}

// The common grid contains every interior cut. Assign entire grid cells,
// never their centres; the first/last interval may clip a source span.
fn coverage<'a>(
    pieces: &'a [FacePiece],
    grid: &[Vec<Q>; 2],
    count: usize,
) -> Result<Vec<&'a FacePiece>> {
    let mut index = vec![None; count];
    let width = grid[1].len() - 1;
    for piece in pieces {
        let cells = |i: usize| {
            let [lo, hi] = &piece.domain[i];
            grid[i].partition_point(|x| x < lo)
                ..grid[i].partition_point(|x| x <= hi).saturating_sub(1)
        };
        let cols = cells(1);
        for i in cells(0) {
            for j in cols.clone() {
                if index[i * width + j].replace(piece).is_some() {
                    return Err(InterfaceError::MissingOrAmbiguousCoverage);
                }
            }
        }
    }
    index
        .into_iter()
        .map(|p| p.ok_or(InterfaceError::MissingOrAmbiguousCoverage))
        .collect()
}

fn restricted_controls(
    piece: &FacePiece,
    domain: &[[Q; 2]; 2],
    degree: [usize; 2],
) -> Result<Vec<[Q; 4]>> {
    if piece.degree == degree && &piece.domain == domain {
        return Ok(piece.controls.clone());
    }
    let mut shape = [piece.degree[0] + 1, piece.degree[1] + 1, 1];
    let mut controls = piece.controls.clone();
    for axis in 0..2 {
        if domain[axis] == piece.domain[axis] && degree[axis] == piece.degree[axis] {
            continue;
        }
        let width = &piece.domain[axis][1] - &piece.domain[axis][0];
        let [lo, hi] =
            std::array::from_fn(|end| (&domain[axis][end] - &piece.domain[axis][0]) / &width);
        (shape, controls) = map_axis(shape, &controls, axis, |row| {
            let restricted =
                bezier::restrict(row, &lo, &hi).map_err(|_| SplineError::OutsideDomain)?;
            bezier::elevate(&restricted, degree[axis]).map_err(|_| SplineError::DegreeReduction)
        })
        .map_err(|e| InterfaceError::Comparison(format!("{e:?}")))?;
    }
    Ok(controls)
}

fn encoded_domain(domain: &[[Q; 2]; 2]) -> Result<[[Ratio; 2]; 2]> {
    Ok([
        [ratio(&domain[0][0])?, ratio(&domain[0][1])?],
        [ratio(&domain[1][0])?, ratio(&domain[1][1])?],
    ])
}

impl VolumeInterface {
    pub fn compare<C: Coefficient>(
        &self,
        first: &TensorParent<C>,
        second: &TensorParent<C>,
    ) -> Result<InterfaceCertificate> {
        self.compare_with_budget(first, second, DEFAULT_INTERFACE_CELL_BUDGET)
    }

    pub fn compare_with_budget<C: Coefficient>(
        &self,
        first: &TensorParent<C>,
        second: &TensorParent<C>,
        max_cells: usize,
    ) -> Result<InterfaceCertificate> {
        self.compare_traces(&Traces::new(first)?, &Traces::new(second)?, max_cells)
    }

    pub(crate) fn compare_traces<C: Coefficient>(
        &self,
        a: &Traces<'_, C>,
        b: &Traces<'_, C>,
        max_cells: usize,
    ) -> Result<InterfaceCertificate> {
        let (first, second) = (a.parent, b.parent);
        self.first.validate_on(a)?;
        self.second.validate_on(b)?;
        let first_axes = tangent_axes(self.first.axis);
        let second_axes = tangent_axes(self.second.axis);
        let degree = std::array::from_fn(|a| {
            first.degrees[first_axes[a]]
                .max(second.degrees[second_axes[source_tangent(self.orientation, a)]])
        });
        let common = common_knots(first, second, self, degree);
        let count = (common[0].len() - 1)
            .checked_mul(common[1].len() - 1)
            .ok_or(InterfaceError::ArithmeticOverflow)?;
        if count > max_cells {
            return Err(InterfaceError::BudgetExceeded {
                required_cells: count,
                budget: max_cells,
            });
        }
        let a = face_pieces(a, &self.first, IDENTITY)?;
        let b = face_pieces(b, &self.second, self.orientation)?;
        let grid: [Vec<_>; 2] = std::array::from_fn(|axis| common[axis].keys().cloned().collect());
        let first = coverage(&a, &grid, count)?;
        let second = coverage(&b, &grid, count)?;
        for (i, u) in grid[0].windows(2).enumerate() {
            for (j, v) in grid[1].windows(2).enumerate() {
                let k = i * (grid[1].len() - 1) + j;
                let domain = [[u[0].clone(), u[1].clone()], [v[0].clone(), v[1].clone()]];
                let left = restricted_controls(first[k], &domain, degree)?;
                let right = restricted_controls(second[k], &domain, degree)?;
                let degrees = [degree[0], degree[1], 0];
                if left != right
                    && !rational_tensor_equal(degrees, &left, degrees, &right)
                        .map_err(|e| InterfaceError::Comparison(e.into()))?
                {
                    return Err(InterfaceError::TraceMismatch {
                        domain: encoded_domain(&domain)?,
                    });
                }
            }
        }
        let encode = |axis: usize| {
            common[axis]
                .iter()
                .map(|(value, &multiplicity)| {
                    Ok(CommonKnot {
                        parameter: ratio(value)?,
                        multiplicity,
                    })
                })
                .collect::<Result<Vec<_>>>()
        };
        Ok(InterfaceCertificate {
            comparison_degree: degree,
            common_knots: [encode(0)?, encode(1)?],
            compared_cells: count,
            method: "exact homogeneous Bernstein coefficient cross-product identities on oriented affine restrictions of the common elevated knot partition; positive weight coefficients prove nonzero denominators",
        })
    }
}
