//! Authoritative rational tensor parents. Bezier cells are derived audit views.
//!
//! Operations are immutable and exact on the stored data. Structural validation
//! is not a geometric injectivity certificate or an analysis qualification.

use crate::exact::{
    bezier::Q,
    spline, spline_tensor as tensor,
    vector::{encode_controls, Coefficient},
};
use crate::{bracket::BezierBlock, constraint_system::Ratio};
use num_traits::{One, ToPrimitive, Zero};

pub use crate::exact::spline::SplineError as NurbsVolumeError;
type Result<T> = std::result::Result<T, NurbsVolumeError>;

pub type NurbsVolume = TensorParent<i64>;
pub type WideNurbsVolume = TensorParent<i128>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TensorParent<C> {
    pub id: String,
    pub degrees: [usize; 3],
    pub knots: [Vec<Ratio>; 3],
    pub shape: [usize; 3],
    /// Homogeneous (wx, wy, wz, w), w parameter index fastest, then v, then u.
    pub controls: Vec<[C; 4]>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BezierCellView<C = i64> {
    pub parent_id: String,
    /// Intervals in the original parent's parameter coordinates.
    pub domain: [[Ratio; 2]; 3],
    /// Derived identifier and local unit-cube controls, never a new parent.
    pub block: BezierBlock<C>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExactVolumeEvaluation {
    pub point: [Q; 3],
    /// Global parent-parameter derivatives, one vector per parameter axis.
    pub derivatives: [[Q; 3]; 3],
}

pub(crate) fn rational(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

pub(crate) fn stored_ratio(value: Q) -> Result<Ratio> {
    Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or(NurbsVolumeError::CoefficientOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(NurbsVolumeError::CoefficientOverflow)?,
    )
    .map_err(|_| NurbsVolumeError::CoefficientOverflow)
}

struct ExactNet {
    degrees: [usize; 3],
    knots: [Vec<Q>; 3],
    shape: [usize; 3],
    controls: Vec<[Q; 4]>,
}

impl ExactNet {
    fn new<C: Coefficient>(parent: &TensorParent<C>) -> Self {
        Self {
            degrees: parent.degrees,
            knots: parent
                .knots
                .clone()
                .map(|k| k.into_iter().map(rational).collect()),
            shape: parent.shape,
            controls: parent
                .controls
                .iter()
                .map(|h| std::array::from_fn(|i| Q::from_integer(h[i].clone().into())))
                .collect(),
        }
    }

    fn axis(
        &mut self,
        axis: usize,
        degree: usize,
        mut operation: impl FnMut(&[Q], &[[Q; 4]]) -> Result<(Vec<Q>, Vec<[Q; 4]>)>,
    ) -> Result<()> {
        let mut knots = None;
        let (shape, controls) = tensor::map_axis(self.shape, &self.controls, axis, |line| {
            let (next_knots, next) = operation(&self.knots[axis], line)?;
            if knots.as_ref().is_some_and(|k| k != &next_knots) {
                return Err(NurbsVolumeError::InvalidKnots);
            }
            knots = Some(next_knots);
            Ok(next)
        })?;
        self.knots[axis] = knots.ok_or(NurbsVolumeError::InvalidShape)?;
        self.degrees[axis] = degree;
        self.shape = shape;
        self.controls = controls;
        Ok(())
    }

    fn multiplicity(&mut self, axis: usize, u: &Q, target: usize) -> Result<()> {
        let p = self.degrees[axis];
        if self.knots[axis].iter().filter(|k| *k == u).count() == target {
            return Ok(());
        }
        self.axis(axis, p, |knots, controls| {
            let count = knots.iter().filter(|k| *k == u).count();
            let (mut k, mut c) = (knots.to_vec(), controls.to_vec());
            for _ in count..target {
                (k, c) = spline::insert_once(p, &k, &c, u)?;
            }
            for _ in target..count {
                (k, c) = spline::remove_once(p, &k, &c, u)?;
            }
            Ok((k, c))
        })
    }

    fn stored<C: Coefficient>(self, id: String) -> Result<TensorParent<C>> {
        let knots = self
            .knots
            .into_iter()
            .map(|k| k.into_iter().map(stored_ratio).collect::<Result<Vec<_>>>())
            .collect::<Result<Vec<_>>>()?
            .try_into()
            .map_err(|_| NurbsVolumeError::InvalidKnots)?;
        TensorParent::from_exact(id, self.degrees, knots, self.shape, &self.controls)
    }
}

impl<C: Coefficient> TensorParent<C> {
    pub fn from_bezier(block: &BezierBlock<C>) -> Result<Self> {
        if block
            .degrees
            .iter()
            .any(|p| !(1..=spline::MAX_DEGREE).contains(p))
        {
            return Err(NurbsVolumeError::InvalidDegree);
        }
        let shape = block.degrees.map(|p| p + 1);
        if tensor::control_count(shape)? != block.controls.len() {
            return Err(NurbsVolumeError::InvalidShape);
        }
        let parent = Self {
            id: block.id.clone(),
            degrees: block.degrees,
            knots: block
                .degrees
                .map(|p| [vec![Ratio::zero(); p + 1], vec![Ratio::one(); p + 1]].concat()),
            shape,
            controls: block.controls.clone(),
        };
        parent.validate()?;
        Ok(parent)
    }

    pub(crate) fn from_exact(
        id: String,
        degrees: [usize; 3],
        knots: [Vec<Ratio>; 3],
        shape: [usize; 3],
        controls: &[[Q; 4]],
    ) -> Result<Self> {
        if tensor::control_count(shape)? != controls.len() {
            return Err(NurbsVolumeError::InvalidShape);
        }
        if controls.iter().any(|h| h[3] <= Q::zero()) {
            return Err(NurbsVolumeError::NonPositiveWeight);
        }
        let controls =
            encode_controls(controls, [0; 3]).map_err(|_| NurbsVolumeError::CoefficientOverflow)?;
        let parent = Self {
            id,
            degrees,
            knots,
            shape,
            controls,
        };
        parent.validate()?;
        Ok(parent)
    }

    pub fn validate(&self) -> Result<()> {
        if self.id.is_empty() {
            return Err(NurbsVolumeError::InvalidIdentity);
        }
        if tensor::control_count(self.shape)? != self.controls.len() {
            return Err(NurbsVolumeError::InvalidShape);
        }
        for axis in 0..3 {
            if !(1..=spline::MAX_DEGREE).contains(&self.degrees[axis]) {
                return Err(NurbsVolumeError::InvalidDegree);
            }
            if self.shape[axis] + self.degrees[axis] + 1 != self.knots[axis].len() {
                return Err(NurbsVolumeError::InvalidShape);
            }
            let knots: Vec<_> = self.knots[axis].iter().copied().map(rational).collect();
            spline::validate_knots(self.degrees[axis], &knots, self.shape[axis])?;
        }
        if self.controls.iter().any(|h| h[3] <= C::zero()) {
            return Err(NurbsVolumeError::NonPositiveWeight);
        }
        Ok(())
    }

    pub fn domain(&self) -> Result<[[Ratio; 2]; 3]> {
        self.validate()?;
        Ok(std::array::from_fn(|a| {
            [self.knots[a][self.degrees[a]], self.knots[a][self.shape[a]]]
        }))
    }

    /// Replace the complete homogeneous lattice, preserving knots and identity.
    pub fn replace_controls_exact(&self, controls: &[[Q; 4]]) -> Result<Self> {
        self.validate()?;
        Self::from_exact(
            self.id.clone(),
            self.degrees,
            self.knots.clone(),
            self.shape,
            controls,
        )
    }

    fn knot_change(&self, axis: usize, value: Ratio, target: usize, insert: bool) -> Result<Self> {
        self.validate()?;
        if axis >= 3 {
            return Err(NurbsVolumeError::InvalidAxis);
        }
        let p = self.degrees[axis];
        let u = rational(value);
        let current = self.knots[axis].iter().filter(|&&k| k == value).count();
        let domain = self.domain()?[axis].map(rational);
        if u <= domain[0] || u >= domain[1] {
            return Err(NurbsVolumeError::OutsideDomain);
        }
        if target > p
            || (insert && (target == 0 || target < current))
            || (!insert && target > current)
        {
            return Err(NurbsVolumeError::InvalidTargetMultiplicity);
        }
        if target == current {
            return Ok(self.clone());
        }
        let mut shape = self.shape;
        shape[axis] = shape[axis] + target - current;
        tensor::control_count(shape)?;
        let mut exact = ExactNet::new(self);
        exact.multiplicity(axis, &u, target)?;
        exact.stored(self.id.clone())
    }

    /// Insert up to the requested total multiplicity, without changing the map.
    pub fn insert_knot(&self, axis: usize, value: Ratio, target: usize) -> Result<Self> {
        self.knot_change(axis, value, target, true)
    }

    /// Remove only when exact reinsertion reconstructs every homogeneous control.
    pub fn remove_knot(&self, axis: usize, value: Ratio, target: usize) -> Result<Self> {
        self.knot_change(axis, value, target, false)
    }

    /// Elevate degree while preserving each original knot's continuity order.
    pub fn elevate_degree(&self, axis: usize, target: usize) -> Result<Self> {
        self.validate()?;
        if axis >= 3 {
            return Err(NurbsVolumeError::InvalidAxis);
        }
        let p = self.degrees[axis];
        if target < p {
            return Err(NurbsVolumeError::DegreeReduction);
        }
        if target > spline::MAX_DEGREE {
            return Err(NurbsVolumeError::InvalidDegree);
        }
        if target == p {
            return Ok(self.clone());
        }
        let mut exact = ExactNet::new(self);
        let spans = spline::interior_knots(p, &exact.knots[axis]).len() + 1;
        let mut temporary = self.shape;
        temporary[axis] = spans * target + 1;
        tensor::control_count(temporary)?;
        exact.axis(axis, target, |k, c| spline::elevate(p, k, c, target))?;
        exact.stored(self.id.clone())
    }

    pub fn extract_bezier(&self) -> Result<Vec<BezierCellView<C>>> {
        self.validate()?;
        let mut exact = ExactNet::new(self);
        let intervals: [Vec<[Q; 2]>; 3] = exact.knots.clone().map(|k| {
            k.windows(2)
                .filter(|w| w[0] < w[1])
                .map(|w| [w[0].clone(), w[1].clone()])
                .collect()
        });
        let counts = intervals.each_ref().map(Vec::len);
        if tensor::control_count(counts)? > spline::MAX_EXTRACTED_CELLS {
            return Err(NurbsVolumeError::BudgetExceeded);
        }
        let full_shape = std::array::from_fn(|a| counts[a] * self.degrees[a] + 1);
        tensor::control_count(full_shape)?;
        for axis in 0..3 {
            for (u, _) in spline::interior_knots(self.degrees[axis], &exact.knots[axis]) {
                exact.multiplicity(axis, &u, self.degrees[axis])?;
            }
        }
        let cell_shape = self.degrees.map(|p| p + 1);
        let mut views = Vec::new();
        for cell in tensor::coordinates(counts) {
            let controls: Vec<_> = tensor::coordinates(cell_shape)
                .map(|local| {
                    let at = std::array::from_fn(|a| cell[a] * self.degrees[a] + local[a]);
                    exact.controls[tensor::index(exact.shape, at)].clone()
                })
                .collect();
            let domain: [[Result<Ratio>; 2]; 3] =
                std::array::from_fn(|a| intervals[a][cell[a]].clone().map(stored_ratio));
            let domain = [
                [domain[0][0].clone()?, domain[0][1].clone()?],
                [domain[1][0].clone()?, domain[1][1].clone()?],
                [domain[2][0].clone()?, domain[2][1].clone()?],
            ];
            views.push(BezierCellView {
                parent_id: self.id.clone(),
                domain,
                block: BezierBlock {
                    id: format!("{}::bezier:{}:{}:{}", self.id, cell[0], cell[1], cell[2]),
                    degrees: self.degrees,
                    controls: encode_controls(&controls, [0; 3])
                        .map_err(|_| NurbsVolumeError::CoefficientOverflow)?,
                },
            });
        }
        Ok(views)
    }

    /// Exact values and derivatives in parent coordinates. At a nonsmooth knot
    /// the right derivative is returned; the final endpoint uses the left one.
    pub fn evaluate(&self, parameters: [Ratio; 3]) -> Result<ExactVolumeEvaluation> {
        self.validate()?;
        let exact = ExactNet::new(self);
        let basis = (0..3)
            .map(|a| spline::basis(self.degrees[a], &exact.knots[a], &rational(parameters[a])))
            .collect::<Result<Vec<_>>>()?;
        let mut h: [Q; 4] = std::array::from_fn(|_| Q::zero());
        let mut dh: [[Q; 4]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| Q::zero()));
        for at in tensor::coordinates(self.shape) {
            let values = std::array::from_fn::<_, 3, _>(|a| &basis[a].0[at[a]]);
            let value = values.iter().fold(Q::one(), |n, v| n * *v);
            let derivative: [Q; 3] = std::array::from_fn(|a| {
                (0..3).fold(Q::one(), |n, b| {
                    n * if a == b {
                        &basis[b].1[at[b]]
                    } else {
                        values[b]
                    }
                })
            });
            let point = &exact.controls[tensor::index(self.shape, at)];
            for c in 0..4 {
                h[c] += &value * &point[c];
                for a in 0..3 {
                    dh[a][c] += &derivative[a] * &point[c];
                }
            }
        }
        if h[3] <= Q::zero() {
            return Err(NurbsVolumeError::NonPositiveWeight);
        }
        Ok(ExactVolumeEvaluation {
            point: std::array::from_fn(|c| &h[c] / &h[3]),
            derivatives: std::array::from_fn(|a| {
                std::array::from_fn(|c| (&dh[a][c] * &h[3] - &h[c] * &dh[a][3]) / (&h[3] * &h[3]))
            }),
        })
    }
}
