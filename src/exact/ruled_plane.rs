//! Exact physical-plane restrictions of a tensor Bézier span ruled on one axis.
//! Both images are subsets of the existing span. These nets are temporary
//! construction data; no persistent parent or interface is created here.
use super::{
    bezier::Q, spline_tensor, tensor_jacobian::TensorBernstein, vector::encode_homogeneous_q,
};
use crate::bracket::BracketBlock;
use num_traits::{Signed, Zero};

#[derive(Debug)]
pub struct RuledPlaneSplit {
    pub(crate) degrees: [usize; 3],
    pub(crate) lower: Vec<[Q; 4]>,
    pub(crate) upper: Vec<[Q; 4]>,
}

impl RuledPlaneSplit {
    pub fn degrees(&self) -> [usize; 3] {
        self.degrees
    }

    pub fn controls(&self, upper: bool) -> &[[Q; 4]] {
        if upper {
            &self.upper
        } else {
            &self.lower
        }
    }

    /// Re-encode an individual restricted span with exact degree reduction,
    /// one positive integer gauge and the existing storage limits.
    pub fn stored_patch(&self, upper: bool) -> Result<([usize; 3], Vec<[i64; 4]>), &'static str> {
        use super::{
            polynomial::{bernstein_to_power, power_to_bernstein},
            spline::SplineError,
        };
        let mut shape = self.degrees.map(|x| x + 1);
        let mut net = if upper {
            self.upper.clone()
        } else {
            self.lower.clone()
        };
        for axis in 0..3 {
            while shape[axis] > 2 {
                let target = shape[axis] - 2;
                let reduction = spline_tensor::map_axis(shape, &net, axis, |line| {
                    let polys: [_; 4] = std::array::from_fn(|c| {
                        bernstein_to_power(&line.iter().map(|p| p[c].clone()).collect::<Vec<_>>())
                    });
                    let [x, y, z, w] = polys.map(|p| {
                        power_to_bernstein(&p, target).map_err(|_| SplineError::DegreeReduction)
                    });
                    let coords = [x?, y?, z?, w?];
                    Ok((0..=target)
                        .map(|i| std::array::from_fn(|c| coords[c][i].clone()))
                        .collect())
                });
                match reduction {
                    Ok((reduced_shape, reduced)) if reduced.iter().all(|h| h[3].is_positive()) => {
                        shape = reduced_shape;
                        net = reduced;
                    }
                    Ok(_) | Err(SplineError::DegreeReduction) => break,
                    Err(_) => return Err("invalid ruled plane net for degree reduction"),
                }
            }
        }
        Ok((shape.map(|n| n - 1), encode_homogeneous_q(&net)?))
    }
}

/// Split all rulings strictly between their endpoints by a common physical
/// plane, given in homogeneous coordinates. Requires Bernstein coefficients
/// on opposite sides on the two endpoint faces. Failure of that sufficient
/// test is inconclusive, and never an admission based on sampling.
pub fn split_ruled_span(
    block: &BracketBlock,
    radial: usize,
    plane: &[Q; 4],
) -> Result<RuledPlaneSplit, &'static str> {
    let source = block.degrees;
    if source.get(radial) != Some(&1) || source.iter().any(|d| *d > super::spline::MAX_DEGREE) {
        return Err("unsupported ruled span degree");
    }
    let shape = source.map(|d| d + 1);
    if spline_tensor::control_count(shape).ok() != Some(block.controls.len())
        || block.controls.iter().any(|p| p[3] <= 0)
    {
        return Err("invalid positive-weight ruled span");
    }
    let mut surface = source;
    surface[radial] = 0;
    let surface_shape = surface.map(|p| p + 1);
    let faces = [0, 1].map(|side| {
        spline_tensor::coordinates(surface_shape)
            .map(|mut at| {
                at[radial] = side;
                block.controls[spline_tensor::index(shape, at)].map(|x| Q::from_integer(x.into()))
            })
            .collect::<Vec<_>>()
    });
    let mut distances = faces.each_ref().map(|points| {
        points
            .iter()
            .map(|h| h.iter().zip(plane).map(|(x, n)| x * n).sum::<Q>())
            .collect::<Vec<_>>()
    });
    if distances[0][0].is_negative() {
        for d in distances.iter_mut().flatten() {
            *d = -d.clone();
        }
    }
    if !distances[0].iter().all(Signed::is_positive)
        || !distances[1].iter().all(Signed::is_negative)
    {
        return Err("ruled span endpoint separation from plane is not certified");
    }
    let [da, db] = distances.map(|v| TensorBernstein::new(surface, v));
    let (da, db) = (da?, db?);
    let denominator = TensorBernstein::new(
        surface,
        da.values
            .iter()
            .zip(&db.values)
            .map(|(a, b)| a - b)
            .collect(),
    )?;
    let degrees = std::array::from_fn(|i| if i == radial { 1 } else { 2 * source[i] });
    let target = degrees.map(|n| n + 1);
    let mut lower = vec![
        std::array::from_fn(|_| Q::zero());
        spline_tensor::control_count(target)
            .map_err(|_| "ruled plane restriction exceeds control budget")?
    ];
    let mut upper = lower.clone();
    // v* = da/(da-db). Use one positive gauge on all three sheets.
    // The resulting maps are exactly F(u,t*v*,w) and F(u,v*+t*(1-v*),w).
    // For each fixed (u,w), the old parameter increases strictly, and its
    // two subintervals cover [0,1] with disjoint interiors.
    for c in 0..4 {
        let [a, b] = faces
            .each_ref()
            .map(|f| TensorBernstein::new(surface, f.iter().map(|p| p[c].clone()).collect()));
        let (a, b) = (a?, b?);
        let outer = denominator.product(&a)?.values;
        let inner = denominator.product(&b)?.values;
        let da_b = da.product(&b)?.values;
        let db_a = db.product(&a)?.values;
        let mut sheet = target;
        sheet[radial] = 1;
        for (i, mut at) in spline_tensor::coordinates(sheet).enumerate() {
            let wall = spline_tensor::index(target, at);
            at[radial] = 1;
            let back = spline_tensor::index(target, at);
            let section = &da_b[i] - &db_a[i];
            lower[wall][c] = outer[i].clone();
            lower[back][c] = section.clone();
            upper[wall][c] = section;
            upper[back][c] = inner[i].clone();
        }
    }
    Ok(RuledPlaneSplit {
        degrees,
        lower,
        upper,
    })
}
