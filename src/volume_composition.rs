//! Experimental common physical envelopes. No persistent representation.
use crate::{nurbs_body::NurbsBody, tolerance::QUANTUM, Evaluation, RationalBezierMap};
use std::sync::Arc;
type Result<T> = std::result::Result<T, &'static str>;
type Bounds = [[i64; 2]; 3];

/// H(x) = x + d(x), with a tensor Bernstein displacement on a physical box.
/// Construction proves ||Dd||_1 < 1 over the entire box, using integers.
#[derive(Clone, Debug)]
pub struct Envelope {
    bounds: Bounds,
    shift: Bounds,
    displacement: RationalBezierMap,
    metric: MetricEffect,
}

const MM: f64 = QUANTUM.numerator as f64 / QUANTUM.denominator as f64;

impl Envelope {
    /// Box endpoints and displacement controls are in QUANTUM units, w fastest.
    pub fn new(bounds: Bounds, degrees: [usize; 3], offsets: &[[i64; 3]]) -> Result<Self> {
        if degrees.iter().any(|d| !(1..=3).contains(d))
            || offsets.len() != degrees.iter().map(|d| d + 1).product::<usize>()
        {
            return Err("invalid envelope control lattice");
        }
        let stride = [(degrees[1] + 1) * (degrees[2] + 1), degrees[2] + 1, 1];
        for a in 0..3 {
            let [lo, hi] = bounds[a];
            let length = i128::from(hi) - i128::from(lo);
            if length <= 0 || lo as f64 * MM >= hi as f64 * MM {
                return Err("invalid envelope box");
            }
            for (i, p) in offsets.iter().enumerate() {
                if (i / stride[a]) % (degrees[a] + 1) == degrees[a] {
                    continue;
                }
                let next = offsets[i + stride[a]];
                let delta: i128 = (0..3)
                    .map(|k| (i128::from(next[k]) - i128::from(p[k])).abs())
                    .sum();
                if (degrees[a] as i128) * delta >= length {
                    return Err("envelope injectivity not certified");
                }
            }
        }
        let shift = [0, 1, 2].map(|a| {
            offsets.iter().fold([i64::MAX, i64::MIN], |[lo, hi], p| {
                [lo.min(p[a]), hi.max(p[a])]
            })
        });
        let controls = offsets
            .iter()
            .map(|p| [p[0] as f64 * MM, p[1] as f64 * MM, p[2] as f64 * MM, 1.])
            .collect();
        let displacement =
            RationalBezierMap::new(degrees, controls).map_err(|_| "invalid displacement")?;
        Ok(Self {
            bounds,
            shift,
            displacement,
            metric: classify(bounds, degrees, offsets, stride),
        })
    }

    /// Global metric guarantee, independent of any particular fillet.
    pub fn metric(&self) -> &MetricEffect {
        &self.metric
    }

    /// Apply H to a position and push forward three tangent vectors.
    pub fn apply(&self, mut sample: Evaluation) -> Result<Evaluation> {
        let length = self.bounds.map(|[lo, hi]| hi as f64 * MM - lo as f64 * MM);
        let uvw =
            [0, 1, 2].map(|a| (sample.position[a] - self.bounds[a][0] as f64 * MM) / length[a]);
        let d = self
            .displacement
            .evaluate(uvw)
            .map_err(|_| "envelope evaluation outside certified domain")?;
        for k in 0..3 {
            sample.position[k] += d.position[k];
        }
        for column in &mut sample.jacobian_columns {
            let tangent = *column;
            for k in 0..3 {
                for a in 0..3 {
                    column[k] += d.jacobian_columns[a][k] * tangent[a] / length[a];
                }
            }
        }
        if sample
            .position
            .iter()
            .chain(sample.jacobian_columns.iter().flatten())
            .any(|x| !x.is_finite())
        {
            return Err("nonfinite composed geometry");
        }
        Ok(sample)
    }

    pub(crate) fn unchanged(&self, axis: usize) -> bool {
        self.shift[axis] == [0, 0]
    }
}

/// A common injective map preserves incidence, non-overlap and the rank of
/// existing boundary degeneracies. Source validity remains a prerequisite.
pub struct ComposedBody<'a> {
    pub(crate) source: &'a NurbsBody,
    pub(crate) layers: Arc<[Envelope]>,
}

impl<'a> ComposedBody<'a> {
    pub fn new(source: &'a NurbsBody, layers: Vec<Envelope>) -> Result<Self> {
        source.validate_structure()?;
        source.validate_interface_orientation()?;
        if layers.is_empty() {
            return Err("empty envelope chain");
        }
        // Bound each incoming point by the original convex hull plus the
        // accumulated displacement intervals. No floating-point membership test.
        let mut shift = [[0i64; 2]; 3];
        for layer in &layers {
            for p in source.parents.iter().flat_map(|v| &v.controls) {
                if p[3] <= 0 {
                    return Err("nonpositive source weight");
                }
                for k in 0..3 {
                    let value = i128::from(p[k]) * QUANTUM.denominator;
                    for end in 0..2 {
                        let limit = layer.bounds[k][end]
                            .checked_sub(shift[k][end])
                            .ok_or("envelope range overflow")?;
                        let scaled = i128::from(limit) * i128::from(p[3]) * QUANTUM.numerator;
                        if (end == 0 && value < scaled) || (end == 1 && value > scaled) {
                            return Err("source hull outside envelope");
                        }
                    }
                }
            }
            for (a, row) in shift.iter_mut().enumerate() {
                for (b, s) in row.iter_mut().enumerate() {
                    *s = s
                        .checked_add(layer.shift[a][b])
                        .ok_or("envelope range overflow")?;
                }
            }
        }
        Ok(Self {
            source,
            layers: layers.into(),
        })
    }

    /// Refuse unless every layer has a proved global length-preserving map.
    /// This conservative check does not attempt cancellation between layers.
    pub fn require_rigid(&self) -> Result<()> {
        if self.layers.iter().all(|l| l.metric == MetricEffect::Rigid) {
            Ok(())
        } else {
            Err("physical lengths not guaranteed by this envelope chain")
        }
    }

    /// Evaluate one extracted span using its local unit coordinates.
    pub fn span(&self, parent: &str, index: usize) -> Result<ComposedSpan> {
        let cell = self
            .source
            .parent(parent)?
            .extract_bezier()
            .map_err(|_| "span extraction failed")?
            .into_iter()
            .nth(index)
            .ok_or("unknown span")?;
        let map = RationalBezierMap::native_span(
            cell.block.degrees,
            cell.block
                .controls
                .iter()
                .map(|p| p.map(|x| x as f64))
                .collect(),
        )
        .map_err(|_| "invalid native span")?;
        Ok(ComposedSpan {
            map,
            layers: self.layers.clone(),
        })
    }
}

pub struct ComposedSpan {
    map: RationalBezierMap,
    layers: Arc<[Envelope]>,
}
impl ComposedSpan {
    pub fn evaluate(&self, uvw: [f64; 3]) -> Result<Evaluation> {
        evaluate(&self.map, &self.layers, uvw)
    }
}

pub(crate) fn evaluate(
    map: &RationalBezierMap,
    layers: &[Envelope],
    uvw: [f64; 3],
) -> Result<Evaluation> {
    let sample = map
        .evaluate(uvw)
        .map_err(|_| "invalid native geometry evaluation")?;
    layers.iter().try_fold(sample, |x, h| h.apply(x))
}

/// Guarantees on the physical box. Free-form maps may still be rigid on a
/// particular curve, but make no such promise for arbitrary features.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MetricEffect {
    Rigid,
    Similarity {
        squared_scale: num_rational::BigRational,
    },
    Affine,
    FreeForm,
}

fn classify(
    bounds: Bounds,
    degrees: [usize; 3],
    offsets: &[[i64; 3]],
    stride: [usize; 3],
) -> MetricEffect {
    use num_rational::BigRational as Q;
    use num_traits::{One, Zero};
    let mut gram_columns = Vec::new();
    for axis in 0..3 {
        let step = stride[axis];
        let delta = |i: usize| {
            [0, 1, 2].map(|j| i128::from(offsets[i + step][j]) - i128::from(offsets[i][j]))
        };
        let first = delta(0);
        if (0..offsets.len())
            .any(|i| (i / step) % (degrees[axis] + 1) != degrees[axis] && delta(i) != first)
        {
            return MetricEffect::FreeForm;
        }
        let length = i128::from(bounds[axis][1]) - i128::from(bounds[axis][0]);
        let mut col = first.map(|x| Q::new((x * degrees[axis] as i128).into(), length.into()));
        col[axis] += Q::one();
        gram_columns.push(col);
    }
    let dot = |i: usize, j: usize| {
        (0..3)
            .map(|k| &gram_columns[i][k] * &gram_columns[j][k])
            .sum::<Q>()
    };
    let squared_scale = dot(0, 0);
    if (0..3).any(|i| dot(i, i) != squared_scale || !dot(i, (i + 1) % 3).is_zero()) {
        MetricEffect::Affine
    } else if squared_scale.is_one() {
        MetricEffect::Rigid
    } else {
        MetricEffect::Similarity { squared_scale }
    }
}
