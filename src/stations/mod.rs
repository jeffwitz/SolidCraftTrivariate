//! Rigid lifts of certified sections. The section carries the proof of
//! coverage. A law certifies its foliation **before** sending common
//! homogeneous station columns to the native parent assembler.
mod loft;
pub use loft::{loft, Level};
mod path;
pub use path::{filleted_path, sweep, Step};
pub(crate) mod recipe;
mod rigid;
mod store;
use crate::{
    constraint_system::Ratio,
    exact::{
        bezier::{self, Q},
        frame::Point3,
        section_bound, spline,
        vector::{cross3_q, dot3_q, encode_homogeneous_q},
    },
    nurbs_body::NurbsBody,
    section_patches::RegularSection,
    tolerance::SHARED_MAX_KAPPA,
};
use num_traits::{One, Signed, Zero};
use std::array::from_fn;

type Result<T> = std::result::Result<T, String>;
fn n(i: i64) -> Q {
    Q::from_integer(i.into())
}

/// Rigid embedding of the section, axes given as columns. The third is
/// always the initial direction of advance, not a second design input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Frame {
    pub origin: Point3,
    pub axes: [Point3; 3],
}
impl Default for Frame {
    fn default() -> Self {
        Self {
            origin: from_fn(|_| Q::zero()),
            axes: from_fn(|i| from_fn(|j| n(i64::from(i == j)))),
        }
    }
}
impl Frame {
    pub(crate) fn validate(&self) -> Result<()> {
        let [x, y, z] = &self.axes;
        if self.axes.iter().any(|e| !dot3_q(e, e).is_one()) || cross3_q(x, y) != *z {
            return Err("station frame is not right-handed orthonormal".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub enum Law {
    Line(Q),
    /// The axis is parallel to local direction `axis` and passes through
    /// `offset` on the other section coordinate. Advance towards local +Z.
    Turn {
        axis: usize,
        offset: Q,
        quarters: u16,
    },
}

/// Successful construction proves single coverage, exact interfaces and
/// positive orientation on all closed spans. No field is qualified here.
#[derive(Debug, Clone)]
pub struct Solid {
    pub body: NurbsBody,
    pub segment_knots: Vec<Ratio>,
    pub quality: Quality,
    /// Maximum displacement over the whole transported section and path.
    pub matrix_error_mm: Q,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Quality {
    Certified,
    Indeterminate,
}
impl Solid {
    pub fn within_limit(&self) -> bool {
        self.quality == Quality::Certified
    }
    pub fn analysis(&self) -> &'static str {
        "deferred"
    }
}

/// Three homogeneous columns; their last row is [0,0,w].
type Station = [Q; 12];
struct Segment {
    columns: Vec<Station>,
    // Lower/upper physical norm of the third column on the *whole* segment.
    speed: [Q; 2],
}
/// Exact origin, axes and transport on quantized inputs. No singular axis
/// core, approximate final-angle trim or implicit change of constructor.
pub fn build(section: &RegularSection, frame: &Frame, law: Law) -> Result<Solid> {
    frame.validate()?;
    let mut pose = frame.clone();
    let mut segments = vec![];
    let mut closed = false;
    match law {
        Law::Line(length) => segments.push(rigid::straight(&mut pose, length)?),
        Law::Turn {
            axis,
            offset,
            quarters,
        } => {
            if axis > 1 || !(1..=4).contains(&quarters) {
                return Err("invalid station axis or quadrant count".into());
            }
            // The angle is strictly increasing on a single unwrapped turn. With
            // strict radial clearance, inverse polar coordinates recover both the
            // original section point and station, modulo a possible end seam.
            let d = 1 - axis;
            let [lo, hi] = rigid::support(section, d);
            let toward = if offset > hi {
                Q::one()
            } else if offset < lo {
                -Q::one()
            } else {
                return Err("station revolution axis not clear of section".into());
            };
            for _ in 0..quarters {
                segments.push(rigid::bend(section, &mut pose, d, &toward, &offset)?);
            }
            closed = quarters == 4;
        }
    }
    store::lift(section, &segments, closed)
}
