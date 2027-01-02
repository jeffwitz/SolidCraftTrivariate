//! A SolidCraft history as ordered additions and removals of plane loops.
//!
//! The reader computes no intersection, no Boolean and no layout. The profile
//! loops of one operation must be simple and disjoint. The shared boundary
//! proof decides that; if it cannot, the history is not read.

pub(crate) mod curve;
mod reader;

use crate::{
    curved_skeleton::{self, Loop, Operation as Contour, Sketch, Span},
    exact::bezier::Q,
    json::Json,
    tolerance::ROUNDED_PLANAR_RELATIVE,
};
use curve::{membership, Curve};
use num_traits::{One, ToPrimitive, Zero};
use std::{fmt, ops::Range};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HistoryError {
    /// The history holds something outside the admitted class.
    Unsupported(&'static str),
    /// The loops of one operation were not proved simple and disjoint. They
    /// may cross, touch, or only exceed the refinement budget of the proof.
    ProfileNotCertified(&'static str),
}

impl fmt::Display for HistoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported(reason) => write!(f, "unsupported history: {reason}"),
            Self::ProfileNotCertified(reason) => {
                write!(f, "profile not proved simple and disjoint: {reason}")
            }
        }
    }
}

impl std::error::Error for HistoryError {}

impl From<&'static str> for HistoryError {
    fn from(reason: &'static str) -> Self {
        Self::Unsupported(reason)
    }
}

/// Add or remove the inside of some loops between two heights.
#[derive(Clone, Debug)]
struct Operation {
    adds: bool,
    heights: [Q; 2],
    loops: Vec<usize>,
}

/// An evaluated history of one body, extruded along one axis.
#[derive(Clone, Debug)]
pub struct PlaneHistory {
    operations: Vec<Operation>,
    curves: Vec<Curve>,
    /// Curves of each loop.
    loops: Vec<Range<usize>>,
    relative: Q,
}

/// Ordered additions and removals of loops at one height.
pub(crate) type Program = Vec<(bool, Vec<usize>)>;

impl PlaneHistory {
    pub fn read(document: &Json) -> Result<Self, HistoryError> {
        let relative = Q::new(
            ROUNDED_PLANAR_RELATIVE.numerator.into(),
            ROUNDED_PLANAR_RELATIVE.denominator.into(),
        );
        reader::read(document, relative)
    }

    /// Start and end heights of every operation, in order.
    pub fn heights(&self) -> impl Iterator<Item = &Q> {
        self.operations.iter().flat_map(|o| &o.heights)
    }

    /// Largest distance, in millimetres, from a source curve to a point that
    /// this reader takes as lying on it.
    ///
    /// For an arc of radius `r` and a tolerance `e`, such a point is within
    /// `e r` of the circle and at most `e r² / |q|` past the normal at an end
    /// `q`. A saved end may itself miss the circle by `e r / 2`. The distance
    /// to that end is then at most `e r √(1.5² + (1 - e / 2)⁻²)`, about
    /// `1.803 e r`. A line gives `√2 e` times its length. Twice the tolerance
    /// covers both.
    pub fn maximum_tolerance_mm(&self) -> f64 {
        let largest = self.curves.iter().map(|c| &c.size2).max();
        let size = largest.and_then(Q::to_f64).unwrap_or(f64::NAN).sqrt();
        2.0 * size * self.relative.to_f64().unwrap_or(f64::NAN)
    }

    /// Material at a point, or nothing within the tolerance of a curve that
    /// matters there or at a height where an operation starts or ends.
    pub fn material_at(&self, point: &[Q; 2], height: &Q) -> Option<bool> {
        if self.heights().any(|h| h == height) {
            return None;
        }
        let x = curve::net([(point, Q::one()), (point, Q::one()), (point, Q::one())]);
        let member: Vec<_> = (0..self.loops.len())
            .map(|l| membership(self.curves(l), &x[0]))
            .collect();
        resolve(&self.program(height), &member)
    }

    pub(crate) fn relative(&self) -> &Q {
        &self.relative
    }

    pub(crate) fn loops(&self) -> Range<usize> {
        0..self.loops.len()
    }

    /// Loop of every curve, in the order of the loops.
    pub(crate) fn owners(&self) -> impl Iterator<Item = usize> + '_ {
        self.loops()
            .flat_map(|l| self.loops[l].clone().map(move |_| l))
    }

    pub(crate) fn curves(&self, l: usize) -> &[Curve] {
        &self.curves[self.loops[l].clone()]
    }

    /// The operations that act at a height strictly inside a layer.
    pub(crate) fn program(&self, height: &Q) -> Program {
        self.operations
            .iter()
            .filter(|o| &o.heights[0] < height && height < &o.heights[1])
            .map(|o| (o.adds, o.loops.clone()))
            .collect()
    }

    /// Add closed loops, given in order, after the proof that they bound
    /// disjoint simple regions, none inside another. Whether a nested loop is
    /// a hole or an island is then a question that never arises.
    fn add_profile(&mut self, loops: Vec<Vec<Curve>>) -> Result<Vec<usize>, HistoryError> {
        certify_profile(&loops).map_err(HistoryError::ProfileNotCertified)?;
        for (i, outer) in loops.iter().enumerate() {
            // The loops are disjoint: one point of each is enough.
            let inside =
                |other: &Vec<Curve>| curve::within(outer.iter().map(|c| &c.net), &other[0].net[0]);
            if loops
                .iter()
                .enumerate()
                .any(|(j, other)| i != j && inside(other))
            {
                return Err("nested profile loops".into());
            }
        }
        let first = self.loops.len();
        for l in loops {
            let start = self.curves.len();
            self.curves.extend(l);
            self.loops.push(start..self.curves.len());
        }
        Ok((first..self.loops.len()).collect())
    }
}

/// Three-valued material after a program. An unknown loop often does not
/// matter, for example when it adds over material already present.
pub(crate) fn resolve(program: &Program, member: &[Option<bool>]) -> Option<bool> {
    let mut state = Some(false);
    for (adds, loops) in program {
        // Do not stop at an unknown state: a later operation that holds the
        // whole piece makes it known again.
        if loops.iter().any(|&l| member[l] == Some(true)) {
            state = Some(*adds);
        } else if state != Some(*adds) && loops.iter().any(|&l| member[l].is_none()) {
            state = None;
        }
    }
    state
}

/// The boundary proof of the planar section certificate, applied to a source
/// profile. It refines a proof copy only.
fn certify_profile(loops: &[Vec<Curve>]) -> Result<(), &'static str> {
    let contour = |l: &Vec<Curve>| Loop {
        recipe_id: String::new(),
        spans: l
            .iter()
            .map(|c| Span {
                entity_id: String::new(),
                source: None,
                controls: c
                    .net
                    .each_ref()
                    .map(|p| p.clone().map(Q::from_integer))
                    .to_vec(),
                exact_line: false,
                corner_profile: false,
            })
            .collect(),
    };
    let (outer, others) = loops.split_first().ok_or("empty profile")?;
    let sketch = Sketch {
        base_operation_id: String::new(),
        outer: contour(outer),
        operations: others
            .iter()
            .map(|l| Contour {
                operation_id: String::new(),
                add: true,
                z: [Q::zero(), Q::one()],
                contour: contour(l),
            })
            .collect(),
        height: Q::one(),
    };
    curved_skeleton::disjoint_boundaries(sketch).map(|_| ())
}
