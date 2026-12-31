//! Opt-in P1: preserve a proved regular section, lift at design height,
//! then refine existing parents only. Never fall back to another builder.
mod grid;
use crate::{
    curved_skeleton::{self, Sketch},
    exact::vector::Coefficient,
    exact::{
        bezier::Q,
        planar,
        section_bound::prism::{angle_within, Prism},
    },
    json::Json,
    nurbs_body::TensorBody,
    nurbs_volume::{rational, stored_ratio, NurbsVolumeError, TensorParent},
    tolerance::{SECTION_ANGLE_NORMAL, SECTION_ANGLE_TARGET, SHARED_MAX_KAPPA as LIMIT},
};
use grid::Grid;
pub(super) fn valid_factor(n: usize) -> bool {
    grid::FACTORS.contains(&n)
}
use num_traits::{One, Signed, Zero};
use std::collections::BTreeMap;

type Corners = BTreeMap<planar::Point, Q>;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    A,
    B,
    C,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Failure {
    Section(String),
    Indeterminate(&'static str),
    Storage(NurbsVolumeError),
    Angle {
        parent: String,
        span: usize,
    },
    /// The refined span did not certify the physical condition limit.
    /// A failed bound is not a geometric invalidity verdict.
    UncertifiedVolume {
        parent: String,
        span: usize,
    },
    SearchBudget,
    NoDyadicGrid,
    Cost {
        before: usize,
        minimum: usize,
        peak: String,
        peak_spans: usize,
    },
    Audit(String),
}

impl From<NurbsVolumeError> for Failure {
    fn from(e: NurbsVolumeError) -> Self {
        Self::Storage(e)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParentGrid {
    pub u: Vec<usize>,
    pub v: Vec<usize>,
}

impl ParentGrid {
    pub fn spans(&self, axial: usize) -> usize {
        self.u.iter().sum::<usize>() * self.v.iter().sum::<usize>() * axial
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report {
    pub level: Level,
    pub before: usize,
    pub after: usize,
    pub axial: usize,
    /// Aligned with the existing ordered, named parents.
    pub grids: Vec<ParentGrid>,
    pub peak_parent: String,
    pub peak_spans: usize,
    pub angle_ceiling: usize,
    pub volume_ceiling: usize,
    /// All angular ceilings above are raw, even at these material corners.
    pub design_corners: Vec<planar::Point>,
    /// Parent and original span index responsible for an angular C warning.
    pub angular_warning: Option<(String, usize)>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RefinedSection<C = i64> {
    pub body: TensorBody<C>,
    pub report: Report,
}

/// Record only acute *material* corners of the authored rim. A convex
/// corner of a hole is reflex in the material. No credit for a generated cut.
fn authored(sketch: &Sketch) -> Result<Corners, Failure> {
    let mut corners = Corners::new();
    for (i, l) in std::iter::once(&sketch.outer)
        .chain(sketch.operations.iter().map(|op| &op.contour))
        .enumerate()
    {
        let c = super::super::contour(l);
        let p: Vec<_> = c
            .pieces
            .iter()
            .map(|s| super::super::affine(&s.controls[0]))
            .collect();
        let ccw = planar::signed_area(&p).is_positive() == (i == 0);
        for (j, point) in p.iter().enumerate() {
            // Positive weights preserve the endpoint tangent directions.
            // A smooth junction cannot buy an acute-corner allowance.
            let next = &c.pieces[j].controls;
            let prev = &c.pieces[(j + p.len() - 1) % p.len()].controls;
            let a = planar::sub(&super::super::affine(&next[1]), point);
            let b = planar::sub(&super::super::affine(&prev[prev.len() - 2]), point);
            let det = planar::cross2(&a, &b);
            let dot = planar::dot(&a, &b);
            if dot.is_positive() && !det.is_zero() && det.is_positive() == ccw {
                corners.insert(point.clone(), dot / det.abs());
            }
        }
    }
    Ok(corners)
}

fn lift<C: Coefficient + Copy>(body: &mut TensorBody<C>, height: &Q) -> Result<(), Failure> {
    for p in &mut body.parents {
        let net = p
            .controls
            .iter()
            .map(|c| {
                let mut r = c.map(|x| Q::from_integer(x.into()));
                r[2] *= height;
                r
            })
            .collect::<Vec<_>>();
        *p = p.replace_controls_exact(&net)?;
    }
    Ok(())
}

fn spans<C: Coefficient + Copy>(
    parent: &TensorParent<C>,
    axial_ratio: &Q,
) -> Result<Vec<Prism>, Failure> {
    parent
        .extract_bezier()?
        .into_iter()
        .map(|c| {
            Prism::from_span(c.block.degrees, &c.block.controls, axial_ratio)
                .map_err(Failure::Indeterminate)
        })
        .collect()
}

fn insert<C: Coefficient + Copy>(
    parent: &mut TensorParent<C>,
    plan: &ParentGrid,
    axial: usize,
) -> Result<(), Failure> {
    for (axis, factors) in [plan.u.as_slice(), &plan.v, &[axial]]
        .into_iter()
        .enumerate()
    {
        let knots: Vec<_> = parent.knots[axis].iter().copied().map(rational).collect();
        let intervals = knots.windows(2).filter(|w| w[0] < w[1]);
        if intervals.clone().count() != factors.len() {
            return Err(Failure::Indeterminate("knot grid mismatch"));
        }
        for (w, &factor) in intervals.zip(factors) {
            for i in 1..factor {
                let t = &w[0] + (&w[1] - &w[0]) * Q::new(i.into(), factor.into());
                *parent = parent.insert_knot(axis, stored_ratio(t)?, 1)?;
            }
        }
    }
    Ok(())
}

/// Integer ceiling, with an explicit predicate check at the absolute cap.
fn ceiling(mut ok: impl FnMut(usize) -> bool) -> Option<usize> {
    if !ok(LIMIT) {
        return None;
    }
    let (mut lo, mut hi) = (0, LIMIT);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if ok(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

// A planar change of axial scale or grid cannot repair skew.
// Use this necessary condition while proposing new separators.
pub(super) fn planar_angles<C: Coefficient + Copy>(body: &TensorBody<C>) -> bool {
    body.parents.iter().all(|p| {
        spans(p, &Q::one()).is_ok_and(|cells| cells.iter().all(|c| angle_within(&c.skew, LIMIT)))
    })
}

fn assess<C: Coefficient + Copy>(
    body: &TensorBody<C>,
    grids: &[Grid],
    corners: &Corners,
    locked: Option<(&[ParentGrid], usize)>,
) -> Result<Report, Failure> {
    let mut worst = Q::zero();
    let mut free = Q::zero();
    let mut warning = None;
    let mut design_corners = Vec::new();
    for (p, g) in body.parents.iter().zip(grids) {
        for (span, c) in g.cells.iter().enumerate() {
            if !angle_within(&c.skew, LIMIT) {
                return Err(Failure::Angle {
                    parent: p.id.clone(),
                    span,
                });
            }
            worst = worst.max(c.skew.clone());
            if !angle_within(&c.skew, SECTION_ANGLE_TARGET) {
                if let Some(point) = c
                    .points
                    .iter()
                    .find(|pt| corners.get(*pt).is_some_and(|s| s >= &c.skew))
                {
                    design_corners.push(point.clone());
                    continue;
                }
            }
            if c.skew > free {
                free = c.skew.clone();
                if !angle_within(&free, SECTION_ANGLE_NORMAL) {
                    warning = Some((p.id.clone(), span));
                }
            }
        }
    }
    let before = grids.iter().map(|g| g.cells.len()).sum();
    let (after, axial, plans) = match locked {
        None => grid::minimize(grids, before)?,
        Some((plans, axial)) => {
            // Only a sealed realization of this exact normalized section
            // supplies these counts. Insert checks each interval count;
            // verify certifies the actual refined result at the new height.
            if plans.len() != grids.len() {
                return Err(Failure::Indeterminate("retained parent count mismatch"));
            }
            (
                plans.iter().map(|plan| plan.spans(axial)).sum(),
                axial,
                plans.to_vec(),
            )
        }
    };
    let (index, peak_spans) = plans
        .iter()
        .enumerate()
        .map(|(i, g)| (i, g.spans(axial)))
        .max_by_key(|&(_, n)| n)
        .ok_or(Failure::Indeterminate("empty section"))?;
    let peak_parent = body.parents[index].id.clone();
    let level = if before == after && angle_within(&free, SECTION_ANGLE_TARGET) {
        Level::A
    } else if after <= 4 * before && warning.is_none() {
        Level::B
    } else if after <= 16 * before {
        Level::C
    } else {
        return Err(Failure::Cost {
            before,
            minimum: after,
            peak: peak_parent,
            peak_spans,
        });
    };
    Ok(Report {
        level,
        before,
        after,
        axial,
        grids: plans,
        peak_parent,
        peak_spans,
        angle_ceiling: ceiling(|k| angle_within(&worst, k))
            .ok_or(Failure::Indeterminate("final angle condition failed"))?,
        volume_ceiling: LIMIT,
        design_corners,
        angular_warning: warning,
    })
}

pub(super) fn refine<C: Coefficient + Copy>(
    mut body: TensorBody<C>,
    sketch: &Sketch,
    axial_ratio: &Q,
    locked: Option<(&[ParentGrid], usize)>,
) -> Result<(TensorBody<C>, RefinedSection<C>), Failure> {
    let corners = authored(sketch)?;
    let mut grids = Vec::new();
    for p in &body.parents {
        let cells = spans(p, axial_ratio)?;
        // Count nonempty intervals, not interior control points. They differ
        // for elevated degrees and repeated authored knots.
        let [a, b, z] = p
            .knots
            .each_ref()
            .map(|k| k.windows(2).filter(|w| w[0] != w[1]).count());
        if z != 1 || cells.len() != a * b {
            return Err(Failure::Indeterminate(
                "expected one initial height interval",
            ));
        }
        grids.push(Grid {
            shape: [a, b],
            cells,
        });
    }
    let mut report = assess(&body, &grids, &corners, locked)?;
    let coarse = body.clone();
    for (p, g) in body.parents.iter_mut().zip(&report.grids) {
        insert(p, g, report.axial)?;
    }
    report.volume_ceiling = verify(&body, report.after, axial_ratio)?;
    Ok((coarse, RefinedSection { body, report }))
}

/// Re-audit the tensor result, not a per-cell prediction. Also used in
/// world coordinates once the planner has chosen a storable winner.
pub(super) fn verify<C: Coefficient + Copy>(
    body: &TensorBody<C>,
    after: usize,
    axial_ratio: &Q,
) -> Result<usize, Failure> {
    let mut volume = 1;
    for p in &body.parents {
        for (span, c) in spans(p, axial_ratio)?.iter().enumerate() {
            if !c.fits([1; 3], volume) {
                let bound =
                    ceiling(|k| c.fits([1; 3], k)).ok_or_else(|| Failure::UncertifiedVolume {
                        parent: p.id.clone(),
                        span,
                    })?;
                volume = volume.max(bound);
            }
        }
    }
    let actual = body
        .validate_structure()
        .map_err(|e| Failure::Audit(e.into()))?;
    body.validate_interface_orientation()
        .map_err(|e| Failure::Audit(e.into()))?;
    if actual.spans != after {
        return Err(Failure::Indeterminate("refinement count mismatch"));
    }
    Ok(volume)
}

/// Refine the L1 candidate without changing dispatch, editing a stored body,
/// accepting analysis, or making a claim about alternative arrangements.
pub fn refined_section(recipe: &Json) -> Result<RefinedSection, Failure> {
    let sketch =
        curved_skeleton::separated_section(recipe).map_err(|e| Failure::Section(e.into()))?;
    refined_sketch(sketch)
}

pub(super) fn refined_sketch(sketch: Sketch) -> Result<RefinedSection, Failure> {
    weighted(sketch, false, false)
}
pub(super) fn weighted<C: Coefficient + Copy>(
    sketch: Sketch,
    align: bool,
    column: bool,
) -> Result<RefinedSection<C>, Failure> {
    let section =
        super::weighted_sketch(sketch.clone(), align, column).map_err(Failure::Section)?;
    complete(&sketch, section)
}

/// Strict planar witness for a transient, shared height wall.
/// It is not a physical P1 refinement or a publishable result.
pub(super) fn trial<C: Coefficient + Copy>(sketch: Sketch) -> Result<TensorBody<C>, String> {
    let height = sketch.height.clone();
    let mut body = super::weighted_sketch::<C>(sketch.clone(), false, true)
        .or_else(|first| {
            if first.contains(crate::exact::section_bound::STORAGE_WIDE) {
                super::propose::<C>(sketch, false, super::Layout::LocalGauge).map_err(|_| first)
            } else {
                Err(first)
            }
        })?
        .witness;
    lift(&mut body, &height).map_err(|e| format!("lift of temporary wall: {e:?}"))?;
    Ok(body)
}

// Keep successful layouts and every boundary clock, including reflected
// witnesses. A compact gauge cannot satisfy a prescribed weight alignment.
pub(super) fn local_gauge<C: Coefficient + Copy>(sketch: &Sketch) -> Option<RefinedSection<C>> {
    let s = super::propose::<C>(sketch.clone(), false, super::Layout::LocalGauge).ok()?;
    complete(sketch, s).ok()
}

fn complete<C: Coefficient + Copy>(
    sketch: &Sketch,
    section: super::RegularSection<C>,
) -> Result<RefinedSection<C>, Failure> {
    let body = raised(sketch, section)?;
    refine(body, sketch, &Q::one(), None).map(|(_, certified)| certified)
}

fn raised<C: Coefficient + Copy>(
    sketch: &Sketch,
    section: super::RegularSection<C>,
) -> Result<TensorBody<C>, Failure> {
    let mut body = section.witness;
    lift(&mut body, &sketch.height)?;
    Ok(body)
}

// A strictly oriented temporary sector can still fail after its
// incident arc is put back. Only that outcome enables another choice
// of sector corners. Keep the ordinary grid retry independent.
#[derive(Default, Clone, Copy)]
pub(super) struct Attempts {
    pub(super) used: bool,
    pub(super) stations: bool,
    pub(super) alternate: bool,
}

/// A valid planar witness may lack a dyadic P1 grid in its temporary
/// shape. Only the transition builder can use that intermediate body.
/// Mark it for a full retry if any restored span fails certification.
pub(super) fn provisional<C: Coefficient + Copy>(
    sketch: &Sketch,
    trial: &mut Attempts,
) -> Result<TensorBody<C>, Failure> {
    let layout = if trial.alternate {
        super::Layout::LocalGauge
    } else {
        super::Layout::Stations
    };
    if let Some(body) =
        super::spokes::plan::<C>(sketch, layout).and_then(|s| raised(sketch, s).ok())
    {
        trial.stations = true;
        trial.used = true;
        return Ok(body);
    }
    let s = super::weighted_sketch::<C>(sketch.clone(), false, true).map_err(Failure::Section)?;
    let body = raised(sketch, s)?;
    match refine(body.clone(), sketch, &Q::one(), None) {
        Ok((_, certified)) => Ok(certified.body),
        Err(Failure::NoDyadicGrid) => {
            trial.used = true;
            Ok(body)
        }
        Err(other) => Err(other),
    }
}

// A strict quadrilateral incident to an acute material corner has
// opening at most that of the corner. Even optimal axial scaling cannot
// improve its minimum condition number beyond the angular bound in assess.
// Use the same oriented endpoint tangents. Ignore zero determinants here:
// collinear control rays alone do not distinguish zero from a full turn.
pub(super) fn resolvable_corners(sketch: &Sketch) -> bool {
    authored(sketch).is_ok_and(|corners| corners.values().all(|s| angle_within(s, LIMIT)))
}

// Fallback proposals for a section rejected by the normal planner.
// Keep the original refusal if no full certificate can be produced.
pub(super) fn additional_cuts<C: Coefficient + Copy>(
    sketch: &Sketch,
    align: bool,
) -> Option<RefinedSection<C>> {
    // A compact fan can restore an otherwise unrepresentable chart.
    // Retry an intact, simply connected section before tiling it.
    if sketch.operations.is_empty() {
        if let Ok(s) = super::propose::<C>(sketch.clone(), align, super::Layout::Alternate) {
            if let Ok(certificate) = complete(sketch, s) {
                return Some(certificate);
            }
        }
    }
    let (cs, rev) = super::sections(sketch).ok()?;
    let normals = || super::search::normals(&cs);
    let mesh = [true, false]
        .into_iter()
        .map(|rank| super::search::tiled(&cs, &rev, rank));
    for input in std::iter::once_with(normals).chain(mesh).flatten() {
        let Ok(section) =
            super::candidate::<C>(sketch, &rev, &input, align, super::Layout::Alternate)
        else {
            continue;
        };
        if !planar_angles(section.unit_prism()) {
            continue;
        }
        if let Ok(certificate) = complete(sketch, section) {
            return Some(certificate);
        }
    }
    None
}
