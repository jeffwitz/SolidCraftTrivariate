//! Opt-in station sections. Float arrangement candidates must reconstruct
//! the exact oriented boundary chain before they may enter the native body.
mod chart;
mod spokes;
const MAX_CORNERS: usize = 16;
pub(super) use chart::split_diagonal;
pub mod columns;
pub mod quality;
pub mod search;
mod weights;
use super::*;
use crate::{
    curved_skeleton::{self, Sketch},
    exact::vector::Coefficient,
    exact::{planar, section_bound},
    nurbs_body::{NurbsBody, TensorBody},
};
use faces::{Arrangement, Origin};
use num_traits::One;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug)]
pub struct RegularSection<C = i64> {
    witness: TensorBody<C>,
    ratio_bound: Q,
    charts: Vec<chart::Factorization>,
}
impl<C> RegularSection<C> {
    /// The unit-height witness carries the certified planar nets and partial interfaces.
    pub fn unit_prism(&self) -> &TensorBody<C> {
        &self.witness
    }
    /// Upper bound for kappa + 1/kappa, not a sampled maximum.
    pub fn planar_ratio_bound(&self) -> &Q {
        &self.ratio_bound
    }
    pub fn within_limit(&self) -> bool {
        self.ratio_bound <= section_bound::limit()
    }
}
fn unit() -> [Q; 2] {
    [Q::zero(), Q::one()]
}

// A piece carries its original half-edge number until native serialization.
// Synchronize *region domains* on the two sides, not geometric knots.
fn canonical(h: usize, t: &Q) -> Q {
    if h % 2 == 0 {
        t.clone()
    } else {
        Q::one() - t
    }
}
fn subdivide(p: &coons::SidePiece, marks: &BTreeSet<Q>) -> Vec<coons::SidePiece> {
    let [a, b] = &p.fraction;
    let [l, r] = &p.interval;
    let mut t: Vec<_> = marks
        .iter()
        .map(|x| canonical(p.origin, x))
        .filter(|x| a <= x && x <= b)
        .collect();
    t.sort();
    t.windows(2)
        .map(|w| {
            let mut piece = p.clone();
            piece.fraction = [w[0].clone(), w[1].clone()];
            let at = |x: &Q| {
                let dx = (r - l) * (x - a) / (b - a);
                if p.forward {
                    l + dx
                } else {
                    r - dx
                }
            };
            piece.interval = [at(&w[0]), at(&w[1])];
            piece.interval.sort();
            piece
        })
        .collect()
}

fn assemble<C: Coefficient + Copy>(
    sketch: Sketch,
    arr: &Arrangement,
    maps: Vec<CoonsPatch>,
) -> Result<TensorBody<C>, &'static str> {
    let mut breaks: BTreeMap<usize, BTreeSet<Q>> = BTreeMap::new();
    for p in maps.iter().flat_map(|m| &m.layout) {
        for x in &p.fraction {
            breaks
                .entry(p.origin / 2)
                .or_default()
                .insert(canonical(p.origin, x));
        }
    }
    let mut items = vec![];
    let mut patches = vec![];
    let mut ids = BTreeMap::new();
    let mut used = BTreeSet::new();
    for (i, mut m) in maps.into_iter().enumerate() {
        let mut cycle = vec![];
        let mut sides = vec![];
        m.layout = m
            .layout
            .iter()
            .flat_map(|p| subdivide(p, &breaks[&(p.origin / 2)]))
            .collect();
        for p in &mut m.layout {
            let h = p.origin;
            let e = h / 2;
            let mut range = p.fraction.clone().map(|x| canonical(h, &x));
            range.sort();
            let next = ids.len();
            let id = *ids.entry((e, range)).or_insert(next);
            let half = 2 * id + h % 2;
            if !used.insert(half) {
                return Err("repeated section half-edge");
            }
            p.origin = cycle.len();
            cycle.push(half);
            let origin = arr
                .edges
                .get(e)
                .map_or(Origin::Cut, |edge| edge.origin.clone());
            sides.push((vec![], origin));
        }
        let face = faces::Face {
            cycle,
            sides,
            probe: Default::default(),
        };
        items.push(Item {
            face,
            layers: vec![true],
            removed_by: vec![None],
            certified: true,
        });
        patches.push((i, 0, m));
    }
    for ((e, _), i) in ids {
        if arr
            .edges
            .get(e)
            .is_none_or(|edge| matches!(edge.origin, Origin::Cut))
            && (!used.contains(&(2 * i)) || !used.contains(&(2 * i + 1)))
        {
            return Err("unpaired section cut");
        }
    }
    let plan = Planned {
        degree_targets: None,
        sketch,
        faces: items.len(),
        cuts: 0,
        items,
        layers: vec![unit()],
        patches,
        inputs: vec![],
    };
    let body = native::checked_prisms(plan)?;
    body.validate_interface_orientation()?;
    Ok(body)
}

// Winding of the certified endpoint polygons fixes the material side, not
// the sampled probe. A missing, extra or reversed half-edge fails closed.
fn material(arr: &Arrangement, reverse: &[bool]) -> Result<Vec<faces::Face>, &'static str> {
    let mut expected = BTreeSet::new();
    for (e, edge) in arr.edges.iter().enumerate() {
        match edge.origin {
            Origin::Contour { contour, .. } => {
                expected.insert(2 * e + usize::from(reverse[contour]));
            }
            Origin::Cut => expected.extend([2 * e, 2 * e + 1]),
        }
    }
    let mut used = BTreeSet::new();
    let mut out = vec![];
    for f in faces::faces(arr) {
        if f.cycle.iter().all(|h| expected.contains(h)) {
            if !arr.is_simple(&f) || f.cycle.iter().any(|h| !used.insert(*h)) {
                return Err("non-disk section face");
            }
            out.push(f);
        }
    }
    if used != expected {
        return Err("incomplete oriented section boundary");
    }
    Ok(out)
}

fn attempt(
    sketch: &Sketch,
    reverse: &[bool],
    input: &ArrangementInput,
    reuse: Option<&mut chart::Cache>,
    retained: Option<&[chart::Factorization]>,
) -> Result<RegularSection, String> {
    plan_charts(
        sketch,
        reverse,
        input,
        reuse,
        retained,
        None,
        Layout::Regular,
    )
}

// Preserve existing witnesses before proposing a different internal net.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Layout {
    Regular,
    Column,
    Alternate,
    LocalGauge,
    Stations,
}

fn plan_charts<C: Coefficient + Copy>(
    sketch: &Sketch,
    reverse: &[bool],
    input: &ArrangementInput,
    mut reuse: Option<&mut chart::Cache>,
    retained: Option<&[chart::Factorization]>,
    anchor: Option<weights::Anchor>,
    layout: Layout,
) -> Result<RegularSection<C>, String> {
    let mut arr = faces::arrangement(&input.contours, &input.cuts);
    if let Some(mode) = anchor {
        weights::align(&mut arr, mode)?;
    }
    let mut score = Q::zero();
    let mut maps = vec![];
    let mut edge = arr.edges.len();
    let faces = material(&arr, reverse)?;
    if retained.is_some_and(|v| v.len() != faces.len()) {
        return Err("retained face count mismatch".into());
    }
    let mut choices = vec![];
    for (i, face) in faces.iter().enumerate() {
        let (q, charts, how) = match reuse.as_deref_mut() {
            Some(cache) => cache.plan(face, edge),
            None => chart::with_weights::<C>(
                face,
                edge,
                retained.map(|v| v[i]),
                anchor.is_some(),
                layout,
            ),
        }
        .map_err(|why| format!("face {i}: {why}"))?;
        choices.push(how);
        score = score.max(q);
        // Up to one spoke, one core chord and one fan ray per side.
        // A two-corner pair needs one chord and two sets of three spokes.
        edge += (3 * face.sides.len()).max(7);
        maps.extend(charts);
    }
    let witness = assemble(sketch.clone(), &arr, maps)?;
    Ok(RegularSection {
        witness,
        ratio_bound: score,
        charts: choices,
    })
}

/// Construct a strict, simple planar section; report distortion separately.
/// No fallback to a singular chart, a polygonal boundary or another engine.
pub fn regular_section(recipe: &Json) -> Result<RegularSection, String> {
    from_sketch(curved_skeleton::separated_section(recipe)?)
}

fn sections(sketch: &Sketch) -> Result<(Vec<Contour>, Vec<bool>), String> {
    if sketch
        .operations
        .iter()
        .any(|op| op.add || !op.z[0].is_zero() || op.z[1] != sketch.height)
    {
        return Err("station sections require through removals".into());
    }
    let loops =
        std::iter::once(&sketch.outer).chain(sketch.operations.iter().map(|op| &op.contour));
    let mut original = vec![];
    let mut reverse = vec![];
    for (i, l) in loops.enumerate() {
        let c = contour(l);
        let polygon: Vec<_> = c.pieces.iter().map(|p| affine(&p.controls[0])).collect();
        let area = planar::signed_area(&polygon);
        if area.is_zero() {
            return Err("indeterminate section orientation".into());
        }
        reverse.push((area > Q::zero()) != (i == 0));
        original.push(c);
    }
    Ok((original, reverse))
}

fn proposals(
    original: &[Contour],
    placement: cuts::Placement,
) -> impl Iterator<Item = Result<ArrangementInput, &'static str>> + '_ {
    ring_variants()
        .map(|v| (v, None))
        .chain(
            CAP_LAYOUTS
                .iter()
                .map(|&(i, c)| (ring_variants().nth(i).unwrap(), Some(c))),
        )
        .map(move |((a, b, c, d), phase)| {
            let mut contours = original.to_vec();
            let (cuts, designated) = cuts::ring_cuts(&mut contours, a, b, c, d, phase, placement)?;
            Ok(ArrangementInput {
                contours,
                cuts,
                designated,
            })
        })
}

fn from_sketch(sketch: Sketch) -> Result<RegularSection, String> {
    weighted_sketch(sketch, false, false)
}
// Select a common scale using only the certified planar distortion, before
// the single P1 pass. A failed P1 or storage audit never selects a new gauge.
fn candidate<C: Coefficient + Copy>(
    sketch: &Sketch,
    reverse: &[bool],
    input: &ArrangementInput,
    align: bool,
    layout: Layout,
) -> Result<RegularSection<C>, String> {
    use weights::Anchor::*;
    if !align {
        return plan_charts(sketch, reverse, input, None, None, None, layout);
    }
    let mut winner = None;
    let mut failure = String::new();
    for mode in [Mid, Low, High] {
        match plan_charts(sketch, reverse, input, None, None, Some(mode), layout) {
            Ok(s) => {
                if winner
                    .as_ref()
                    .is_none_or(|b: &RegularSection<C>| s.ratio_bound < b.ratio_bound)
                {
                    winner = Some(s)
                }
            }
            Err(e) => failure = e,
        }
    }
    winner.ok_or(failure)
}
fn collars(
    original: &[Contour],
) -> impl Iterator<Item = Result<ArrangementInput, &'static str>> + '_ {
    cuts::collar::frames(original)
        .into_iter()
        .flat_map(move |frame| {
            ring_variants()
                .filter(|v| !v.2)
                .map(move |(outward, junctions, _, dyadic)| {
                    let (contours, cuts) = frame.plan(original, outward, junctions, dyadic)?;
                    Ok(ArrangementInput {
                        contours,
                        cuts,
                        designated: Default::default(),
                    })
                })
        })
}
fn chambers(original: &[Contour]) -> impl Iterator<Item = Result<ArrangementInput, &'static str>> {
    cuts::chambers::layouts(original)
        .into_iter()
        .flat_map(|(base, chord)| {
            ring_variants()
                .filter(|v| !v.2)
                .map(move |(from_hole, junctions, _, dyadic)| {
                    let mut contours = base.clone();
                    let (cuts, designated) = cuts::finish_ring(
                        &mut contours,
                        vec![chord.clone()],
                        from_hole,
                        junctions,
                        dyadic,
                        None,
                        cuts::Placement::Rays,
                    )?;
                    Ok(ArrangementInput {
                        contours,
                        cuts,
                        designated,
                    })
                })
        })
}
fn weighted_sketch<C: Coefficient + Copy>(
    sketch: Sketch,
    align: bool,
    column: bool,
) -> Result<RegularSection<C>, String> {
    let layout = if column {
        Layout::Column
    } else {
        Layout::Regular
    };
    propose(sketch, align, layout)
}

fn propose<C: Coefficient + Copy>(
    sketch: Sketch,
    align: bool,
    layout: Layout,
) -> Result<RegularSection<C>, String> {
    let column = layout != Layout::Regular;
    let (original, reverse) = sections(&sketch)?;
    let mut seen = vec![];
    let mut refusal = None;
    let mut best: Option<RegularSection<C>> = None;
    let extra = column
        .then_some(&original)
        .into_iter()
        .flat_map(|c| chambers(c).chain(collars(c)));
    let oblique =
        column && original.len() > 2 && original[0].pieces.iter().all(|p| p.controls.len() == 2);
    let initial = proposals(&original, cuts::Placement::Rays).map(|p| (p, false, false));
    // Oblique cuts can leave short, highly anisotropic spans. Rank all
    // such candidates by certified planar distortion before the single P1.
    let projected = oblique
        .then_some(&original)
        .into_iter()
        .flat_map(|cs| {
            [cuts::Placement::Projected, cuts::Placement::Diagonal]
                .into_iter()
                .flat_map(move |mode| proposals(cs, mode))
        })
        .map(|p| (p, true, true));
    for (proposal, separator, rank) in initial
        .chain(extra.map(|p| (p, true, false)))
        .chain(projected)
    {
        let input = match proposal {
            Ok(input) => input,
            Err(e) => {
                refusal.get_or_insert(e.to_owned());
                continue;
            }
        };
        if seen.contains(&input) {
            continue;
        }
        match candidate::<C>(&sketch, &reverse, &input, align, layout) {
            Ok(s) if separator && !quality::planar_angles(s.unit_prism()) => {
                refusal.get_or_insert("uncertified separator angle".to_string());
            }
            Ok(s) if !rank && s.within_limit() => return Ok(s),
            Ok(s) => {
                if best.as_ref().is_none_or(|b| s.ratio_bound < b.ratio_bound) {
                    best = Some(s)
                }
            }
            Err(e) => {
                if refusal.is_none() || e.starts_with("face ") {
                    refusal = Some(e)
                }
            }
        }
        seen.push(input);
    }
    // A nonconvex opening need not admit a four-corner ring with
    // another opening in the same section. Open the holes directly
    // along their extreme supports, preserving all prior solutions.
    if column && best.is_none() && cuts::has_inner_recess(&original) {
        for mirror in [false, true] {
            let mut contours = original.clone();
            let Ok(cuts) = cuts::cuts(&mut contours, mirror) else {
                continue;
            };
            let input = ArrangementInput {
                contours,
                cuts,
                designated: Default::default(),
            };
            if let Ok(s) = candidate(&sketch, &reverse, &input, align, layout) {
                if quality::planar_angles(s.unit_prism())
                    && best.as_ref().is_none_or(|b| s.ratio_bound < b.ratio_bound)
                {
                    best = Some(s);
                }
            }
        }
    }
    // A concave span need not end in a reflex corner. Extending its
    // tangents can duplicate a boundary edge. A single loop already
    // bounds a disk, so also try its intact chain if no layout survived.
    // Keep every existing successful partition and the same face audit.
    if best.is_none()
        && original.len() == 1
        && original[0].pieces.iter().any(|p| p.controls.len() > 2)
    {
        let intact = ArrangementInput {
            contours: original,
            cuts: vec![],
            designated: Default::default(),
        };
        return candidate(&sketch, &reverse, &intact, align, layout);
    }
    best.ok_or_else(|| refusal.unwrap_or_else(|| "no section arrangement".into()))
}
