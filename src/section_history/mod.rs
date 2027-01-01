//! Exact correspondence between a layered section and its history.
//!
//! The section is certified first. Four steps then prove that it holds the
//! material of the history, and no other:
//!
//! 1. every height of the history limits a layer, so that each layer becomes
//!    an ordered list of additions and removals of plane loops;
//! 2. in every block, the history has the declared material;
//! 3. just across every free side of the section, the history is empty;
//! 4. no source curve bounds material anywhere else.
//!
//! A difference can remain only within the tolerance of a source curve. Steps
//! 2 and 3 alone are not enough: they say nothing of a part of the history
//! that does not touch the section.
//!
//! Pieces are read breadth first. A real difference then shows on a large
//! piece; depth first follows the curve down to the tolerance before.

mod piece;

use crate::{
    exact::{
        bezier::{elevate, Q},
        planar::{sub, Point},
        projective::integer_controls,
    },
    json::Json,
    nurbs_body::layered_section::{self, LayeredSectionBody, LayeredSectionInput},
    plane_history::{
        curve::{membership, net, point, segment, within, Control, Curve},
        resolve, HistoryError, PlaneHistory, Program,
    },
    rounded_planar_section::{certify_rounded_planar_section, RoundedPlanarBlock},
};
use num_traits::{One, Zero};
use piece::{covers, Piece, Relation};
use std::{
    collections::{BTreeMap, VecDeque},
    fmt,
};

/// Enough for every qualified part by a factor of more than ten.
pub const DEFAULT_PIECE_BUDGET: usize = 200_000;

#[derive(Clone, Debug, PartialEq)]
pub struct SectionHistoryCertificate {
    /// Pieces read in the blocks, on the outline and on the source curves.
    pub pieces: [usize; 3],
    /// Pieces left undecided because they are smaller than the tolerance.
    pub at_tolerance: [usize; 3],
    /// Largest distance from a source curve to a difference, in millimetres.
    /// See [`PlaneHistory::maximum_tolerance_mm`].
    pub maximum_deviation_mm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SectionHistoryError {
    Section(String),
    History(HistoryError),
    HeightIsNotALayerLimit,
    /// Step 2. `declared` is the material flag of the section.
    MaterialDiffers {
        layer: usize,
        declared: bool,
        near: [f64; 2],
    },
    /// Step 3.
    MaterialAcrossOutline {
        layer: usize,
        near: [f64; 2],
    },
    /// Step 4.
    SeparateMaterial {
        layer: usize,
        near: [f64; 2],
    },
    /// Neither proved nor refuted.
    Undecided {
        budget: usize,
        near: [f64; 2],
    },
}

impl fmt::Display for SectionHistoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Section(reason) => write!(f, "section not certified: {reason}"),
            Self::History(error) => error.fmt(f),
            Self::HeightIsNotALayerLimit => f.write_str("a height of the history is not a layer limit"),
            Self::MaterialDiffers { layer, declared, near: [x, y] } => write!(
                f,
                "layer {layer}: the section declares {} and the history the opposite near ({x:.4}, {y:.4})",
                if *declared { "material" } else { "a void" }
            ),
            Self::MaterialAcrossOutline { layer, near: [x, y] } => write!(
                f,
                "layer {layer}: the history has material just outside the section near ({x:.4}, {y:.4})"
            ),
            Self::SeparateMaterial { layer, near: [x, y] } => write!(
                f,
                "layer {layer}: the history has material apart from the section near ({x:.4}, {y:.4})"
            ),
            Self::Undecided { budget, near: [x, y] } => {
                write!(f, "undecided after {budget} pieces near ({x:.4}, {y:.4})")
            }
        }
    }
}

impl std::error::Error for SectionHistoryError {}

type Result<T> = std::result::Result<T, SectionHistoryError>;
type Membership = Vec<Option<bool>>;

/// A free side, oriented with the section on its left.
struct Side {
    net: [Control; 3],
    piece: Piece,
    /// Source curves that it follows.
    guides: Vec<usize>,
    /// Largest squared tolerance of these curves.
    slack2: Q,
}

struct Check<'a> {
    history: &'a PlaneHistory,
    /// What acts in each layer.
    layers: Vec<Program>,
    curves: Vec<&'a Curve>,
    /// Loop of each curve.
    owner: Vec<usize>,
    loops: usize,
    relative: Q,
    /// Smallest squared size of a source curve.
    least2: Q,
    budget: usize,
    used: usize,
    at_tolerance: usize,
}

/// Certify the section, then its material against a SolidCraft script.
pub fn certify_section_history(
    input: &LayeredSectionInput,
    document: &Json,
    budget: usize,
) -> Result<SectionHistoryCertificate> {
    certify_rounded_planar_section(&input.blocks)
        .map_err(|e| SectionHistoryError::Section(format!("{e:?}")))?;
    correspondence(input, document, budget)
}

/// Build a body that is said to match a history, with the certificate.
pub fn build_from_history(
    input: &LayeredSectionInput,
    document: &Json,
    budget: usize,
) -> std::result::Result<(LayeredSectionBody, SectionHistoryCertificate), Box<dyn std::error::Error>>
{
    // `build` certifies the section itself: do not prove it twice.
    let body = layered_section::build(input)?;
    let certificate = correspondence(input, document, budget)?;
    Ok((body, certificate))
}

/// The four steps, for a section that the caller has certified.
fn correspondence(
    input: &LayeredSectionInput,
    document: &Json,
    budget: usize,
) -> Result<SectionHistoryCertificate> {
    let history = PlaneHistory::read(document).map_err(SectionHistoryError::History)?;
    let columns = input.heights.len().checked_sub(1).filter(|&n| n > 0);
    if input.material.len() != input.blocks.len()
        || input.material.iter().any(|row| Some(row.len()) != columns)
        || input.heights.windows(2).any(|z| z[0] >= z[1])
    {
        return Err(SectionHistoryError::Section(
            "incompatible layer table".into(),
        ));
    }
    if history.heights().any(|h| !input.heights.contains(h)) {
        return Err(SectionHistoryError::HeightIsNotALayerLimit);
    }
    let nets = input
        .blocks
        .iter()
        .map(biquadratic)
        .collect::<std::result::Result<Vec<_>, _>>();
    let nets = nets.map_err(|e| SectionHistoryError::Section(e.into()))?;
    let mut check = Check::new(&history, &input.heights, budget);
    let mut pieces = [0; 3];
    let mut at_tolerance = [0; 3];
    let mut close = |check: &mut Check, step: usize| {
        pieces[step] = std::mem::take(&mut check.used);
        at_tolerance[step] = std::mem::take(&mut check.at_tolerance);
    };
    check.blocks(&nets, &input.material)?;
    close(&mut check, 0);
    let sides = check.outline(&nets)?;
    close(&mut check, 1);
    check.remainder(&sides)?;
    close(&mut check, 2);
    Ok(SectionHistoryCertificate {
        pieces,
        at_tolerance,
        maximum_deviation_mm: history.maximum_tolerance_mm(),
    })
}

/// Raise a block of degree one or two to degree two, without changing it.
fn biquadratic(block: &RoundedPlanarBlock) -> std::result::Result<Vec<Control>, &'static str> {
    let [_, q] = block.degrees;
    if block.degrees.iter().any(|d| !(1..=2).contains(d)) {
        return Err("block degree above two");
    }
    let rows = block.controls.chunks(q + 1).map(|r| elevate(r, 2));
    let rows = rows.collect::<std::result::Result<Vec<_>, _>>()?;
    let columns =
        (0..3).map(|j| elevate(&rows.iter().map(|r| r[j].clone()).collect::<Vec<_>>(), 2));
    let columns = columns.collect::<std::result::Result<Vec<_>, _>>()?;
    let controls: Vec<[Q; 3]> = (0..9).map(|k| columns[k % 3][k / 3].clone()).collect();
    Ok(integer_controls(&controls))
}

/// Free sides: each belongs to one block only.
fn free_sides(nets: &[Vec<Control>]) -> Vec<[Control; 3]> {
    let mut uses: BTreeMap<[Vec<Q>; 2], Vec<[Control; 3]>> = BTreeMap::new();
    for n in nets {
        for side in [[0, 3, 6], [6, 7, 8], [8, 5, 2], [2, 1, 0]] {
            let side = side.map(|i| n[i].clone());
            // Independent of the common factor of the side.
            let scale = &side[0][2] + &side[2][2];
            let ratio = |p: &Control| p.clone().map(|v| Q::new(v, scale.clone()));
            let forward: Vec<Q> = side.iter().flat_map(ratio).collect();
            let back: Vec<Q> = side.iter().rev().flat_map(ratio).collect();
            let mut key = [forward, back];
            key.sort();
            uses.entry(key).or_default().push(side);
        }
    }
    uses.into_values()
        .filter(|u| u.len() == 1)
        .flatten()
        .collect()
}

impl<'a> Check<'a> {
    fn new(history: &'a PlaneHistory, heights: &[Q], budget: usize) -> Self {
        let half = Q::new(1.into(), 2.into());
        let middle = |z: &[Q]| (&z[0] + &z[1]) * &half;
        let owner: Vec<usize> = history.owners().collect();
        let curves = || history.loops().flat_map(|l| history.curves(l));
        let least2 = curves().map(|c| c.size2.clone()).min();
        Self {
            history,
            layers: heights
                .windows(2)
                .map(|z| history.program(&middle(z)))
                .collect(),
            curves: curves().collect(),
            owner,
            loops: history.loops().len(),
            relative: history.relative().clone(),
            least2: least2.unwrap_or_else(Q::zero),
            budget,
            used: 0,
            at_tolerance: 0,
        }
    }

    fn count(&mut self, piece: &Piece) -> Result<()> {
        self.used += 1;
        if self.used > self.budget {
            return Err(SectionHistoryError::Undecided {
                budget: self.budget,
                near: piece.place(),
            });
        }
        Ok(())
    }

    fn material(&self, member: &Membership) -> Vec<Option<bool>> {
        self.layers
            .iter()
            .map(|layer| resolve(layer, member))
            .collect()
    }

    /// Membership of the first point that is clear of the loop's curves. It
    /// holds for a whole piece that no curve of the loop enters.
    fn witness(&self, l: usize, mut points: impl Iterator<Item = Control>) -> Option<bool> {
        points.find_map(|x| membership(self.history.curves(l), &x))
    }

    /// Every point is as near a source curve as the certificate allows, so
    /// the piece can stay undecided. Either the piece meets the curves still
    /// in play and is smaller than their tolerance. Or it meets none, and no
    /// sample is clear of all the curves: a sample is then within 1.81
    /// tolerances of a curve, and an eighth more still makes less than two.
    fn tiny(&self, piece: &Piece, active: &[usize]) -> bool {
        let least = active.iter().map(|&c| &self.curves[c].size2).min();
        least.is_some_and(|s| piece.within_size(s, &self.relative))
            || piece.within_size(&self.least2, &(&self.relative / Q::from_integer(8.into())))
            || self.curves.iter().any(|c| piece.is_at_end(c))
    }

    /// The whole piece is within the tolerance of a curve of a loop whose
    /// membership is not known: no point can tell, and no cut will help.
    fn follows_unknown(&self, piece: &Piece, member: &Membership) -> bool {
        let unknown = (0..self.loops).filter(|&l| member[l].is_none());
        unknown
            .flat_map(|l| self.history.curves(l))
            .any(|c| piece.is_within_tolerance(c))
    }

    fn all(&self) -> Vec<usize> {
        (0..self.curves.len()).collect()
    }

    /// Step 2.
    fn blocks(&mut self, nets: &[Vec<Control>], material: &[Vec<bool>]) -> Result<()> {
        for (net, declared) in nets.iter().zip(material) {
            let start = (
                Piece::patch(net.clone()),
                self.all(),
                vec![None; self.loops],
            );
            let mut queue = VecDeque::from([start]);
            while let Some((piece, mut active, mut member)) = queue.pop_front() {
                self.count(&piece)?;
                active.retain(|&c| piece.relation(self.curves[c]) != Relation::Clear);
                for (l, known) in member.iter_mut().enumerate() {
                    if known.is_none() && active.iter().all(|&c| self.owner[c] != l) {
                        *known = self.witness(l, grid(&piece, &[4, 1, 7, 2, 6, 3, 5]));
                    }
                }
                agree(&self.material(&member), declared, &piece)?;
                if !self.material(&member).contains(&None) {
                    continue;
                }
                // A point can refute, never prove. It finds a thin gap between
                // a curve and a side long before a whole piece does.
                for x in grid(&piece, &[0, 4, 8]) {
                    let at = (0..self.loops).map(|l| self.witness(l, std::iter::once(x.clone())));
                    agree(&self.material(&at.collect()), declared, &piece)?;
                }
                if self.tiny(&piece, &active) || self.follows_unknown(&piece, &member) {
                    self.at_tolerance += 1;
                    continue;
                }
                let halves = piece.halves().into_iter();
                queue.extend(halves.map(|h| (h, active.clone(), member.clone())));
            }
        }
        Ok(())
    }

    /// Curves that are not clear of a piece.
    fn relations(&self, piece: &Piece, active: &[usize]) -> Vec<(usize, Relation)> {
        active
            .iter()
            .map(|&c| (c, piece.relation(self.curves[c])))
            .filter(|(_, r)| *r != Relation::Clear)
            .collect()
    }

    /// Membership just beside a curve piece. `side` is 1 on the left of
    /// travel and -1 on the right.
    fn beside(&self, piece: &Piece, relations: &[(usize, Relation)], side: i64) -> Membership {
        (0..self.loops)
            .map(|l| {
                let own = relations.iter().filter(|(c, _)| self.owner[*c] == l);
                let own: Vec<_> = own.collect();
                if own.iter().any(|(_, r)| *r == Relation::Unknown) {
                    None
                } else if own.is_empty() {
                    self.witness(l, [4, 0, 8].into_iter().map(|u| piece.value(u, 0)))
                } else {
                    let along: Vec<usize> = own.iter().map(|(c, _)| *c).collect();
                    self.step_across(piece, l, &along, side)
                }
            })
            .collect()
    }

    /// Curves of the loop run along the piece. Step across them, by a step
    /// that meets no other curve of the loop.
    fn step_across(&self, piece: &Piece, l: usize, along: &[usize], side: i64) -> Option<bool> {
        let middle = point(&piece.value(4, 0));
        let [a, b] = piece.ends();
        let chord = sub(&b, &a);
        // A short piece needs a long step, to leave the tolerance of its own
        // curve. A long piece needs a short one, to miss the other curves.
        let mut step = Q::new(side.into(), 4.into());
        for _ in 0..12 {
            let y: Point = [
                &middle[0] - &chord[1] * &step,
                &middle[1] + &chord[0] * &step,
            ];
            let end = net([(&y, Q::one()), (&y, Q::one()), (&y, Q::one())]);
            if !along.iter().all(|&c| self.curves[c].off_support(&end[0])) {
                return None;
            }
            let found = membership(self.history.curves(l), &end[0]);
            if found.is_some() {
                // Exact: the gap between the piece and another curve, however
                // thin, is what this step must read.
                let path = Piece::curve(&segment(&middle, &y));
                let mut others =
                    (0..self.curves.len()).filter(|c| self.owner[*c] == l && !along.contains(c));
                if others.all(|c| path.avoids(self.curves[c])) {
                    return found;
                }
            }
            step /= Q::from_integer(4.into());
        }
        None
    }

    /// Step 3. Returns the free sides.
    fn outline(&mut self, nets: &[Vec<Control>]) -> Result<Vec<Side>> {
        let mut sides = Vec::new();
        for net in free_sides(nets) {
            let whole = Piece::curve(&net);
            let mut queue = VecDeque::from([(whole.clone(), self.all())]);
            while let Some((piece, active)) = queue.pop_front() {
                self.count(&piece)?;
                let relations = self.relations(&piece, &active);
                let found = self.material(&self.beside(&piece, &relations, -1));
                if let Some(layer) = solid(&found) {
                    let near = piece.place();
                    return Err(SectionHistoryError::MaterialAcrossOutline { layer, near });
                }
                if !found.contains(&None) {
                    continue;
                }
                let active: Vec<usize> = relations.iter().map(|(c, _)| *c).collect();
                if self.tiny(&piece, &active) {
                    self.at_tolerance += 1;
                    continue;
                }
                queue.extend(piece.halves().into_iter().map(|h| (h, active.clone())));
            }
            let mut guides = self.all();
            guides.retain(|&c| whole.follows_support(self.curves[c]));
            let size2 = guides.iter().map(|&c| &self.curves[c].size2).max();
            let slack2 = size2.map_or_else(Q::zero, |s| s * &self.relative * &self.relative);
            sides.push(Side {
                net,
                piece: whole,
                guides,
                slack2,
            });
        }
        Ok(sides)
    }

    /// Step 4. Every piece of every source curve bounds no material, or lies
    /// in the section, or lies on its outline.
    fn remainder(&mut self, sides: &[Side]) -> Result<()> {
        for source in 0..self.curves.len() {
            let near: Vec<(Piece, usize)> = sides
                .iter()
                .enumerate()
                .map(|(i, s)| (s.piece.clone(), i))
                .collect();
            let start = (Piece::curve(&self.curves[source].net), self.all(), near);
            let mut queue = VecDeque::from([start]);
            while let Some((piece, active, near)) = queue.pop_front() {
                self.count(&piece)?;
                let relations = self.relations(&piece, &active);
                let found =
                    [1, -1].map(|side| self.material(&self.beside(&piece, &relations, side)));
                if found.iter().flatten().all(|m| *m == Some(false)) {
                    continue;
                }
                let near = close_sides(&piece, near, sides);
                if near.is_empty() {
                    if within(sides.iter().map(|s| &s.net), &piece.net[0]) {
                        continue;
                    }
                    if let Some(layer) = found.iter().find_map(|f| solid(f)) {
                        let near = piece.place();
                        return Err(SectionHistoryError::SeparateMaterial { layer, near });
                    }
                } else if near.iter().any(|(_, i)| self.follows(&piece, &sides[*i])) {
                    continue;
                }
                if self.tiny(&piece, &[source]) {
                    self.at_tolerance += 1;
                    continue;
                }
                let active: Vec<usize> = relations.iter().map(|(c, _)| *c).collect();
                let halves = piece.halves().into_iter();
                queue.extend(halves.map(|h| (h, active.clone(), near.clone())));
            }
        }
        Ok(())
    }

    /// The piece lies on the side, within the tolerance. Try every curve that
    /// the side follows, active or not.
    fn follows(&self, piece: &Piece, side: &Side) -> bool {
        side.guides.iter().any(|&c| {
            piece.relation(self.curves[c]) == Relation::Along
                && covers(self.curves[c], &side.piece, piece, &self.relative)
        })
    }
}

/// Points of a patch on a grid of eighths.
fn grid<'p>(piece: &'p Piece, at: &'p [u32]) -> impl Iterator<Item = Control> + 'p {
    at.iter()
        .flat_map(move |&u| at.iter().map(move |&v| piece.value(u, v)))
}

/// First layer that is known to hold material.
fn solid(found: &[Option<bool>]) -> Option<usize> {
    found.iter().position(|m| *m == Some(true))
}

/// No known material contradicts the flags of the section.
fn agree(found: &[Option<bool>], declared: &[bool], piece: &Piece) -> Result<()> {
    let differs = |(m, d): (&Option<bool>, &bool)| m.is_some_and(|m| m != *d);
    match found.iter().zip(declared).position(differs) {
        None => Ok(()),
        Some(layer) => Err(SectionHistoryError::MaterialDiffers {
            layer,
            declared: declared[layer],
            near: piece.place(),
        }),
    }
}

/// Parts of the sides that the piece may touch. A side is cut with the piece:
/// its control triangle would otherwise hide a piece that is near it and does
/// not touch it.
fn close_sides(piece: &Piece, near: Vec<(Piece, usize)>, sides: &[Side]) -> Vec<(Piece, usize)> {
    let most = 2.0 * piece.rough_extent();
    near.into_iter()
        .flat_map(|(part, i)| {
            let parts = if part.rough_extent() <= most {
                vec![part]
            } else {
                part.halves()
            };
            parts.into_iter().map(move |h| (h, i))
        })
        .filter(|(h, i)| !piece.apart(h, &sides[*i].slack2))
        .collect()
}
