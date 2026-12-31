//! Bounded search, single L1 closure and P1 certificate. No recipe dispatch.
mod bridges;
pub use bridges::bridge_inventory;
mod curves;
mod frame;
mod host;
mod incidence;
mod normals;
mod tiles;
pub(super) use normals::normals;
pub(super) use tiles::tilings;
mod mobile;
mod replay;
use super::{
    quality::{self, Failure, Level, RefinedSection, Report},
    *,
};
use crate::sketch_corner_supports::{self, Support};
pub(crate) use replay::policy;
pub use replay::{EditError, Realization};

const SLIDE_BUDGET: usize = 6;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Proposal {
    Original,
    Chord,
    Slide,
    Bridge,
    Host,
    Extension,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stop {
    Exhausted,
    BudgetReached,
}

#[derive(Clone, PartialEq, Eq, Debug)]
pub enum Reject {
    Arrangement(String),
    Reserve,
    Map(Failure),
}

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Trial {
    pub source: Proposal,
    pub variant: usize,
    pub result: Result<Report, Reject>,
}

#[derive(Debug)]
pub struct Selected {
    /// Exact pre-insertion body at the requested height, for restriction audits.
    pub initial: NurbsBody,
    pub refined: RefinedSection,
    pub realization: Realization,
    pub winner: usize,
    pub strict: usize,
    pub trials: Vec<Trial>,
    pub stop: Stop,
}

#[derive(Debug)]
pub enum Refusal {
    Intake(String),
    Unsupported(&'static str),
    Persistence(Failure),
    NoPlan { trials: Vec<Trial>, stop: Stop },
}

fn order(r: &Report, strict: bool) -> (u8, usize, usize, usize, usize) {
    let band = if strict {
        r.level as u8
    } else {
        u8::from(r.level == Level::C)
    };
    (
        band,
        r.after,
        r.grids.len(),
        r.volume_ceiling,
        r.angle_ceiling,
    )
}

struct Search<'a> {
    sketch: &'a Sketch,
    world: &'a Sketch,
    basis: crate::exact::frame::PlanarFrame,
    axial_ratio: Q,
    reverse: &'a [bool],
    charts: chart::Cache,
    supports: Vec<Support>,
    seen: Vec<ArrangementInput>,
    trials: Vec<Trial>,
    capacity_seeds: Vec<usize>,
    winner: Option<(
        usize,
        RefinedSection,
        usize,
        NurbsBody,
        Vec<chart::Factorization>,
    )>,
}

impl<'a> Search<'a> {
    fn new(
        world: &'a Sketch,
        sketch: &'a Sketch,
        basis: crate::exact::frame::PlanarFrame,
        reverse: &'a [bool],
        supports: Vec<Support>,
    ) -> Self {
        Self {
            world,
            // `normalized` maps XY by a positive similarity. Its signed
            // area factor equals squared length scale, also for oblique axes.
            axial_ratio: &world.height * &world.height / &basis.normal()[2],
            basis,
            sketch,
            reverse,
            charts: chart::Cache::default(),
            supports,
            capacity_seeds: vec![],
            seen: vec![],
            trials: vec![],
            winner: None,
        }
    }

    fn evaluate(
        &mut self,
        input: &ArrangementInput,
        locked: Option<&Realization>,
    ) -> Result<(NurbsBody, RefinedSection, Vec<chart::Factorization>), Reject> {
        if curves::present(self.sketch) {
            incidence::validate(input).map_err(|why| Reject::Arrangement(why.into()))?;
        }
        // A locked replay has just one layout. Rebuild its charts independently.
        let reuse = locked.is_none().then_some(&mut self.charts);
        let plan = attempt(
            self.sketch,
            self.reverse,
            input,
            reuse,
            locked.map(|r| r.charts.as_slice()),
        )
        .map_err(Reject::Arrangement)?;
        let capacity = |b: &NurbsBody| {
            sketch_corner_supports::capacity_controls(
                &self.supports,
                sketch_corner_supports::SUPPORT_GRID,
                b.parents.iter().flat_map(|p| &p.controls),
            )
        };
        if !capacity(&plan.witness) {
            return Err(Reject::Reserve);
        }
        let (initial, mut section) = quality::refine(
            plan.witness,
            self.sketch,
            &self.axial_ratio,
            locked.map(|r| (r.grids.as_slice(), r.axial)),
        )
        .map_err(Reject::Map)?;
        if section.report.before != section.report.after && !capacity(&section.body) {
            return Err(Reject::Reserve);
        }
        for point in &mut section.report.design_corners {
            let [x, y, _] = self.basis.point(point);
            *point = [x, y];
        }
        Ok((initial, section, plan.charts))
    }

    fn offer(
        &mut self,
        source: Proposal,
        variant: usize,
        input: Result<ArrangementInput, &'static str>,
    ) {
        let index = self.trials.len();
        let result = match input {
            Err(e) => Err(Reject::Arrangement(e.into())),
            Ok(value) => {
                if self.seen.contains(&value) {
                    return;
                }
                let result = self
                    .evaluate(&value, None)
                    .map(|(initial, section, charts)| {
                        let r = section.report.clone();
                        if self.winner.as_ref().is_none_or(|(_, s, _, _, _)| {
                            order(&r, false) < order(&s.report, false)
                        }) {
                            self.winner = Some((index, section, self.seen.len(), initial, charts));
                        }
                        r
                    });
                if matches!(result, Err(Reject::Reserve)) {
                    self.capacity_seeds.push(self.seen.len());
                }
                self.seen.push(value);
                result
            }
        };
        self.trials.push(Trial {
            source,
            variant,
            result,
        });
    }

    fn restore(
        &self,
        initial: &mut NurbsBody,
        refined: &mut RefinedSection,
    ) -> Result<(), Failure> {
        // A storage failure is not a geometric vote against a candidate.
        // Never silently switch to a different arrangement on overflow.
        frame::restore(&self.basis, &self.world.height, initial)?;
        if refined.report.before == refined.report.after {
            refined.body = initial.clone();
        } else {
            initial
                .validate_structure()
                .and_then(|_| initial.validate_interface_orientation())
                .map_err(|e| Failure::Audit(e.into()))?;
            frame::restore(&self.basis, &self.world.height, &mut refined.body)?;
        }
        let measured = quality::verify(&refined.body, refined.report.after, &Q::one())?;
        if measured != refined.report.volume_ceiling {
            return Err(Failure::Indeterminate(
                "world and local certificates disagree",
            ));
        }
        Ok(())
    }

    fn finish(mut self, stop: Stop) -> Result<Selected, Refusal> {
        let Some((winner, mut refined, layout, mut initial, charts)) = self.winner.take() else {
            return Err(Refusal::NoPlan {
                trials: self.trials,
                stop,
            });
        };
        self.restore(&mut initial, &mut refined)
            .map_err(Refusal::Persistence)?;
        let realization = Realization::capture(
            self.sketch,
            self.seen.swap_remove(layout),
            self.trials[winner].source,
            &refined.report,
            charts,
        );
        let strict = self
            .trials
            .iter()
            .enumerate()
            .filter_map(|(i, t)| t.result.as_ref().ok().map(|r| (order(r, true), i)))
            .min()
            .map(|(_, i)| i)
            .unwrap_or(winner);
        Ok(Selected {
            realization,
            initial,
            refined,
            winner,
            strict,
            trials: self.trials,
            stop,
        })
    }
}

/// Opt-in comparison. The first L1 solution is never displaced by a search
/// timeout or a slide budget. Like every candidate it must pass D8 and P1.
pub fn plan_section(recipe: &Json) -> Result<Selected, Refusal> {
    plan(recipe, false)
}

/// Include material bridges after the full guarded baseline. Proposals
/// are cuts only: use exactly the same closure, checks and tiebreakers.
pub fn plan_with_bridges(recipe: &Json) -> Result<Selected, Refusal> {
    plan(recipe, true)
}

fn plan(recipe: &Json, include_bridges: bool) -> Result<Selected, Refusal> {
    let world =
        curved_skeleton::separated_section(recipe).map_err(|e| Refusal::Intake(e.into()))?;
    let (sketch, basis) = if include_bridges {
        frame::for_search(&world)
    } else {
        frame::normalized(&world)
    }
    .map_err(Refusal::Unsupported)?;
    let (original, reverse) = sections(&sketch).map_err(Refusal::Intake)?;
    let supports = curves::reserves(&sketch).map_err(Refusal::Unsupported)?;
    let mut search = Search::new(&world, &sketch, basis, &reverse, supports);
    if curves::present(&sketch) {
        return curves::search(search, &original);
    }
    for (source, mode) in [
        (Proposal::Original, cuts::Placement::Rays),
        (Proposal::Chord, cuts::Placement::Chords),
    ] {
        for (i, p) in proposals(&original, mode).enumerate() {
            search.offer(source, i, p);
        }
    }
    let mut stop = slides(&mut search, &original);
    if include_bridges {
        let proposed = bridges::propose(&original, &search.basis, &world.height, &search.supports);
        if proposed.limited {
            stop = Stop::BudgetReached;
        }
        for (i, p) in proposed.layouts.into_iter().enumerate() {
            search.offer(Proposal::Bridge, i, p);
        }
        let job = curved_skeleton::support_job(&sketch).map_err(Refusal::Unsupported)?;
        let mut variant = 0;
        crate::sketch_ring_footprint::through_rings(&job, |rings| {
            search.offer(Proposal::Host, variant, host::cuts(&original, &rings));
            variant += 1;
        });
        if let Some(strips) = cuts::chords::extensions(&original) {
            for (axis, lines) in strips.into_iter().enumerate() {
                search.offer(Proposal::Extension, axis, Ok(with_cuts(&original, lines)));
            }
        } else if let Some(mixed) = proposed.mixed {
            for (axis, input) in mixed.into_iter().enumerate() {
                search.offer(Proposal::Extension, axis, input);
            }
        }
    }
    search.finish(stop)
}

/// Install each contact once on the authored contours, not on the temporary
/// chamber walls. Lines meeting an internal separator are already noded.
fn with_cuts(original: &[Contour], cuts: Vec<cuts::Cut>) -> ArrangementInput {
    let mut contours = original.to_vec();
    let mut installed = BTreeSet::new();
    for line in &cuts {
        for p in [&line.from, &line.to] {
            if installed.insert(p) {
                for c in &mut contours {
                    cuts::chords::install(c, p);
                }
            }
        }
    }
    ArrangementInput {
        contours,
        cuts,
        designated: BTreeSet::new(),
    }
}

fn slides(search: &mut Search<'_>, original: &[Contour]) -> Stop {
    // A fixed candidate budget, not a time limit. The regular variants above
    // always have their own slots. A successful closure still gets slides.
    // Give each near miss a chance. A failed arrangement cannot starve
    // the first closed layout that needs more room at a stock corner.
    let mut seeds: Vec<_> = search.winner.iter().map(|(_, _, i, _, _)| *i).collect();
    seeds.extend(search.capacity_seeds.iter().take(2));
    if seeds.is_empty() {
        seeds.extend(0..search.seen.len().min(2));
    }
    let mut slides = seeds
        .into_iter()
        .map(|i| mobile::candidates(original, &search.seen[i]).into_iter())
        .collect::<Vec<_>>();
    let mut count = 0;
    loop {
        let before = count;
        for p in slides.iter_mut().filter_map(Iterator::next) {
            if count == SLIDE_BUDGET {
                return Stop::BudgetReached;
            }
            search.offer(Proposal::Slide, count, Ok(p));
            count += 1;
        }
        if count == before {
            return Stop::Exhausted;
        }
    }
}
