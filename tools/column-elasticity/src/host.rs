//! What an analysis application needs: volumes from a saved history, their
//! exposed surfaces, a solve under supports and loads, and the field at a point.
//! Lengths in mm, stresses in MPa, forces in N.
use super::*;
pub use solve::{Cap, Conditions, Surface, WallLoad};
mod walls;
pub use walls::Wall;

/// An error as text, for a caller on another thread.
pub type Answer<T> = std::result::Result<T, String>;
fn text<T>(r: Result<T>) -> Answer<T> {
    r.map_err(|e| e.to_string())
}

pub struct Volumes {
    pub(crate) body: WideNurbsBody,
    /// Contacts displaced within the declared budget by the construction.
    pub displaced: usize,
    /// Input profile enclosure in physical mm. Independent of contacts.
    pub profile_bound_mm: Option<String>,
}

/// One exposed horizontal cap of one volume.
#[derive(Clone, Debug)]
pub struct Exposed {
    pub cap: Cap,
    /// A point inside the cap.
    pub point: [f64; 3],
    /// The design operations that own it.
    pub operations: Vec<String>,
}

/// Split an analysis copy along either tangent of an exterior parent
/// region. Keys are (original region index, local tangent). Perform every
/// check before replacing the cover, and never touch parents or interfaces.
pub fn split_windows(
    body: &mut WideNurbsBody,
    mut cuts: BTreeMap<(usize, usize), Vec<solidcraft_trivariate::constraint_system::Ratio>>,
) -> Answer<()> {
    if cuts.is_empty() {
        return Ok(());
    }
    // Bound the *product* of the two knot counts, not only the memory
    // occupied by the input station lists. Existing windows are free.
    const MAX_ADDED_WINDOWS: usize = 1 << 18;
    let mut remaining = MAX_ADDED_WINDOWS;
    let mut regions = vec![];
    for (i, w) in body.boundary_regions.iter().enumerate() {
        let mut lines = w.region.domain.map(|ends| ends.to_vec());
        for (axis, line) in lines.iter_mut().enumerate() {
            if let Some(stations) = cuts.remove(&(i, axis)) {
                let [a, b] = w.region.domain[axis].map(q);
                if stations.iter().any(|&t| q(t) <= a || q(t) >= b) {
                    return Err("invalid wall cut".into());
                }
                line.extend(stations);
                line.sort_by_key(|&t| q(t));
                line.dedup();
            }
        }
        remaining = (lines[0].len() - 1)
            .checked_mul(lines[1].len() - 1)
            .and_then(|n| remaining.checked_sub(n - 1))
            .ok_or("boundary window budget")?;
        for u in lines[0].windows(2) {
            for v in lines[1].windows(2) {
                let mut piece = w.clone();
                piece.region.domain = [[u[0], u[1]], [v[0], v[1]]];
                regions.push(piece);
            }
        }
    }
    if !cuts.is_empty() {
        return Err("unknown boundary region".into());
    }
    body.boundary_regions = regions;
    Ok(())
}

impl Volumes {
    /// Rebuild the design before any host seam is applied.
    pub fn with_floor_round(
        mut self,
        edit: &solidcraft_trivariate::section_patches::floor_history::FloorRound,
    ) -> Answer<Self> {
        self.body = edit.apply(&self.body)?;
        Ok(self)
    }
    /// `history` is the result of `timeline.export_script`.
    pub fn build(history: &str) -> Answer<Volumes> {
        Self::build_traced(history).map(|(volumes, _)| volumes)
    }

    /// Reconstruct and place a full history using the companion policy.
    /// A named host seam may only refine the exposed region cover.
    pub fn from_plan(
        plan: solidcraft_trivariate::section_patches::solidcraft_columns::Construction,
        seams: impl FnOnce(
            solidcraft_trivariate::section_patches::solidcraft_columns::ColumnFrame,
            &Self,
        ) -> Answer<
            BTreeMap<usize, Vec<solidcraft_trivariate::constraint_system::Ratio>>,
        >,
    ) -> Answer<solidcraft_trivariate::section_patches::solidcraft_columns::GeometryReview> {
        plan.analysis(|cell, displaced, frame, finish| {
            let source = Self {
                body: cell.body,
                displaced,
                profile_bound_mm: cell.profile_bound_mm.map(|v| v.to_string()),
            };
            source.place(frame, finish, |v| seams(frame, v))
        })
    }

    /// Retain the certified contact enclosures for a host that performs an
    /// independent boundary comparison. The strict solver still refuses
    /// displacement, even if the caller drops the records.
    pub fn build_traced(
        history: &str,
    ) -> Answer<(
        Volumes,
        Vec<solidcraft_trivariate::section_patches::columns::Contact>,
    )> {
        let recipe = parse(history).map_err(|e| e.to_string())?;
        let (answer, contacts) =
            solidcraft_trivariate::section_patches::columns::placed_cells_wide(&recipe, None)
                .map_err(|e| e.to_string())?;
        let volumes = Volumes {
            body: answer.body,
            displaced: contacts.len(),
            profile_bound_mm: answer.profile_bound_mm.map(|v| v.to_string()),
        };
        Ok((volumes, contacts))
    }

    /// Finish seam transfer in the construction frame before restoring
    /// the world coordinates for the fully spatial parent solver.
    pub fn into_world(
        mut self,
        frame: solidcraft_trivariate::section_patches::solidcraft_columns::ColumnFrame,
    ) -> WideNurbsBody {
        frame.restore(&mut self.body);
        self.body
    }

    /// Use the same terminal construction as a SolidCraft companion.
    /// Sharp seam indices can only survive a compact edit that kept
    /// the named side and its original trace parameter.
    pub fn place(
        self,
        frame: solidcraft_trivariate::section_patches::solidcraft_columns::ColumnFrame,
        finish: Option<&solidcraft_trivariate::section_patches::floor_history::FloorRound>,
        seams: impl FnOnce(
            &Self,
        ) -> Answer<
            BTreeMap<usize, Vec<solidcraft_trivariate::constraint_system::Ratio>>,
        >,
    ) -> Answer<solidcraft_trivariate::section_patches::solidcraft_columns::Placement> {
        use solidcraft_trivariate::section_patches::solidcraft_columns::{FinishRoute, Placement};
        let Some(edit) = finish else {
            let cuts = seams(&self)?;
            return Placement::columns(self.with_wall_cuts(cuts)?.body, frame, None);
        };
        let mut placed = Placement::columns(self.body.clone(), frame, Some(edit))?;
        if placed.route == FinishRoute::Layers {
            // The new region cover must be bound on the finished body.
            return Ok(placed);
        }
        let cuts = seams(&self)?;
        for &i in cuts.keys() {
            let old = self
                .body
                .boundary_regions
                .get(i)
                .ok_or("missing source seam")?;
            let new = placed
                .body
                .boundary_regions
                .get(i)
                .ok_or("missing finished seam")?;
            let (a, b) = (&old.region, &new.region);
            if old.lineage != new.lineage
                || a.parent_id != b.parent_id
                || a.axis != b.axis
                || a.upper != b.upper
                || a.domain[0] != b.domain[0]
            {
                return Err("finish changed the identity or domain of a host seam".into());
            }
        }
        placed.body = Self {
            body: placed.body,
            displaced: self.displaced,
            profile_bound_mm: self.profile_bound_mm,
        }
        .with_wall_cuts(cuts)?
        .body;
        Ok(placed)
    }

    /// Native geometry for analysis adapters. Never serialize the analysis
    /// windows as a change to the design or its parent volumes.
    pub fn body(&self) -> &WideNurbsBody {
        &self.body
    }

    /// Refine only the boundary windows of this disposable analysis view.
    /// Input keys are region indices before the split. Restrict in the
    /// original parent coordinates so both ends use the very same station.
    pub fn with_wall_cuts(
        mut self,
        cuts: BTreeMap<usize, Vec<solidcraft_trivariate::constraint_system::Ratio>>,
    ) -> Answer<Self> {
        if cuts.keys().any(|&i| {
            self.body
                .boundary_regions
                .get(i)
                .is_some_and(|r| r.region.axis >= 2)
        }) {
            return Err("vertical seams require a side wall".into());
        }
        split_windows(
            &mut self.body,
            cuts.into_iter().map(|(i, x)| ((i, 0), x)).collect(),
        )?;
        Ok(self)
    }

    pub fn count(&self) -> usize {
        self.body.parents.len()
    }

    pub fn caps(&self) -> Answer<Vec<Exposed>> {
        text(self.exposed())
    }

    fn exposed(&self) -> Result<Vec<Exposed>> {
        let cells = plan(&self.body, 3, f64::MAX)?;
        let mut out = vec![];
        for w in &self.body.boundary_regions {
            let r = &w.region;
            if r.axis != 2 {
                continue;
            }
            if !r
                .domain
                .iter()
                .all(|d| q(d[0]) == int(0) && q(d[1]) == int(1))
            {
                return Err("partial cap needs a restricted load".into());
            }
            let cell = cells
                .iter()
                .find(|c| self.body.parents[c.parent].id == r.parent_id)
                .ok_or("lost cap parent")?;
            let [x, y] = cubic::centre(cell)?;
            let operations = match w.lineage.field("operation_id") {
                Ok(op) => vec![op.text()?.to_owned()],
                Err(_) => w
                    .lineage
                    .field("operation_ids")?
                    .items()?
                    .iter()
                    .map(|x| x.text().map(str::to_owned))
                    .collect::<std::result::Result<_, _>>()?,
            };
            out.push(Exposed {
                cap: (cell.parent, r.upper),
                point: [x, y, real(&cell.z[usize::from(r.upper)])],
                operations,
            });
        }
        Ok(out)
    }

    /// Compute the actual integration measures before assigning any total force.
    pub fn prepare(&self, h: f64, loaded: BTreeSet<Cap>, resolve: bool) -> Answer<Prepared> {
        if loaded.is_empty() {
            return Err("expected loaded caps".into());
        }
        self.prepare_surfaces(h, loaded, resolve)
    }
    /// Wall and body loads are assigned after the native area checks.
    pub fn prepare_surfaces(
        &self,
        h: f64,
        loaded: BTreeSet<Cap>,
        resolve: bool,
    ) -> Answer<Prepared> {
        text(self.prepare_inner(h, loaded, resolve))
    }

    /// Reassemble from the same boundary incidences, after the host has
    /// resolved and checked its named restraints against the first pass.
    pub fn refine_edges(
        &self,
        first: Prepared,
        clamps: &BTreeSet<Surface>,
        reentrant: bool,
    ) -> Answer<Prepared> {
        let mut targets = edge_targets::Targets {
            caps: BTreeSet::new(),
            walls: vec![],
            reentrant,
        };
        for id in clamps {
            match *id {
                Surface::Cap(c) => {
                    if !first.exposed.contains(&c) {
                        return Err("missing exposed clamp cap".into());
                    }
                    targets.caps.insert(c);
                }
                Surface::Wall(j) => {
                    let &(i, s, r) = first
                        .measures
                        .locations
                        .get(j)
                        .ok_or("missing clamp wall")?;
                    let wall = &first.measures.walls[j];
                    if !wall.aligned {
                        return Err("partial clamp trace".into());
                    }
                    targets.walls.push((i, s, r, wall.z.clone()));
                }
            }
        }
        let h = first.h;
        let old = first.measures.locations;
        let loaded = first.loaded;
        let exposed = first.exposed;
        drop(first.assembly);
        let assembly = text(solve::prepare(
            &self.body,
            h,
            &BTreeSet::new(),
            true,
            None,
            shoulder::Mode::Local(&targets),
        ))?;
        let measures = text(Measures::from_assembly(&self.body, &assembly))?;
        if old != measures.locations {
            return Err("boundary ownership changed".into());
        }
        Ok(Prepared {
            assembly,
            loaded,
            exposed,
            measures,
            h,
        })
    }

    fn prepare_inner(&self, h: f64, loaded: BTreeSet<Cap>, resolve: bool) -> Result<Prepared> {
        if self.displaced != 0 {
            return Err("displaced contacts need separate host validation".into());
        }
        let caps = self.exposed()?;
        let exposed: BTreeSet<_> = caps.iter().map(|e| e.cap).collect();
        if !loaded.is_subset(&exposed) {
            return Err("expected complete exposed loaded caps".into());
        }
        if resolve {
            let levels: BTreeSet<_> = caps
                .iter()
                .filter(|e| loaded.contains(&e.cap))
                .map(|e| e.point[2].to_bits())
                .collect();
            if loaded.iter().any(|c| !c.1) || levels.len() != 1 {
                return Err("step grading requires one upper load level".into());
            }
        }
        let graded = faces::Faces {
            fixed: BTreeSet::new(),
            loaded: loaded.iter().filter(|c| c.1).map(|c| c.0).collect(),
            pressure: 1.,
        };
        let (marked, mode) = if resolve {
            (graded.footprint(&self.body)?, shoulder::Mode::Both)
        } else {
            (BTreeSet::new(), shoulder::Mode::Uniform)
        };

        let assembly = solve::prepare(&self.body, h, &marked, true, Some(&graded), mode)?;
        let measures = Measures::from_assembly(&self.body, &assembly)?;
        Ok(Prepared {
            assembly,
            loaded,
            exposed,
            measures,
            h,
        })
    }
}

mod measures;
pub use measures::{Measures, Section};
pub struct Prepared {
    assembly: solve::Assembly,
    loaded: BTreeSet<Cap>,
    exposed: BTreeSet<Cap>,
    measures: Measures,
    h: f64,
}
impl Prepared {
    pub fn measures(&self) -> &Measures {
        &self.measures
    }
    pub fn solve(self, young: f64, poisson: f64, conditions: &Conditions) -> Answer<Field> {
        text(self.solved(young, poisson, conditions))
    }

    fn solved(self, young: f64, poisson: f64, conditions: &Conditions) -> Result<Field> {
        conditions.validate(&self.measures.walls, &self.exposed)?;
        if (conditions.clamped.is_empty() && conditions.supports.is_empty())
            || !conditions.clamped.is_subset(&self.exposed)
            || !conditions.clamped.is_disjoint(&self.loaded)
            || conditions.traction.keys().copied().collect::<BTreeSet<_>>() != self.loaded
            || !conditions
                .traction
                .values()
                .flatten()
                .all(|v| v.is_finite())
        {
            return Err(
                "loads and clamps must match distinct exposed caps of this assembly".into(),
            );
        }
        let h = self.h;
        if !(young > 0. && young.is_finite() && poisson > -1. && poisson < 0.5) {
            return Err("expected a positive modulus and a ratio between -1 and 1/2".into());
        }
        let lame = [
            young / 2. / (1. + poisson),
            young * poisson / (1. + poisson) / (1. - 2. * poisson),
        ];
        let field = self
            .assembly
            .finish_with(Some(conditions), lame, &self.measures.walls)?;
        let bounds = field.patches.iter().map(|p| p.bounds()).collect::<Vec<_>>();
        Ok(Field { field, bounds, h })
    }
}

pub struct Field {
    field: adaptive::Field,
    bounds: Vec<[[f64; 2]; 2]>,
    h: f64,
}

/// Displacement (mm) and stress xx, yy, zz, xy, xz, yz (MPa).
pub type Read = ([f64; 3], [f64; 6]);

impl Field {
    pub fn unknowns(&self) -> usize {
        self.field.solution.displacement.len()
    }
    /// Tensor knot spans in each active volume and height interval. Shared
    /// trace quadrature subdivisions and display triangles are not counted.
    pub fn spans(&self) -> usize {
        self.field
            .cells
            .iter()
            .zip(&self.field.patches)
            .map(|(c, p)| {
                let z = [real(&c.z[0]), real(&c.z[1])];
                let nz: usize = self
                    .field
                    .slabs
                    .iter()
                    .filter(|l| z[0] <= l.z[0] && l.z[1] <= z[1])
                    .map(|l| l.n)
                    .sum();
                p.n[0] * p.n[1] * nz
            })
            .sum()
    }
    pub fn spacing(&self) -> f64 {
        self.h
    }
    /// Half the work of external loads and imposed motions, N mm.
    pub fn strain_energy(&self) -> f64 {
        self.field.solution.work / 2.
    }
    pub fn volume(&self) -> f64 {
        self.field.solution.volume
    }
    pub fn applied(&self) -> [f64; 3] {
        self.field.solution.applied
    }
    pub fn reactions(&self) -> &[(Surface, [f64; 3])] {
        &self.field.solution.reactions
    }

    /// The field at the nearest material point within `reach` of `x`.
    /// Facets of a host triangulation lie a chord off the round walls.
    pub fn at(&self, x: [f64; 3], reach: f64) -> Option<Read> {
        let mut best: Option<(f64, usize, [f64; 2])> = None;
        for (i, (p, b)) in self.field.patches.iter().zip(&self.bounds).enumerate() {
            let c = &self.field.cells[i];
            if x[2] < real(&c.z[0]) - reach
                || x[2] > real(&c.z[1]) + reach
                || (0..2).any(|d| x[d] < b[d][0] - reach || x[d] > b[d][1] + reach)
            {
                continue;
            }
            let Some((gap, uv)) = p.nearest([x[0], x[1]]) else {
                continue;
            };
            if gap <= reach && best.is_none_or(|(g, ..)| gap < g - 1e-9) {
                best = Some((gap, i, uv));
            }
        }
        let (_, i, uv) = best?;
        let c = &self.field.cells[i];
        let z = x[2].clamp(real(&c.z[0]), real(&c.z[1]));
        let (k, l) = self.field.slabs.iter().enumerate().find(|(_, l)| {
            l.z[0] <= z && z <= l.z[1] && real(&c.z[0]) <= l.z[0] && l.z[1] <= real(&c.z[1])
        })?;
        let s = self.field.patches[i].sample(uv).ok()?;
        let t = (z - l.z[0]) / (l.z[1] - l.z[0]);
        let (u, m) = self.field.at(i, &s, k, t).ok()?;
        Some((u, [m[0], m[4], m[8], m[1], m[2], m[5]]))
    }
}
