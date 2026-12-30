//! Incidence stage for a fillet or bevel on an audited, conforming view.
//! Never writes new CAD parents. A successful plan is not a geometry certificate.

use std::collections::{BTreeMap as Map, BTreeSet as Set, VecDeque};

mod cut;
mod placement;
pub use placement::{fit, fit_separated, Finish, FinishSet, FittedView};
pub(crate) use placement::{margin, NamedSupport, Prepared, Seed};
mod insert;
mod native;
mod turn;
pub use native::{FaceIncidence, SharpView};

pub type Cell = [usize; 8];
pub type Edge = [usize; 2];
pub type Face = [usize; 4];
type Result<T> = std::result::Result<T, &'static str>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Turn {
    Smooth,
    Convex,
    Reentrant,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Joint {
    End {
        cap_quads: usize,
    },
    /// A terminating crease meets one convex and one reentrant edge.
    Runout {
        cap: Face,
    },
    Through,
    Mitre,
    Corner,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub cells: usize,
    /// Representative quad of the smooth support carrying the landing line.
    /// None means that the two patches meet in the middle of the profile.
    pub land: Option<Face>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Plan {
    pub sites: Map<Edge, Site>,
    pub joints: Map<usize, Joint>,
    /// Original face (sorted vertex IDs) to the cell on the inset side.
    pub sheet: Map<Face, usize>,
    /// New vertex ID to its source. Its new position needs a geometry solve.
    pub copies: Map<usize, usize>,
    /// Core first, then one hex per sheet face in sheet order.
    pub cells: Vec<Cell>,
}

fn key<T: Ord, const N: usize>(mut a: [T; N]) -> [T; N] {
    a.sort_unstable();
    a
}

fn rim(q: Face) -> [Edge; 4] {
    std::array::from_fn(|i| key([q[i], q[(i + 1) % 4]]))
}

/// Right-handed local cube. Return outward cycles on each side.
fn cycles(cell: &Cell) -> [Face; 6] {
    std::array::from_fn(|s| {
        let a = s / 2;
        let p = (s % 2) << a;
        let mut u = 1 << ((a + 1) % 3);
        let mut v = 1 << ((a + 2) % 3);
        if p == 0 {
            std::mem::swap(&mut u, &mut v);
        }
        [p, p | u, p | u | v, p | v].map(|i| cell[i])
    })
}

#[derive(Clone, Default)]
struct Complex {
    owners: Map<Face, Vec<usize>>,
    cycle: Map<Face, Face>,
    vertex_cells: Map<usize, Set<usize>>,
    edge_cells: Map<Edge, Set<usize>>,
    boundary: Map<Edge, Vec<Face>>,
    at: Map<usize, Vec<Face>>,
}

impl Complex {
    fn build(cells: &[Cell]) -> Result<Self> {
        let mut m = Self::default();
        for (c, cell) in cells.iter().enumerate() {
            if key(*cell).windows(2).any(|p| p[0] == p[1]) {
                return Err("collapsed cell");
            }
            for &v in cell {
                m.vertex_cells.entry(v).or_default().insert(c);
            }
            for q in cycles(cell) {
                let f = key(q);
                let owners = m.owners.entry(f).or_default();
                if owners.len() >= 2 {
                    return Err("non-manifold internal quad");
                }
                owners.push(c);
                if let Some(other) = m.cycle.get(&f) {
                    if key(rim(*other)) != key(rim(q)) {
                        return Err("incompatible quad cycles");
                    }
                } else {
                    m.cycle.insert(f, q);
                }
                for e in rim(q) {
                    m.edge_cells.entry(e).or_default().insert(c);
                }
            }
        }
        for (&f, o) in &m.owners {
            if o.len() != 1 {
                continue;
            }
            for e in rim(m.cycle[&f]) {
                m.boundary.entry(e).or_default().push(f);
            }
            for v in f {
                m.at.entry(v).or_default().push(f);
            }
        }
        if m.boundary.is_empty() || m.boundary.values().any(|pair| pair.len() != 2) {
            return Err("open or non-manifold boundary");
        }
        Ok(m)
    }

    /// Connected components of smooth boundary quads, independent of host face seams.
    fn supports(&self, turns: &Map<Edge, Turn>) -> Result<Map<Face, Face>> {
        if !self.boundary.keys().eq(turns.keys()) {
            return Err("expected one turn per boundary edge");
        }
        let mut labels = Map::new();
        for &seed in self.boundary.values().flatten() {
            if labels.contains_key(&seed) {
                continue;
            }
            let mut queue = vec![seed];
            while let Some(f) = queue.pop() {
                if labels.insert(f, seed).is_some() {
                    continue;
                }
                for e in rim(self.cycle[&f]) {
                    if turns[&e] == Turn::Smooth {
                        queue.extend(&self.boundary[&e]);
                    }
                }
            }
        }
        Ok(labels)
    }
}

const LANDING_CONFLICT: &str = "conflicting landing lines on a tangent chain";

#[derive(Default)]
struct Selection {
    sites: Map<Edge, Site>,
    joints: Map<usize, Joint>,
    caps: Vec<(usize, usize)>,
    links: Map<Edge, Vec<Edge>>,
}

impl Selection {
    fn request(&mut self, e: Edge, f: Face) -> Result<()> {
        if self
            .sites
            .get_mut(&e)
            .unwrap()
            .land
            .replace(f)
            .is_some_and(|x| x != f)
        {
            return Err(LANDING_CONFLICT);
        }
        Ok(())
    }

    fn classify(
        m: &Complex,
        turns: &Map<Edge, Turn>,
        label: &Map<Face, Face>,
        selected: &[Edge],
    ) -> Result<Self> {
        if selected.is_empty() {
            return Err("empty selection");
        }
        let mut s = Self::default();
        let mut incident: Map<usize, Vec<Edge>> = Map::new();
        let mut sharp = Map::<usize, Vec<Edge>>::new();
        for (&e, &t) in turns {
            if t != Turn::Smooth {
                for v in e {
                    sharp.entry(v).or_default().push(e);
                }
            }
        }
        let mut sides = Map::new();
        for &raw in selected {
            let e = key(raw);
            if !matches!(turns.get(&e), Some(Turn::Convex | Turn::Reentrant)) {
                return Err("missing or smooth selection");
            }
            let [a, b] = [0, 1].map(|i| label[&m.boundary[&e][i]]);
            if a == b || sides.insert(e, key([a, b])).is_some() {
                return Err("ambiguous or duplicate crease");
            }
            s.sites.insert(
                e,
                Site {
                    cells: m.edge_cells[&e].len(),
                    land: None,
                },
            );
            for v in e {
                incident.entry(v).or_default().push(e);
            }
        }
        let mut central = Vec::new();
        for (v, edges) in incident {
            let k = edges[0];
            let pair = sides[&k];
            let mut adjacent = sharp[&v].iter().filter(|&&e| e != k).map(|e| turns[e]);
            let mixed = edges.len() == 1 && adjacent.next() != adjacent.next();
            let joint = if mixed {
                // A zero-angle sector cannot contain a transverse cut.
                let mut h = m.at[&v].iter().filter(|q| !pair.contains(&label[*q]));
                let (Some(cap), None) = (h.next(), h.next()) else {
                    return Err("mixed-turn runout requires one terminal sector");
                };
                Joint::Runout { cap: *cap }
            } else {
                s.joint(m, label, &sides, v, &edges, &mut central)?
            };
            if joint != Joint::Through && sharp[&v].len() != 3 {
                return Err("incomplete chain or non-trihedral endpoint");
            }
            if matches!(
                joint,
                Joint::End { .. } | Joint::Through | Joint::Runout { .. }
            ) {
                for q in &m.at[&v] {
                    if pair.contains(&label[q])
                        && !rim(m.cycle[q]).iter().any(|e| edges.contains(e))
                    {
                        s.request(k, label[q])?;
                    }
                }
            }
            s.joints.insert(v, joint);
        }
        s.continue_landings(&central)?;
        Ok(s)
    }

    fn joint(
        &mut self,
        m: &Complex,
        label: &Map<Face, Face>,
        sides: &Map<Edge, [Face; 2]>,
        v: usize,
        edges: &[Edge],
        central: &mut Vec<Edge>,
    ) -> Result<Joint> {
        let pair = sides[&edges[0]];
        Ok(match edges {
            [_] => {
                let h: Vec<_> = m.at[&v]
                    .iter()
                    .filter(|q| !pair.contains(&label[*q]))
                    .collect();
                if h.is_empty() {
                    return Err("no end support");
                }
                if h.len() == 1 {
                    self.caps.push((v, m.owners[h[0]][0]));
                }
                Joint::End { cap_quads: h.len() }
            }
            &[a, b] if pair == sides[&b] => {
                self.links.entry(a).or_default().push(b);
                self.links.entry(b).or_default().push(a);
                Joint::Through
            }
            &[a, b] => {
                let f = pair
                    .into_iter()
                    .find(|f| sides[&b].contains(f))
                    .ok_or("no common mitre support")?;
                self.request(a, f)?;
                self.request(b, f)?;
                Joint::Mitre
            }
            [_, _, _] => {
                central.extend_from_slice(edges);
                Joint::Corner
            }
            _ => return Err("unsupported joint valence"),
        })
    }

    fn continue_landings(&mut self, central: &[Edge]) -> Result<()> {
        let mut queue: Vec<_> = self
            .sites
            .iter()
            .filter_map(|(&k, v)| Some((k, v.land?)))
            .collect();
        while let Some((e, f)) = queue.pop() {
            for next in self.links.get(&e).cloned().unwrap_or_default() {
                if self.sites[&next].land.is_none() {
                    queue.push((next, f));
                }
                self.request(next, f)?;
            }
        }
        if central.iter().any(|k| self.sites[k].land.is_some()) {
            return Err("corner conflicts with landing line");
        }
        Ok(())
    }
}

/// Input IDs come from exact incidence. The caller supplies verified dihedral
/// classifications and the resolved chains. Reclassify after each insertion.
pub fn plan(cells: &[Cell], turns: &Map<Edge, Turn>, selected: &[Edge]) -> Result<Plan> {
    let m = Complex::build(cells)?;
    let label = m.supports(turns)?;
    let s = Selection::classify(&m, turns, &label, selected)?;
    let mut sheet = cut::outer(&m, turns, &label, &s.sites);
    if sheet.is_empty() && !s.caps.is_empty() {
        sheet = cut::interior(&m, cells.len(), &s.caps)?;
    }
    let (cells, copies) = m.insert(cells, &sheet)?;
    Ok(Plan {
        sites: s.sites,
        joints: s.joints,
        sheet,
        copies,
        cells,
    })
}
