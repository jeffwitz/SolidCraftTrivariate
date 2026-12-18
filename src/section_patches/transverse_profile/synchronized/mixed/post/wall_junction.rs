//! Order eligible joins by wall incidence, never by world coordinates.
use super::*;
pub mod layers;
mod native;
mod rails;
pub use native::{from_complex, NativeExtraction};
pub use rails::Rail;
use std::cmp::Reverse;

/// Working element, local axis, upper side. Scoped to one prepared mesh.
pub type Side = (usize, usize, bool);
/// Caller-supplied wall family; None explicitly marks unprotected shell.
pub type Labels = BTreeMap<Side, Option<usize>>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Zone {
    /// Connected union of overlapping junction vertex stars, not a new solid.
    pub elements: Vec<usize>,
    pub walls: BTreeSet<usize>,
    /// Maximum simultaneous incidence, not the size of the union.
    pub peak: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Plan {
    /// Two-wall seams ending at open or branching junctions, or closing on themselves.
    pub rails: Vec<Rail>,
    pub zones: Vec<Zone>,
    /// In original face order: highest wall multiplicity at any one
    /// corner, then number of protected corners of this contact.
    pub priority: Vec<(usize, usize)>,
}

impl Mesh {
    /// Resolve wall identities using provenance on the closed working copy.
    /// No coordinate matching. A missing side or extra label is an error.
    pub fn exterior_sides(&self) -> Result<BTreeMap<Side, &Element>> {
        let mut sides = BTreeMap::new();
        for (i, e) in self.elements.iter().enumerate() {
            for axis in 0..3 {
                for upper in [false, true] {
                    if matches!(e.kind,Kind::Prism{right} if axis==0 && upper==right) {
                        continue;
                    }
                    sides.insert((i, axis, upper), e);
                }
            }
        }
        for f in &self.faces {
            for (s, &i) in f.pair.iter().enumerate() {
                sides.remove(&(i, f.axis, s == 0)).ok_or("wall_incidence")?;
            }
        }
        Ok(sides)
    }

    fn wall_plan(&self, labels: &Labels, ids: &[usize]) -> Result<Plan> {
        let shell = self.exterior_sides()?;
        if !shell.keys().eq(labels.keys()) {
            return Err("wall_incomplete_labels");
        }
        let mut walls = BTreeMap::<usize, BTreeSet<usize>>::new();
        for (&side, &label) in labels {
            let Some(label) = label else { continue };
            let (_, axis, upper) = side;
            let face = shell[&side].face(axis, upper)?;
            for k in corner_ids(&face, ids) {
                walls.entry(k).or_default().insert(label);
            }
        }
        let mut priority = Vec::new();
        for f in &self.faces {
            let face = self.elements[f.pair[0]].face(f.axis, true)?;
            let counts: Vec<_> = corner_ids(&face, ids)
                .filter_map(|k| walls.get(&k).map(BTreeSet::len))
                .collect();
            priority.push((counts.iter().copied().max().unwrap_or(0), counts.len()));
        }
        let zones = zones(&self.elements, ids, &walls);
        let rails = rails::trace(self, labels, ids, &walls)?;
        Ok(Plan {
            zones,
            priority,
            rails,
        })
    }

    /// Experimental alternative to `extract`. Does not modify the mesh,
    /// insert knots, or force any join past the existing admission checks.
    pub fn extract_wall_first(&self, labels: &Labels) -> Result<(Plan, Spline)> {
        let ids = self.glue()?;
        let plan = self.wall_plan(labels, &ids)?;
        let mut sequence: Vec<_> = (0..self.faces.len()).collect();
        sequence.sort_by_key(|&i| (Reverse(plan.priority[i]), self.faces[i].axis));
        let spline = self.clone().extract_ordered(ids, sequence)?;
        Ok((plan, spline))
    }
}

fn corner_ids<'a>(face: &'a [usize], ids: &'a [usize]) -> impl Iterator<Item = usize> + 'a {
    let corners: &[usize] = if face.len() == 10 {
        &[0, 6, 9]
    } else {
        &[0, 3, 12, 15]
    };
    corners.iter().map(|&i| ids[face[i]])
}

fn zones(
    elements: &[Element],
    ids: &[usize],
    walls: &BTreeMap<usize, BTreeSet<usize>>,
) -> Vec<Zone> {
    // Two distinct vertices of the same block cannot be planned in isolation.
    let mut parent: Vec<_> = (0..elements.len()).collect();
    let mut owner = BTreeMap::new();
    let mut hits = Vec::new();
    for (i, e) in elements.iter().enumerate() {
        let corners: &[usize] = if e.kind == Kind::Hex {
            &CORNERS
        } else {
            &[0, 3, 24, 27, 36, 39]
        };
        for &c in corners {
            let v = ids[e.first + c];
            if !walls.get(&v).is_some_and(|s| s.len() > 1) {
                continue;
            }
            if let Some(j) = owner.insert(v, i) {
                let a = root(&mut parent, i);
                let b = root(&mut parent, j);
                parent[a] = b;
            }
            hits.push((i, v));
        }
    }
    let mut groups = BTreeMap::new();
    for (i, v) in hits {
        let g = groups.entry(root(&mut parent, i)).or_insert_with(|| Zone {
            elements: vec![],
            walls: BTreeSet::new(),
            peak: 0,
        });
        if g.elements.last() != Some(&i) {
            g.elements.push(i);
        }
        g.peak = g.peak.max(walls[&v].len());
        g.walls.extend(&walls[&v]);
    }
    let mut result: Vec<_> = groups.into_values().collect();
    result.sort_by_key(|z| z.elements[0]);
    result
}
