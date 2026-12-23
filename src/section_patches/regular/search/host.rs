//! A convex host tiling proposes only its shared sides. The unpaired
//! perimeter is never used to define material, walls or design identities.
use super::*;
use crate::{constraint_system::Ratio, nurbs_volume::rational};

type Point = [Ratio; 2];

pub(super) fn cuts(
    original: &[Contour],
    rings: &[[Point; 4]],
) -> Result<ArrangementInput, &'static str> {
    let mut vertices = BTreeMap::new();
    let mut sites = vec![];
    let mut edges = BTreeMap::new();
    let mut uses = Vec::<([usize; 2], bool, bool)>::new();
    let scale = Q::from_integer(sketch_corner_supports::SUPPORT_GRID.into());
    for quad in rings {
        let ids = quad.map(|p| {
            *vertices.entry(p).or_insert_with(|| {
                sites.push(p.map(|v| rational(v) / &scale));
                sites.len() - 1
            })
        });
        for (a, b) in ids.into_iter().zip(ids.into_iter().cycle().skip(1)) {
            let edge = [a.min(b), a.max(b)];
            if a == b {
                return Err("collapsed host edge");
            }
            if let Some(&i) = edges.get(&edge) {
                let (_, forward, shared) = &mut uses[i];
                if *shared || *forward == (a < b) {
                    return Err("invalid host incidence");
                }
                *shared = true;
            } else {
                edges.insert(edge, uses.len());
                uses.push((edge, a < b, false));
            }
        }
    }
    let mut contours = original.to_vec();
    let mut lines = vec![];
    let mut installed = BTreeSet::new();
    for (edge, _, shared) in uses {
        if !shared {
            continue;
        }
        for i in edge {
            if installed.insert(i) {
                for c in &mut contours {
                    cuts::chords::install(c, &sites[i]);
                }
            }
        }
        let [from, to] = edge.map(|i| sites[i].clone());
        lines.push(cuts::Cut { from, to });
    }
    Ok(ArrangementInput {
        contours,
        cuts: lines,
        designated: BTreeSet::new(),
    })
}
