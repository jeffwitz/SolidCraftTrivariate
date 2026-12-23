//! Whole-wall proposals. A bridge contributes two straight cuts and no
//! physical wall. Only `attempt` may construct or certify the resulting faces.
mod links;
mod spokes;
use super::*;
use crate::exact::frame::PlanarFrame;
use cuts::Cut;
use num_traits::Signed;
pub(super) use spokes::merit;

// Search effort is counted, never timed. The independent small-graph
// comparator enumerates compatible sets before choosing peripheral sites.
const GROUP_BUDGET: usize = 256;
const TRIAL_BUDGET: usize = 24;
const SMALL_GRAPH: usize = 4;

pub(super) struct Proposals {
    pub layouts: Vec<Result<ArrangementInput, &'static str>>,
    pub limited: bool,
    pub mixed: Option<[Result<ArrangementInput, &'static str>; 2]>,
}

fn polygon(c: &Contour) -> Vec<P> {
    let mut pts: Vec<_> = c.pieces.iter().map(|p| affine(&p.controls[0])).collect();
    if planar::signed_area(&pts).is_negative() {
        pts.reverse();
    }
    pts
}
fn edges(points: &[P]) -> impl Iterator<Item = (&P, &P)> {
    points.iter().zip(points.iter().cycle().skip(1))
}

/// Working outlines for the *separator only*. A pair of cuts exchanges the
/// successors of two source sides. The positive cycles bound groups; a
/// negative cycle bounds material left for the common L1 face planner.
fn groups(holes: &[Vec<P>], set: &[&links::Bridge]) -> Option<Vec<Vec<P>>> {
    let mut next: BTreeMap<_, _> = holes.iter().flat_map(|h| edges(h)).collect();
    for link in set {
        let [a, b, c, d] = &link.corners;
        if next.insert(b, c) != Some(a) || next.insert(d, a) != Some(c) {
            return None;
        }
    }
    let mut out = vec![];
    for start in holes.iter().flatten() {
        if let Some(mut q) = next.remove(start) {
            let mut path = vec![start.clone()];
            while q != start {
                path.push(q.clone());
                q = next.remove(q)?;
            }
            if path.len() < 3 {
                return None;
            }
            if planar::signed_area(&path).is_positive() {
                out.push(path);
            }
        }
    }
    (!out.is_empty() && next.is_empty()).then_some(out)
}

/// Reuse P2 material-interval separators on groups, never on a synthetic
/// design wall. Restore all original contours before emitting any proposal.
fn chambers(stock: &mut Contour, groups: &[Vec<P>]) -> Option<Vec<Cut>> {
    let mut loops = vec![stock.clone()];
    for path in groups {
        loops.push(Contour {
            pieces: edges(path)
                .map(|(a, b)| Piece {
                    controls: segment(a, b),
                    entity: String::new(),
                    source: None,
                    corner_profile: false,
                })
                .collect(),
        });
    }
    let mut cuts = Vec::new();
    cuts::separate(
        &mut loops,
        &mut cuts,
        (1..=groups.len()).collect(),
        cuts::Placement::Chords,
    )
    .ok()?;
    *stock = loops.swap_remove(0);
    Some(cuts)
}

/// Keep the owning group for each chamber. A separator can end on
/// another separator; it must never leave two openings in the same face.
fn partition(stock: &mut Contour, clusters: &[Vec<P>]) -> Option<(Vec<Cut>, Vec<(Vec<P>, usize)>)> {
    let lines = chambers(stock, clusters)?;
    let arr = faces::arrangement(std::slice::from_ref(stock), &lines);
    let mut occupied = Vec::new();
    let mut owners = BTreeSet::new();
    for face in faces::faces(&arr) {
        if !arr.is_simple(&face) {
            return None;
        }
        let boundary: Vec<_> = face.sides.iter().map(|(net, _)| affine(&net[0])).collect();
        let mut inside = clusters
            .iter()
            .enumerate()
            .filter(|(_, path)| planar::inside(&boundary, &path[0]));
        let Some((id, _)) = inside.next() else {
            continue;
        };
        if inside.next().is_some() || !owners.insert(id) {
            return None;
        }
        occupied.push((boundary, id));
    }
    (owners.len() == clusters.len()).then_some((lines, occupied))
}

fn layout(
    original: &[Contour],
    holes: &[Vec<P>],
    set: &[&links::Bridge],
    h2: f64,
) -> Option<ArrangementInput> {
    let mut contours = original.to_vec();
    let clusters = groups(holes, set)?;
    let (mut lines, occupied) = partition(&mut contours[0], &clusters)?;
    for (boundary, id) in occupied {
        let path = &clusters[id];
        let mut inner = path.clone();
        // Split a free wall only when there are fewer sites than stock
        // corners. Preserve its identity; never introduce a point on a bridge.
        while inner.len() < boundary.len() {
            let (i, _) = edges(&inner)
                .enumerate()
                .filter(|(_, (a, b))| !set.iter().any(|link| link.join(a, b)))
                .max_by_key(|(_, (a, b))| {
                    let d = planar::sub(a, b);
                    planar::dot(&d, &d)
                })?;
            let p = planar::lerp(
                &inner[i],
                &inner[(i + 1) % inner.len()],
                &Q::new(1.into(), 2.into()),
            );
            for c in &mut contours[1..] {
                cuts::chords::install(c, &p);
            }
            inner.insert(i + 1, p);
        }
        for cut in spokes::suggest(&boundary, &inner, h2)? {
            cuts::chords::install(&mut contours[0], &cut.from);
            lines.push(cut);
        }
    }
    // Only partition a shared separator at neighboring spoke endpoints.
    let mut cuts = if clusters.len() > 1 {
        cuts::split_crossings(&lines)
    } else {
        lines
    };
    cuts.extend(set.iter().flat_map(|link| link.cuts()));
    Some(ArrangementInput {
        contours,
        cuts,
        designated: BTreeSet::new(),
    })
}

struct Graph {
    holes: Vec<Vec<P>>,
    links: Vec<links::Bridge>,
}

fn graph(raw: &[Contour]) -> Graph {
    let holes: Vec<_> = raw[1..].iter().map(polygon).collect();
    let links = links::candidates(&polygon(&raw[0]), &holes);
    Graph { holes, links }
}

/// The same ordered sequence that feeds the planner, before looking for
/// endpoint placements. Wall names are authored identities, not positions.
pub fn bridge_inventory(recipe: &Json) -> Result<(Vec<Vec<[String; 2]>>, Stop), Refusal> {
    let world =
        curved_skeleton::separated_section(recipe).map_err(|e| Refusal::Intake(e.into()))?;
    let (sketch, _) = frame::normalized(&world).map_err(Refusal::Unsupported)?;
    let (raw, _) = sections(&sketch).map_err(Refusal::Intake)?;
    let Graph { holes, links } = graph(&raw);
    let (sets, limited) = links::sets(&links, holes.len());
    let mut names = BTreeMap::new();
    for p in raw[1..].iter().flat_map(|c| &c.pieces) {
        let [a, b] = [0, 1].map(|i| affine(&p.controls[i]));
        names.insert((a.clone(), b.clone()), &p.entity);
        names.insert((b, a), &p.entity);
    }
    let groups = sets
        .into_iter()
        .map(|set| {
            set.into_iter()
                .map(|link| {
                    let [a, b, c, d] = link.corners.clone();
                    [names[&(a, b)].clone(), names[&(c, d)].clone()]
                })
                .collect()
        })
        .collect();
    Ok((
        groups,
        if limited {
            Stop::BudgetReached
        } else {
            Stop::Exhausted
        },
    ))
}

pub(super) fn propose(
    raw: &[Contour],
    frame: &PlanarFrame,
    height: &Q,
    supports: &[Support],
) -> Proposals {
    let Graph { holes, links } = graph(raw);
    let (sets, limited) = links::sets(&links, holes.len());
    // Relative height is an invariant under the intrinsic similarity.
    let h2 = float(&(height * height / frame.normal()[2].clone()));
    let layouts = sets
        .into_iter()
        .map(|set| layout(raw, &holes, &set, h2).ok_or("no compatible chamber and spoke placement"))
        .collect();
    let mixed = mixed_openings(&holes).then(|| {
        let pair = mixed_lines(&raw[0], &holes, h2, supports);
        std::array::from_fn(|axis| {
            let lines = pair.as_ref().ok_or("no compatible mixed chambers")?;
            Ok(with_cuts(raw, cuts::split_crossings(&lines[axis])))
        })
    });
    Proposals {
        layouts,
        limited,
        mixed,
    }
}

// Keep the purely orthogonal proposal and the bridge inventory unchanged.
// Never prolong a skew wall by snapping its direction to an axis.
fn mixed_openings(holes: &[Vec<P>]) -> bool {
    let (mut recessed, mut oblique) = (false, false);
    for ring in holes {
        let orthogonal = cuts::chords::orthogonal(ring);
        if links::convex(ring) {
            oblique |= !orthogonal;
        } else if orthogonal && cuts::chords::reentrant(ring) {
            recessed = true;
        } else {
            return false;
        }
    }
    recessed && oblique
}

/// Compose two existing cut generators on the same material separators.
/// No exchanged successors here: each chamber contains one authored hole.
fn mixed_lines(
    stock: &Contour,
    holes: &[Vec<P>],
    h2: f64,
    supports: &[Support],
) -> Option<[Vec<Cut>; 2]> {
    let (lines, occupied) = partition(&mut stock.clone(), holes)?;
    let mut pair = [lines.clone(), lines];
    for (boundary, id) in occupied {
        let ring = &holes[id];
        if links::convex(ring) {
            let spokes = host::chamber(&boundary, ring, h2, supports)?;
            pair[0].extend_from_slice(&spokes);
            pair[1].extend(spokes);
        } else {
            for (axis, lines) in pair.iter_mut().enumerate() {
                lines.extend(cuts::chords::chamber(boundary.clone(), ring, axis));
            }
        }
    }
    Some(pair)
}
