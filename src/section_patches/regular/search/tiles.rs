//! A section proposal only. The incidence audit, oriented half-edge
//! coverage, complete chart and extrusion certificates decide acceptance.
use super::*;
use cuts::Cut;

type V = [f64; 2];
type Link = [usize; 2];
// Pair generation is quadratic and the subsequent visibility pass cubic.
// This is a work budget on a proposal. It cannot certify or reject a body.
const VERTEX_BUDGET: usize = 256;

fn distance(a: V, b: V) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn chord_length(piece: &Piece) -> f64 {
    let q = &piece.controls;
    distance(
        float_point(&affine(&q[0])),
        float_point(&affine(q.last().unwrap())),
    )
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Stations {
    BisectCurves,
    KeepShort,
}

// Keep the original clocks. A forced bisection of the short arc that
// remains after clipping can create a sliver. Keep the two original
// trials, then propose the same triangulation with only long spans
// subdivided. No chord replaces a boundary span.
fn outline(contours: &mut [Contour], policy: Stations) -> Result<(), &'static str> {
    let mut chords: Vec<_> = contours
        .iter()
        .flat_map(|x| &x.pieces)
        .map(chord_length)
        .collect();
    chords.sort_by(f64::total_cmp);
    if chords.is_empty() || chords.len() > VERTEX_BUDGET {
        return Err("section proposal outline budget");
    }
    let pitch = chords[chords.len() / 2] * 2.;
    if !pitch.is_normal() {
        return Err("indeterminate section pitch");
    }
    if policy == Stations::KeepShort
        && !contours
            .iter()
            .flat_map(|c| &c.pieces)
            .any(|p| p.controls.len() > 2 && chord_length(p) <= pitch)
    {
        return Err("identical section stations");
    }
    let mut total = chords.len();
    for path in contours {
        for k in (0..path.pieces.len()).rev() {
            let piece = &path.pieces[k];
            let length = chord_length(piece);
            let min = if policy == Stations::BisectCurves && piece.controls.len() > 2 {
                2
            } else {
                1
            };
            let count = min.max((length / pitch).ceil() as usize);
            total = total.saturating_add(count - 1);
            if total > VERTEX_BUDGET {
                return Err("section proposal vertex budget");
            }
            for n in (2..=count).rev() {
                cuts::split_piece(path, k, &Q::new((n - 1).into(), n.into()));
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Node {
    pos: V,
    before: V,
    after: V,
}

fn strength(a: V, b: V, c: V) -> f64 {
    turning(a, b, c).sin()
}
impl Node {
    fn preference(&self, other: V) -> f64 {
        let x = strength(self.before, self.pos, other);
        let y = strength(other, self.pos, self.after);
        if strength(self.before, self.pos, self.after) < 0. {
            x.max(y)
        } else {
            x.min(y)
        }
    }
}

fn nodes(cs: &[Contour], reverse: &[bool]) -> (Vec<P>, Vec<Node>, Vec<Link>, Vec<Vec<V>>) {
    let mut exact = vec![];
    let mut pts = vec![];
    let mut edges = vec![];
    let mut polygons = vec![];
    for (c, &flip) in cs.iter().zip(reverse) {
        let index = pts.len();
        let n = c.pieces.len();
        let mut polygon = vec![];
        for (i, p) in c.pieces.iter().enumerate() {
            let prev = &c.pieces[(i + n - 1) % n].controls;
            let point = affine(&p.controls[0]);
            let pos = float_point(&point);
            let mut before = float_point(&affine(&prev[prev.len() - 2]));
            let mut after = float_point(&affine(&p.controls[1]));
            if flip {
                std::mem::swap(&mut before, &mut after)
            }
            pts.push(Node { pos, before, after });
            exact.push(point);
            polygon.push(pos);
            let mut link = [index + i, index + (i + 1) % n];
            link.sort();
            edges.push(link);
        }
        polygons.push(polygon);
    }
    (exact, pts, edges, polygons)
}

// Approximate ranking only. A false positive or negative cannot
// certify a cut. Exact control hulls are tested on the final proposal.
fn across(nodes: &[Node], a: Link, b: Link) -> bool {
    let side = |[i, j]: Link, k: usize| {
        let p = nodes[i].pos;
        let q = nodes[j].pos;
        let x = nodes[k].pos;
        (q[0] - p[0]) * (x[1] - p[1]) - (q[1] - p[1]) * (x[0] - p[0])
    };
    if let Some(&v) = a.iter().find(|i| b.contains(i)) {
        let other = |[i, j]: Link| if i == v { j } else { i };
        return side(a, other(b)) == 0.
            && turning(nodes[other(a)].pos, nodes[v].pos, nodes[other(b)].pos).abs()
                > std::f64::consts::FRAC_PI_2;
    }
    let overlap = |[i, j]: Link, [k, l]: Link| {
        (0..2).all(|d| {
            let x = |id: usize| nodes[id].pos[d];
            x(i).min(x(j)) <= x(k).max(x(l)) && x(k).min(x(l)) <= x(i).max(x(j))
        })
    };
    let meets = |p: Link, [i, j]: Link| side(p, i) * side(p, j) <= 0.;
    overlap(a, b) && meets(a, b) && meets(b, a)
}

fn triangulate(cs: &[Contour], reverse: &[bool], biased: bool) -> Vec<Cut> {
    let (exact, pts, mut edges, loops) = nodes(cs, reverse);
    let mut rank = vec![];
    let first = edges.len();
    // With h holes, a full triangulation uses n + 3h - 3 diagonals.
    let count = (first + 3 * loops.len()).saturating_sub(6);
    if count == 0 {
        return vec![];
    }
    for i in 0..pts.len() {
        for j in i + 1..pts.len() {
            let (a, b) = (pts[i], pts[j]);
            let edge = [i, j];
            if edges.contains(&edge) {
                continue;
            }
            let mid = std::array::from_fn(|k| (a.pos[k] + b.pos[k]) * 0.5);
            if loops
                .iter()
                .enumerate()
                .any(|(i, p)| inside(p, mid) != (i == 0))
            {
                continue;
            }
            let quality = a.preference(b.pos).min(b.preference(a.pos));
            let penalty = if biased { 1. + (1. - quality) * 2. } else { 1. };
            rank.push((quality <= 0., distance(a.pos, b.pos) * penalty, edge));
        }
    }
    rank.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    for (_, _, e) in rank {
        if edges.iter().all(|&p| !across(&pts, p, e)) {
            edges.push(e);
        }
        if edges.len() == first + count {
            break;
        }
    }
    edges[first..]
        .iter()
        .map(|&[a, b]| Cut {
            from: exact[a].clone(),
            to: exact[b].clone(),
        })
        .collect()
}

fn forward(before: &[H], after: &[H]) -> bool {
    use num_traits::Signed;
    planar::orient(
        &affine(&before[before.len() - 2]),
        &affine(&after[0]),
        &affine(&after[1]),
    )
    .is_positive()
}

fn angle(before: &[H], after: &[H]) -> f64 {
    let q = |x: &H| float_point(&affine(x));
    strength(q(&before[before.len() - 2]), q(&after[0]), q(&after[1]))
}

// Discard the common straight diagonal only for disjoint pairs with
// four forward turns. Unpaired faces use the existing local chart fan.
// Rank by change in the worst sine. Do not rank using chord angles.
fn pair(input: &mut ArrangementInput, reverse: &[bool]) -> Result<(), &'static str> {
    let arr = faces::arrangement(&input.contours, &input.cuts);
    let regions = material(&arr, reverse)?;
    let base = arr
        .edges
        .len()
        .checked_sub(input.cuts.len())
        .ok_or("lost section cuts")?;
    let mut links = BTreeMap::<usize, (usize, usize)>::new();
    let mut rank = vec![];
    let shape = |i: usize, skip: usize| {
        let v = &regions[i].sides;
        [&v[(skip + 1) % 3].0, &v[(skip + 2) % 3].0]
    };
    for (i, face) in regions.iter().enumerate() {
        if face.sides.len() != 3 {
            continue;
        }
        for (pos, &h) in face.cycle.iter().enumerate() {
            let e = h / 2;
            if e < base {
                continue;
            }
            let Some((j, other)) = links.insert(e, (i, pos)) else {
                continue;
            };
            let [a, b] = shape(i, pos);
            let [c, d] = shape(j, other);
            if i == j
                || ![(a, b), (b, c), (c, d), (d, a)]
                    .into_iter()
                    .all(|(u, v)| forward(u, v))
            {
                continue;
            }
            let score = angle(a, b)
                .min(angle(b, c))
                .min(angle(c, d))
                .min(angle(d, a));
            let old = angle(b, &face.sides[pos].0)
                .min(angle(&face.sides[pos].0, a))
                .min(angle(d, &regions[j].sides[other].0))
                .min(angle(&regions[j].sides[other].0, c));
            if score > 0. {
                rank.push((score - old, score, i, j, e - base));
            }
        }
    }
    rank.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.total_cmp(&a.1)));
    let mut paired = vec![false; regions.len()];
    let mut remove = BTreeSet::new();
    for (_, _, i, j, k) in rank {
        if !paired[i] && !paired[j] {
            paired[i] = true;
            paired[j] = true;
            remove.insert(k);
        }
    }
    input.cuts = std::mem::take(&mut input.cuts)
        .into_iter()
        .enumerate()
        .filter_map(|(i, c)| (!remove.contains(&i)).then_some(c))
        .collect();
    Ok(())
}

pub(in crate::section_patches::regular) fn tilings<'a>(
    original: &'a [Contour],
    reverse: &'a [bool],
) -> impl Iterator<Item = Result<ArrangementInput, &'static str>> + 'a {
    [Stations::BisectCurves, Stations::KeepShort]
        .into_iter()
        .flat_map(move |policy| {
            [true, false]
                .into_iter()
                .map(move |biased| tiled(original, reverse, biased, policy))
        })
}

fn tiled(
    original: &[Contour],
    reverse: &[bool],
    biased: bool,
    policy: Stations,
) -> Result<ArrangementInput, &'static str> {
    let mut contours = original.to_vec();
    outline(&mut contours, policy)?;
    let cuts = triangulate(&contours, reverse, biased);
    let mut input = ArrangementInput {
        contours,
        cuts,
        designated: Default::default(),
    };
    pair(&mut input, reverse)?;
    incidence::validate(&input)?;
    Ok(input)
}

#[cfg(test)]
mod tests;
