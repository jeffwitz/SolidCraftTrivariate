//! Collar with free residual connectivity, used when the ray-based collar
//! finds no certified candidate. The two folded cells are chosen first from
//! geometry; the transition region between their inner polyline and the
//! unchanged outer chain of the fan is then split into strictly convex quads
//! without new points. Outer fan edges and vertices are never modified; the
//! two material-boundary rays receive A and B as in every collar. The
//! unchanged template certificate decides.

use super::*;
use std::collections::BTreeMap;

pub(super) const FREE_COLLAR_METHOD: &str = "folded parallelograms with a free convex quadrangulation of the transition region; strict bilinear corner determinants, exact oriented boundary chain, simple source boundary of degree one";
/// Fold scales tried, from the largest: `λ = c, c/2, .., c/2^(LAMBDA_HALVINGS-1)`
/// of the boundary rays and of the dividing direction, where `c` is the
/// collar clearance fraction requested by the caller.
const LAMBDA_HALVINGS: usize = 12;

fn convex(quad: &Quad) -> bool {
    planar::quad_determinants(quad)
        .iter()
        .all(|d| d > &Q::zero())
}

/// Exact crossing-number test for a point not on the boundary.
fn inside(polygon: &[Point], point: &Point) -> bool {
    let n = polygon.len();
    let mut inside = false;
    for k in 0..n {
        let (a, b) = (&polygon[k], &polygon[(k + 1) % n]);
        if (a[1] > point[1]) != (b[1] > point[1]) {
            let x = &a[0] + (&point[1] - &a[1]) * (&b[0] - &a[0]) / (&b[1] - &a[1]);
            if point[0] < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Strictly convex quadrangulation of a simple counterclockwise polygon by
/// dynamic programming over its internal diagonals.
struct Quadrangulation<'a> {
    polygon: &'a [Point],
    chords: BTreeMap<(usize, usize), bool>,
    memo: BTreeMap<(usize, usize), Option<Vec<Quad>>>,
}

impl<'a> Quadrangulation<'a> {
    fn chord(&mut self, i: usize, j: usize) -> bool {
        let n = self.polygon.len();
        if j == i + 1 || (i == 0 && j == n - 1) {
            return true;
        }
        if let Some(&valid) = self.chords.get(&(i, j)) {
            return valid;
        }
        let p = self.polygon;
        let (a, b) = (&p[i], &p[j]);
        let crosses = (0..n).any(|k| {
            let l = (k + 1) % n;
            let touches_vertex = k != i && k != j && planar::on_segment(a, b, &p[k]);
            let crosses_edge = ![i, j].contains(&k)
                && ![i, j].contains(&l)
                && planar::segments_intersect(a, b, &p[k], &p[l]);
            touches_vertex || crosses_edge
        });
        let half = Q::new(1.into(), 2.into());
        let middle = planar::lerp(a, b, &half);
        let valid = !crosses && inside(p, &middle);
        self.chords.insert((i, j), valid);
        valid
    }

    /// Quads covering the polygon chain `i..=j` closed by the chord `j-i`.
    fn solve(&mut self, i: usize, j: usize) -> Option<Vec<Quad>> {
        if j == i + 1 {
            return Some(Vec::new());
        }
        if let Some(known) = self.memo.get(&(i, j)) {
            return known.clone();
        }
        let mut found = None;
        'search: for a in (i + 1..j).step_by(2) {
            for b in (a + 1..j).step_by(2) {
                if (j - b) % 2 == 0 {
                    continue;
                }
                let p = self.polygon;
                let quad = [p[i].clone(), p[a].clone(), p[b].clone(), p[j].clone()];
                if !convex(&quad)
                    || !self.chord(i, a)
                    || !self.chord(a, b)
                    || !self.chord(b, j)
                    || !self.chord(i, j)
                {
                    continue;
                }
                let parts = [(i, a), (a, b), (b, j)].map(|(s, t)| self.solve(s, t));
                if let [Some(x), Some(y), Some(z)] = parts {
                    let mut quads = vec![quad];
                    quads.extend(x.into_iter().chain(y).chain(z));
                    found = Some(quads);
                    break 'search;
                }
            }
        }
        self.memo.insert((i, j), found.clone());
        found
    }
}

fn quadrangulate(polygon: &[Point]) -> Option<Vec<Quad>> {
    let n = polygon.len();
    if n < 4 || n % 2 == 1 || planar::signed_area(polygon) <= Q::zero() {
        return None;
    }
    Quadrangulation {
        polygon,
        chords: BTreeMap::new(),
        memo: BTreeMap::new(),
    }
    .solve(0, n - 1)
}

/// `directions` are dividing directions relative to E, each satisfying the
/// strict fold conditions of the collar. Returns the first certified section.
pub(super) fn prepare(
    fan: &[Quad],
    directions: &[Point],
    clearance_fraction: &Q,
    protected: &[Point],
) -> Result<Option<PreparedSection>> {
    let mut outer: Vec<Point> = fan
        .iter()
        .flat_map(|q| [q[1].clone(), q[2].clone()])
        .collect();
    outer.push(fan.last().unwrap()[3].clone());
    prepare_region(
        fan,
        &fan[0][0],
        &outer,
        directions,
        clearance_fraction,
        protected,
    )
}

/// The free collar on a region of source quads around the corner `e`.
/// `outer` is the counterclockwise boundary chain of the region from the far
/// end of the first boundary ray to the far end of the last one, without the
/// corner and without junctions lying on the two straight rays. The fold
/// cells take a fraction of those two rays; the rest of the region is split
/// into strictly convex quads without new points.
pub(super) fn prepare_region(
    source: &[Quad],
    e: &Point,
    outer: &[Point],
    directions: &[Point],
    clearance_fraction: &Q,
    protected: &[Point],
) -> Result<Option<PreparedSection>> {
    let (r0, rq) = (
        planar::sub(&outer[0], e),
        planar::sub(outer.last().unwrap(), e),
    );
    let everyone: Vec<usize> = (0..source.len()).collect();
    for halvings in 0..LAMBDA_HALVINGS {
        let lambda = clearance_fraction / Q::from_integer(num_bigint::BigInt::one() << halvings);
        let at = |v: &Point| -> Point { std::array::from_fn(|k| &e[k] + &lambda * &v[k]) };
        let (a, b) = (at(&r0), at(&rq));
        for direction in directions {
            let y = at(direction);
            let z: Point = std::array::from_fn(|k| &a[k] + &y[k] - &e[k]);
            let zp: Point = std::array::from_fn(|k| &y[k] + &b[k] - &e[k]);
            let folds = [
                [e.clone(), a.clone(), z.clone(), y.clone()],
                [e.clone(), y.clone(), zp.clone(), b.clone()],
            ];
            if !folds.iter().all(convex) {
                continue;
            }
            let mut polygon = vec![a.clone()];
            polygon.extend(outer.iter().cloned());
            polygon.extend([b.clone(), zp.clone(), y.clone(), z.clone()]);
            let Some(residuals) = quadrangulate(&polygon) else {
                continue;
            };
            let mut cells: Vec<TemplateCell> = folds
                .into_iter()
                .map(|q| cell(q, everyone.clone(), CellRole::Folded))
                .collect();
            cells.extend(
                residuals
                    .into_iter()
                    .map(|q| cell(q, everyone.clone(), CellRole::Residual)),
            );
            let fold = FoldPair {
                cells: [0, 1],
                corner: e.clone(),
                source_corner: None,
                outer: [a.clone(), e.clone(), b.clone()],
                inner: [z, y, zp],
            };
            if let Ok(mut section) = finish(source, cells, vec![fold], protected) {
                section.certificate.method = FREE_COLLAR_METHOD;
                section.certificate.fold_scale = Some(lambda.clone());
                return Ok(Some(section));
            }
        }
    }
    Ok(None)
}
