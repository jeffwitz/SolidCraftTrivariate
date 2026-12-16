//! Experimental geometry from two authored sweeps. No saved result, fitted
//! field, B-rep, or tensor filling of the intersection is an input.
use super::*;
use crate::{
    exact::polynomial::{bernstein_to_power, derivative, mul, sub},
    section_patches::{native_edit_json, TransverseProfileRequest},
    spline_constraints::{accumulate, wide_kernel, Wide},
};
mod joins;
mod round;
use round::Round;

type Graph = [Q; 4];
type Band = [Graph; 2];
type Point = [Q; 3];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Hex,
    /// Simplex barycentric coordinates (1-s, s-r, r) times a depth interval.
    /// For a right tip traverse the sweep and the two height rails in reverse.
    Prism {
        right: bool,
    },
}

/// Rows in cubic x linear x linear order with depth fastest for a box.
/// For a prism use increasing i=0..3, k=0..i, depth fastest. Basis term
/// multinomial(3;3-i,i-k,k) (1-s)^(3-i) (s-r)^(i-k) r^k.
#[derive(Debug)]
pub struct Cell {
    pub kind: Kind,
    pub extraction: Vec<Wide>,
    /// A rational cap uses degree (3,3,2) and depth-fastest ordering.
    pub weights: Vec<Q>,
    /// Sketch entities bounding the two graph pairs (through, lateral).
    pub sources: [Vec<String>; 2],
}

#[derive(Debug)]
pub struct Join {
    pub cells: [usize; 2],
    /// Local frame normal axis for stations, transverse coordinate for rails.
    pub axis: usize,
    /// At a station, the reference overlap in height and depth before rounding.
    pub window: Option<[[Q; 2]; 2]>,
    pub partial: bool,
}

#[derive(Debug)]
pub struct Atlas {
    pub cells: Vec<Cell>,
    pub joins: Vec<Join>,
    /// Design coordinates in mm, including three linked radius controls for a round.
    pub controls: Vec<Point>,
    /// Integral over the bounded profile fits, in mm³.
    pub volume: Q,
    /// Add this exact coefficient times pi for a rounded exterior.
    pub volume_pi: Q,
}

impl Atlas {
    pub fn net(&self, cell: &Cell) -> Vec<Point> {
        cell.extraction
            .iter()
            .map(|r| apply(r, &self.controls))
            .collect()
    }
}

fn apply(r: &Wide, controls: &[Point]) -> Point {
    std::array::from_fn(|k| r.iter().map(|(&i, v)| v * &controls[i][k]).sum())
}

/// A transverse-affine subspace. At a tip the coincident endpoint is one
/// vertex. Its triangular Bernstein rows interpolate the two bounding rails.
struct Piece {
    x: Graph,
    bands: [Band; 2],
    kind: Kind,
    sources: [Vec<String>; 2],
}

impl Piece {
    fn width(&self, a: usize, i: usize) -> Q {
        &self.bands[a][1][i] - &self.bands[a][0][i]
    }

    fn volume(&self) -> Q {
        let mut p = derivative(&bernstein_to_power(&self.x));
        for [lo, hi] in &self.bands {
            p = mul(&p, &sub(&bernstein_to_power(hi), &bernstein_to_power(lo)));
        }
        p.iter()
            .enumerate()
            .map(|(i, c)| c / Q::from_integer((i + 1).into()))
            .sum()
    }

    fn sites(&self) -> Vec<Point> {
        (0..16)
            .map(|k| {
                let i = k / 4;
                [
                    self.x[i].clone(),
                    self.bands[0][k / 2 % 2][i].clone(),
                    self.bands[1][k % 2][i].clone(),
                ]
            })
            .collect()
    }

    fn extract(&self, rows: &[Wide]) -> Cell {
        let mut extraction = vec![];
        if let Kind::Prism { right } = self.kind {
            // B_i^3(s) * [(1-r/s)L_i + (r/s)H_i] expands on the
            // simplex with weights (i-k)/i, k/i. The apex is shared.
            for i in 0..=3 {
                let start = 4 * if right { 3 - i } else { i };
                for k in 0..=i {
                    let t = Q::new(k.into(), i.max(1).into());
                    for z in 0..2 {
                        let mut row = Wide::new();
                        for (side, w) in [Q::one() - &t, t.clone()].iter().enumerate() {
                            accumulate(
                                &mut row,
                                &rows[start + 2 * (side ^ usize::from(right)) + z],
                                w,
                            );
                        }
                        extraction.push(row);
                    }
                }
            }
        } else {
            extraction = rows.to_vec();
        }
        Cell {
            kind: self.kind,
            weights: vec![Q::one(); extraction.len()],
            extraction,
            sources: self.sources.clone(),
        }
    }
}

fn constant(x: &Q) -> Graph {
    std::array::from_fn(|_| x.clone())
}

fn partition(
    row: &Strip,
    j: usize,
    b: &Bounds,
    floor: &Q,
    round: Option<&Round>,
) -> Result<Vec<Piece>> {
    let curve = |v: &Vec<Q>| std::array::from_fn(|i| v[j + i].clone());
    let mut x: Graph = curve(&row.x);
    if let Some(cap) = round {
        cap.exterior(&mut x, row)?;
    }
    if x.windows(2).any(|p| p[0] >= p[1]) {
        return Err("mixed_nonpositive_speed");
    }
    let [back, near] = b[2].each_ref().map(constant);
    let [bottom, end] = b[1].each_ref().map(constant);
    let top = round.map_or_else(|| end.clone(), |cap| constant(&(&b[1][1] - &cap.r)));
    let last = round.map_or_else(|| near.clone(), |cap| constant(&cap.inner));
    let f = constant(floor);
    let [a, h] = row
        .walls
        .each_ref()
        .map(|walls| walls.iter().map(|(_, v)| curve(v)).collect::<Vec<_>>());
    let mut front = match a.as_slice() {
        [] => vec![[&f, &last]],
        [lo, hi] if (0..4).all(|i| f[i] < lo[i] && hi[i] < last[i]) => vec![[&f, lo], [hi, &last]],
        _ => return Err("mixed_floor_intersects_through_profile"),
    };
    if round.is_some() {
        front.push([&last, &near]);
    }
    let mut pieces = vec![];
    let mut push = |heights: [&Graph; 2], depths: [&Graph; 2], kind| {
        pieces.push(Piece {
            x: x.clone(),
            bands: [heights.map(Clone::clone), depths.map(Clone::clone)],
            kind,
            sources: row
                .walls
                .each_ref()
                .map(|v| v.iter().map(|(id, _)| id.to_string()).collect()),
        });
    };
    let mut heights = match h.as_slice() {
        [] => vec![[&bottom, &top]],
        [lo, hi] => {
            let left = lo[0] == hi[0];
            let right = lo[3] == hi[3];
            if (left && right)
                || (0..4).any(|i| {
                    lo[i] <= bottom[i]
                        || hi[i] >= top[i]
                        || (lo[i] >= hi[i] && !(i == 0 && left || i == 3 && right))
                })
            {
                return Err("mixed_unproved_height_order");
            }
            // At a tip, (hi-lo)/s has strictly positive degree-two
            // Bernstein coefficients 3(hi_i-lo_i)/i, i=1..3 from the tip.
            let kind = if left || right {
                Kind::Prism { right }
            } else {
                Kind::Hex
            };
            push([lo, hi], [&back, &f], kind);
            vec![[&bottom, lo], [hi, &top]]
        }
        _ => return Err("mixed_height_topology"),
    };
    if round.is_some() {
        heights.push([&top, &end]);
    }
    for band in heights {
        push(band, [&back, &f], Kind::Hex);
        for &pair in &front {
            push(band, pair, Kind::Hex);
        }
    }
    Ok(pieces)
}

/// Read the construction instructions only. No cached body or replay result
/// supplies coordinates, cells or interfaces. Reject unhandled later edits.
pub fn from_operations(feature: &Json) -> Result<Atlas> {
    let section = feature.field("section")?;
    let base = section.field("base")?;
    let (e, radius) = match feature.field("edits")?.items()? {
        [e] => (e, None),
        [e, t] if t.field("kind")?.text()? == "cap_treatment" => (e, Some(round::radius(base, t)?)),
        _ => return Err("mixed_edit_count"),
    };
    if e.field("kind")?.text()? != "transverse_profile_cut"
        || !section.field("caps")?.items()?.is_empty()
        || !section.field("treatments")?.items()?.is_empty()
    {
        return Err("mixed_unsupported_history");
    }
    let NativeOperation::TransverseProfile { request } =
        native_edit_json::edit_from_json(e)?.operation
    else {
        return Err("mixed_unsupported_history");
    };
    build(base, &request, radius)
}

pub fn construct(base: &Json, request: &TransverseProfileRequest) -> Result<Atlas> {
    build(base, request, None)
}

fn build(base: &Json, request: &TransverseProfileRequest, radius: Option<Q>) -> Result<Atlas> {
    request.validate()?;
    let frame = &request.frame;
    let (_, b, s, floor) = prepare(
        base.clone(),
        &request.entry_face_identity,
        frame,
        &request.depth,
        &request.profile,
    )?;
    if s.iter().any(|a| a.walls.iter().any(Option::is_some)) {
        return Err("mixed_flat_end_wall");
    }
    let mut pieces = vec![];
    let mut joins = vec![];
    let mut prev = 0..0;
    let rows = strips::<true, true>(&s, &b, &floor)?;
    let round = radius
        .map(|r| {
            if frame.y_axis[2] != Q::one() {
                return Err("mixed_inverted_height");
            }
            Round::plan(&rows, &b, &floor, r)
        })
        .transpose()?;
    for row in rows {
        for j in (0..row.x.len() - 1).step_by(3) {
            let first = pieces.len();
            pieces.extend(partition(&row, j, &b, &floor, round.as_ref())?);
            let here = first..pieces.len();
            joins::connect(&pieces, prev, here.clone(), &mut joins)?;
            prev = here;
        }
    }
    let (lift, free) = joins::basis(&pieces, &joins)?;
    let sites: Vec<_> = pieces.iter().flat_map(Piece::sites).collect();
    let mut local: Vec<_> = free.iter().map(|&i| sites[i].clone()).collect();
    for (r, site) in lift.iter().zip(&sites) {
        if r.values().sum::<Q>() != Q::one() || apply(r, &local) != *site {
            return Err("mixed_basis_geometry_mismatch");
        }
    }
    if let Some(cap) = &round {
        cap.extend(&mut local);
    }
    let controls = local
        .iter()
        .map(|v| {
            std::array::from_fn(|k| {
                &frame.origin[k]
                    + &frame.x_axis[k] * &v[0]
                    + &frame.y_axis[k] * &v[1]
                    + &frame.normal[k] * &v[2]
            })
        })
        .collect();
    let v: Q = pieces.iter().map(Piece::volume).sum();
    let (volume, volume_pi) = match &round {
        Some(r) => r.volume(v),
        None => (v, Q::zero()),
    };
    let cells: Vec<_> = pieces
        .into_iter()
        .zip(lift.chunks_exact(16))
        .map(|(p, r)| {
            let mut cell = p.extract(r);
            if let Some(cap) = &round {
                cap.warp(&p, &mut cell, free.len());
            }
            cell
        })
        .collect();
    if cells.iter().any(|c| {
        c.weights.len() != c.extraction.len()
            || c.weights.iter().any(|w| !w.is_positive())
            || c.extraction
                .iter()
                .any(|r| r.values().sum::<Q>() != Q::one())
    }) {
        return Err("mixed_invalid_extraction");
    }
    Ok(Atlas {
        controls,
        cells,
        joins,
        volume,
        volume_pi,
    })
}
