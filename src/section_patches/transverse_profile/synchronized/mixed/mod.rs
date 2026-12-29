//! Experimental geometry from two authored sweeps. No saved result, fitted
//! field, B-rep, or tensor filling of the intersection is an input.
use super::*;
use crate::{
    exact::bezier,
    exact::polynomial::{bernstein_to_power, derivative, mul, sub},
    section_patches::{native_edit_json, TransverseProfileRequest},
};
pub mod coupled;
pub mod direct;
#[derive(Clone, Copy)]
enum Fit {
    Independent,
    Direct,
    Coupled,
}
mod joins;
mod local;
pub mod post;
pub mod strips;
pub use local::{LocalBasis, Span};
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
    /// Exact compact reference net in the sweep frame.
    net: Vec<Point>,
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
    frame: PocketFrame,
    pub basis: LocalBasis,
    /// Reference coordinates of the local basis controls, in world mm.
    pub controls: Vec<Point>,
    /// Integral over the bounded profile fits, in mm³.
    pub volume: Q,
    /// Add this exact coefficient times pi for a rounded exterior.
    pub volume_pi: Q,
}

fn world_point(frame: &PocketFrame, v: &Point) -> Point {
    std::array::from_fn(|k| {
        &frame.origin[k]
            + &frame.x_axis[k] * &v[0]
            + &frame.y_axis[k] * &v[1]
            + &frame.normal[k] * &v[2]
    })
}

impl Atlas {
    /// Compact reference geometry. A trial change of spline control is
    /// evaluated separately and never overwrites these certified nets.
    pub fn net(&self, cell: &Cell) -> Vec<Point> {
        cell.net
            .iter()
            .map(|p| world_point(&self.frame, p))
            .collect()
    }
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

    fn extract(&self) -> Cell {
        let rows = self.sites();
        let mut net = vec![];
        if let Kind::Prism { right } = self.kind {
            // B_i^3(s) * [(1-r/s)L_i + (r/s)H_i] expands on the
            // simplex with weights (i-k)/i, k/i. The apex is shared.
            for i in 0..=3 {
                let start = 4 * if right { 3 - i } else { i };
                for k in 0..=i {
                    let t = Q::new(k.into(), i.max(1).into());
                    for z in 0..2 {
                        let lo = start + z + 2 * usize::from(right);
                        let hi = start + z + 2 * usize::from(!right);
                        net.push(bezier::evaluate(&[rows[lo].clone(), rows[hi].clone()], &t));
                    }
                }
            }
        } else {
            net = rows;
        }
        Cell {
            kind: self.kind,
            weights: vec![Q::one(); net.len()],
            net,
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
    let through = floor == &b[2][0];
    let f = constant(round.map_or(floor, |round| &round.rear));
    // A through sweep has no backing. A perimeter round still needs
    // a separate rear skirt, only on the surviving material bands.
    let rear_band = !through || round.is_some();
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
                .map(|v| v.iter().map(|(branch, _)| branch.id.clone()).collect()),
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
            if !through {
                push([lo, hi], [&back, &f], kind);
            }
            vec![[&bottom, lo], [hi, &top]]
        }
        _ => return Err("mixed_height_topology"),
    };
    if round.is_some() {
        heights.push([&top, &end]);
    }
    for band in heights {
        if rear_band {
            push(band, [&back, &f], Kind::Hex);
        }
        for &pair in &front {
            push(band, pair, Kind::Hex);
        }
    }
    Ok(pieces)
}

/// Read the construction instructions only. No cached body or replay result
/// supplies coordinates, cells or interfaces. Reject unhandled later edits.
pub fn from_operations(feature: &Json) -> Result<Atlas> {
    operations(feature, Fit::Independent)?.physical()
}
fn operations(feature: &Json, fit: Fit) -> Result<direct::Plan> {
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
    build(base, &request, radius, fit)
}

pub fn construct(base: &Json, request: &TransverseProfileRequest) -> Result<Atlas> {
    build(base, request, None, Fit::Independent)?.physical()
}

fn build(
    base: &Json,
    request: &TransverseProfileRequest,
    radius: Option<Q>,
    fit: Fit,
) -> Result<direct::Plan> {
    request.validate()?;
    let frame = &request.frame;
    let (_, b, s, floor) = prepare_cut(
        base.clone(),
        &request.entry_face_identity,
        frame,
        &request.depth,
        &request.profile,
        true,
    )?;
    if s.iter().any(|a| a.walls.iter().any(Option::is_some)) {
        return Err("mixed_flat_end_wall");
    }
    let mut pieces = vec![];
    let mut joins = vec![];
    let mut prev = 0..0;
    let mut stations = vec![];
    let mut strips_by_cell = vec![];
    let mut rows = match fit {
        Fit::Independent => strips::<true, true, false>(&s, &b, &floor)?,
        Fit::Direct | Fit::Coupled => strips::<true, true, true>(&s, &b, &floor)?,
    };
    let round = radius
        .map(|r| {
            if frame.y_axis[2] != Q::one() {
                return Err("mixed_inverted_height");
            }
            Round::plan(&rows, &b, &floor, r)
        })
        .transpose()?;
    if matches!(fit, Fit::Coupled) {
        coupled::reconcile(&mut rows)?;
    }
    for row in rows {
        for j in (0..row.x.len() - 1).step_by(3) {
            let first = pieces.len();
            pieces.extend(partition(&row, j, &b, &floor, round.as_ref())?);
            let here = first..pieces.len();
            strips_by_cell.resize(here.end, stations.len());
            stations.push(pieces[first].x[0].clone());
            joins::connect(&pieces, prev, here.clone(), &mut joins)?;
            prev = here;
        }
    }
    stations.push(pieces.last().ok_or("mixed_empty")?.x[3].clone());
    let v: Q = pieces.iter().map(Piece::volume).sum();
    let (volume, volume_pi) = match &round {
        Some(r) => r.volume(v),
        None => (v, Q::zero()),
    };
    let cells: Vec<_> = pieces
        .into_iter()
        .map(|p| {
            let mut cell = p.extract();
            if let Some(cap) = &round {
                cap.warp(&p, &mut cell);
            }
            cell
        })
        .collect();
    Ok(direct::Plan {
        cells,
        joins,
        frame: frame.clone(),
        volume,
        volume_pi,
        stations,
        strips_by_cell,
    })
}
