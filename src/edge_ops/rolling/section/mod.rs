//! A new, explicitly sectioned solid. Its two closing surfaces follow the
//! independent support stations. It never replaces a full-length parent.
mod certify;
pub(super) mod charts;
mod spans;
use super::super::trihedral;
use super::envelope::Envelope;
use super::*;
use crate::{
    exact::bezier,
    json::{object, Json},
    nurbs_body::DesignBoundaryRegion,
};
type Point = [Q; 3];
type H = [Q; 4];
type Quad = [[Q; 2]; 4]; // t varies fastest, then the radial layer
type Block = [Point; 8];
type Result<T> = std::result::Result<T, &'static str>;

pub struct RoundedSection {
    pub body: WideNurbsBody,
    pub max_deviation_mm: Q,
    pub max_contact_deviation_mm: Q,
}

struct Section<'a> {
    source: &'a WideNurbsVolume,
    env: &'a Envelope,
    k: usize,
    upper: [bool; 2],
    cut: [Q; 2],
    owners: [[&'a DesignBoundaryRegion; 2]; 2],
}
impl Section<'_> {
    fn axis(&self, i: usize) -> usize {
        (self.k + i + 1) % 3
    }
    fn inward(&self, i: usize, x: &Q) -> Q {
        if self.upper[i] {
            Q::one() - x
        } else {
            x.clone()
        }
    }
    fn label(&self, side: trihedral::Side, op: &str) -> Result<DesignBoundaryRegion> {
        let points = side.points;
        let region = side.region;
        for i in 0..2 {
            for high in [false, true] {
                if points.iter().all(|p| {
                    if high {
                        p[i + 1].is_one()
                    } else {
                        p[i + 1].is_zero()
                    }
                }) {
                    let f = self.owners[i][high as usize];
                    return Ok(DesignBoundaryRegion {
                        region,
                        feature: f.feature.clone(),
                        lineage: f.lineage.clone(),
                        metadata: trihedral::metadata(f),
                    });
                }
            }
        }
        let role = if points.iter().all(|p| p[0].is_zero()) {
            "section_start"
        } else if points.iter().all(|p| p[0].is_one()) {
            "section_end"
        } else if (0..2).any(|i| {
            points.iter().all(|p| {
                &p[i + 1] / &self.cut[i] + Q::from_integer(3.into()) * &p[2 - i] / &self.cut[1 - i]
                    == Q::one()
            })
        }) {
            "rolling_surface"
        } else {
            return Err("unmatched internal rolling wall");
        };
        let sources = self.owners.iter().map(|x| x[0].lineage.clone()).collect();
        Ok(DesignBoundaryRegion {
            region,
            feature: format!("{op}/{role}"),
            lineage: object([
                ("operation_id", Json::String(op.into())),
                ("role", Json::String(role.into())),
                ("sources", Json::Array(sources)),
            ]),
            metadata: object([]),
        })
    }
}

// Dyadic logical setbacks depend only on transverse rail coordinates.
// These affect the internal chart proof, never the two support trims.
fn layout(env: &Envelope, upper: [bool; 2]) -> Result<[Q; 2]> {
    setbacks(from_fn(|i| {
        let t = bezier::evaluate(&env.trims[i], &Q::new(1.into(), 2.into()))[1].clone();
        if upper[i] {
            Q::one() - t
        } else {
            t
        }
    }))
}
pub(super) fn setbacks(sizes: [Q; 2]) -> Result<[Q; 2]> {
    let mut cut = from_fn(|_| Q::zero());
    for (i, size) in sizes.into_iter().enumerate() {
        if !size.is_positive() {
            return Err("empty rolling setback");
        }
        let mut unit = Q::one();
        while unit > size {
            unit /= Q::from_integer(2.into());
        }
        let step = unit / Q::from_integer(8.into());
        cut[i] = (&size / &step).round() * step;
        if &cut[i] * Q::from_integer(3.into()) >= Q::one() {
            return Err("insufficient core for rolling transition");
        }
    }
    Ok(cut)
}

/// Construct a new closed section of a single polynomial source between the
/// two contact stations. The physical radius and support selection have
/// exactly the same meaning as in the rolling-envelope operation.
pub fn construct(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
    degree: usize,
    op: &str,
) -> Result<RoundedSection> {
    if (1..=crate::exact::spline::MAX_DEGREE).contains(&degree)
        && (1..=crate::exact::spline::MAX_EXTRACTED_CELLS).contains(&pieces)
        && rational(station[0]) > Q::zero()
        && rational(station[1]) < Q::one()
        && rational(station[0]) < rational(station[1])
    {
        if let Some(env) = super::straight::exact(body, parent, k, upper, station, radius)? {
            return straight_body(body, parent, k, upper, op, env);
        }
    }
    build(body, parent, k, upper, op, || {
        let s = setup(body, parent, k, upper, station, radius, pieces)?;
        Ok(vec![super::envelope::single(&s, degree, pieces, true)?])
    })
}

/// Keep a single set of parents over all equal station spans. Interior
/// knots retain at least one continuous derivative. Proof count per span.
pub fn smooth(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
    spans: usize,
    op: &str,
) -> Result<RoundedSection> {
    build(body, parent, k, upper, op, || {
        super::envelope::smooth(body, parent, k, upper, station, radius, pieces, spans)
    })
}

fn build(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    op: &str,
    envelopes: impl FnOnce() -> Result<Vec<Envelope>>,
) -> Result<RoundedSection> {
    trihedral::identity(body, op)?;
    body.validate_structure()?;
    let source = body.parent(parent)?;
    if k >= 3
        || source.shape != source.degrees.map(|d| d + 1)
        || source
            .controls
            .iter()
            .any(|h| h[3] != source.controls[0][3])
    {
        return Err("rounded section requires one polynomial Bezier source and a valid axis");
    }
    let owner = |i: usize, far: bool| -> Result<&DesignBoundaryRegion> {
        let mut faces = body.boundary_regions.iter().filter(|f| {
            f.region.parent_id == parent
                && f.region.axis == (k + 1 + i) % 3
                && f.region.upper == (upper[i] ^ far)
        });
        let f = faces.next().ok_or("missing support owner")?;
        if faces.next().is_some() {
            return Err("ambiguous section face ownership");
        }
        Ok(f)
    };
    let owners = [
        [owner(0, false)?, owner(0, true)?],
        [owner(1, false)?, owner(1, true)?],
    ];
    let patches = envelopes()?;
    let cut = layout(&patches[patches.len() / 2], upper)?;
    let section = |env| Section {
        source,
        env,
        k,
        upper,
        cut: cut.clone(),
        owners,
    };
    let first = section(&patches[0]);
    let mut sets = vec![];
    let mut cells = vec![];
    // A single witness must cover the entire prism, including all
    // station spans. Never choose a different metric per cell.
    let mut witnesses = [true; 2];
    for env in &patches {
        let (reference, parents) = section(env).build(op, patches.len() > 1, &mut witnesses)?;
        cells = reference;
        sets.push(parents);
    }
    let parents = spans::join(sets)?;
    let result = trihedral::sew_cells(&cells, parents, |face| first.label(face, op))?;
    Ok(RoundedSection {
        body: result,
        max_deviation_mm: patches
            .iter()
            .map(|p| &p.max_deviation_mm)
            .max()
            .unwrap()
            .clone(),
        max_contact_deviation_mm: patches
            .iter()
            .map(|p| &p.max_contact_deviation_mm)
            .max()
            .unwrap()
            .clone(),
    })
}

pub(super) fn straight_body(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    op: &str,
    env: Envelope,
) -> Result<RoundedSection> {
    build(body, parent, k, upper, op, || Ok(vec![env]))
}
