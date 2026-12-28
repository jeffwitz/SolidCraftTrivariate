//! A rational cubic across the fillet, with a polynomial fit along the
//! edge. The two boundary curves are exact restrictions of their supports.
use super::support::Face;
use super::*;
use crate::exact::polynomial::{self as poly, add, mul, scale, sub, Polynomial as P};
mod fit;
mod proof;
mod surface;
type Curve = [P; 3];
fn int(n: i64) -> Q {
    Q::from_integer(n.into())
}

struct Rail {
    // Position p/d, support derivatives du/d² and dv/d².
    p: Curve,
    d: P,
    du: Curve,
    dv: Curve,
    tangent: Curve,
}
impl Rail {
    fn new(face: &Face, uv: [&P; 2], alpha: P, beta: P) -> Result<Self> {
        let trace = |n: &Net| poly::patch_trace(&n.points, n.shape, uv);
        let h = trace(&face.net)?;
        let d = h[3].clone();
        let p = from_fn(|i| h[i].clone());
        let derivative = |n: &Net| -> Result<Curve> {
            let v = trace(n)?;
            Ok(from_fn(|i| sub(&mul(&d, &v[i]), &mul(&v[3], &p[i]))))
        };
        let du = derivative(&face.du)?;
        let dv = derivative(&face.dv)?;
        let tangent = from_fn(|i| add(&mul(&alpha, &du[i]), &mul(&beta, &dv[i])));
        Ok(Self {
            p,
            d,
            du,
            dv,
            tangent,
        })
    }
}
struct Model {
    x: [P; 6],
    w: P,
    rails: [Rail; 2],
}

/// Rational tensor Bézier surface. The station coordinate varies slowly
/// in storage, the transverse arc coordinate varies fastest.
#[derive(Clone, Debug)]
pub struct Envelope {
    pub degrees: [usize; 2],
    pub controls: Vec<[Q; 4]>,
    /// Normalized support parameters (station, transverse) in Bernstein form.
    pub trims: [Vec<[Q; 2]>; 2],
    pub radius: Q,
    pub max_deviation_mm: Q,
    pub max_contact_deviation_mm: Q,
    pub proof_intervals: usize,
}

/// Use the same selection and interval convention as certify_path.
/// Build one global patch independently of the number of proof boxes.
pub fn construct(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
    degree: usize,
) -> Result<Envelope> {
    let s = setup(body, parent, k, upper, station, radius, pieces)?;
    single(&s, degree, pieces, false)
}

pub(super) fn single(s: &Setup, degree: usize, pieces: usize, section: bool) -> Result<Envelope> {
    let model = fit::model(s, degree, section)?;
    certify_model(s, model, degree, pieces, &mut None)
}

fn certify_model(
    s: &Setup,
    model: Model,
    degree: usize,
    pieces: usize,
    previous: &mut Option<[I; 6]>,
) -> Result<Envelope> {
    let (degrees, controls) = surface::patch(&s.frame, &model)?;
    let trims = surface::trims(s, &model, degree)?;
    let (max_contact_deviation_mm, max_deviation_mm) = proof::certify(s, &model, pieces, previous)?;
    Ok(Envelope {
        degrees,
        controls,
        trims,
        radius: s.frame.radius.clone(),
        max_contact_deviation_mm,
        max_deviation_mm,
        proof_intervals: pieces,
    })
}

// Use one frame and carry the endpoint enclosure across all span breaks.
pub(super) fn smooth(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
    spans: usize,
) -> Result<Vec<Envelope>> {
    let count = pieces
        .checked_mul(spans)
        .ok_or("invalid contact path budget")?;
    let mut s = setup(body, parent, k, upper, station, radius, count)?;
    let nets = fit::quadratic(&s, spans)?;
    let step = (&s.hi - &s.lo) / Q::from_integer(spans.into());
    let mut previous = None;
    let mut result = Vec::with_capacity(spans);
    for net in nets {
        s.hi = &s.lo + &step;
        let model = fit::project(&s, &net)?;
        result.push(certify_model(&s, model, 2, pieces, &mut previous)?);
        s.lo = s.hi.clone();
    }
    Ok(result)
}
