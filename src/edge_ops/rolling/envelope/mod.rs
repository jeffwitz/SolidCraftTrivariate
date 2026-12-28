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
    let model = fit::model(&s, degree)?;
    let (degrees, controls) = surface::patch(&s.frame, &model)?;
    let trims = surface::trims(&s, &model, degree)?;
    let (max_contact_deviation_mm, max_deviation_mm) = proof::certify(&s, &model, pieces)?;
    Ok(Envelope {
        degrees,
        controls,
        trims,
        radius: s.frame.radius,
        max_contact_deviation_mm,
        max_deviation_mm,
        proof_intervals: pieces,
    })
}
