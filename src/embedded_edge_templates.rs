//! Exact planar preparation templates. Results are temporary construction cells,
//! with explicit folded pairs for subsequent persistent-parent assembly.

mod certificate;
mod collar;
mod free_collar;

pub use crate::exact::planar::Point;
use crate::exact::{bezier::Q, planar};
pub use collar::{prepare_collar, prepare_extended_collar, MAX_FAN_QUADS};
use num_traits::{One, Zero};
pub type Quad = [Point; 4];
type Result<T> = std::result::Result<T, TemplateError>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TemplateError {
    InvalidParameter,
    InvalidCorner,
    InvalidFan,
    BudgetExceeded,
    NonConvexSource {
        cell: usize,
    },
    NonConvexCandidate {
        cell: usize,
    },
    NonSimpleBoundary,
    NoExistingDividingRay,
    AmbiguousRayIntersection,
    CoverageMismatch,
    ChangedProtectedCorner {
        point: Point,
        before: usize,
        after: usize,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CellRole {
    Folded,
    Residual,
    Core,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TemplateCell {
    pub quad: Quad,
    /// Conservative construction provenance in the input source quad/fan.
    /// A residual may cross an old internal boundary after junction placement;
    /// the reported owners cover it and do not assert exclusive ownership.
    /// Exterior design lineage is independently resolved from exact traces.
    pub source_owners: Vec<usize>,
    pub role: CellRole,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoldPair {
    pub cells: [usize; 2],
    pub corner: Point,
    pub source_corner: Option<usize>,
    /// Matched parent paths, in the same tangent-parameter order.
    pub outer: [Point; 3],
    pub inner: [Point; 3],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CornerIncidenceChange {
    pub point: Point,
    pub before: usize,
    pub after: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TemplateCertificate {
    pub source_area: Q,
    pub result_area: Q,
    pub minimum_corner_determinant: Q,
    pub boundary_segments: usize,
    pub corner_changes: Vec<CornerIncidenceChange>,
    pub method: &'static str,
    /// Fold scale chosen by the free collar: `A = E + s (R0 - E)` and
    /// `B = E + s (Rq - E)` on the material-boundary rays, `s` at most the
    /// requested collar clearance fraction. `None` for the other templates.
    pub fold_scale: Option<Q>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparedSection {
    pub cells: Vec<TemplateCell>,
    pub folds: Vec<FoldPair>,
    pub certificate: TemplateCertificate,
}

fn cell(quad: Quad, source_owners: Vec<usize>, role: CellRole) -> TemplateCell {
    TemplateCell {
        quad,
        source_owners,
        role,
    }
}

fn bilinear(quad: &Quad, s: &Q, t: &Q) -> Point {
    // Input order is E=(1,1), P=(0,1), I=(0,0), Q=(1,0).
    let weights = [
        s * t,
        (Q::one() - s) * t,
        (Q::one() - s) * (Q::one() - t),
        s * (Q::one() - t),
    ];
    std::array::from_fn(|a| (0..4).map(|i| &weights[i] * &quad[i][a]).sum())
}

fn finish(
    source: &[Quad],
    cells: Vec<TemplateCell>,
    folds: Vec<FoldPair>,
    protected: &[Point],
) -> Result<PreparedSection> {
    let certificate = certificate::certify(source, &cells, protected)?;
    if folds.iter().any(|fold| {
        cells
            .iter()
            .filter(|c| c.quad.contains(&fold.corner))
            .count()
            != 2
    }) {
        return Err(TemplateError::CoverageMismatch);
    }
    Ok(PreparedSection {
        cells,
        folds,
        certificate,
    })
}

/// Single-corner, five-quad template. Only the two design-side portions acquire
/// new boundary vertices. Other protected corner incidences must be unchanged.
pub fn prepare_t1(
    quad: &Quad,
    corner: usize,
    alpha: &Q,
    beta: &Q,
    protected: &[Point],
) -> Result<PreparedSection> {
    if corner >= 4 {
        return Err(TemplateError::InvalidCorner);
    }
    if alpha <= &Q::zero() || alpha >= beta || beta >= &Q::one() {
        return Err(TemplateError::InvalidParameter);
    }
    certificate::strict_sources(std::slice::from_ref(quad))?;
    let rotated: Quad = std::array::from_fn(|i| quad[(corner + i) % 4].clone());
    let [e, p, i, q] = rotated.clone();
    let a = bilinear(&rotated, alpha, &Q::one());
    let b = bilinear(&rotated, &Q::one(), alpha);
    let y = bilinear(&rotated, beta, beta);
    let z = bilinear(&rotated, alpha, beta);
    let zp = bilinear(&rotated, beta, alpha);
    let cells = vec![
        cell(
            [e.clone(), a.clone(), z.clone(), y.clone()],
            vec![0],
            CellRole::Folded,
        ),
        cell(
            [e.clone(), y.clone(), zp.clone(), b.clone()],
            vec![0],
            CellRole::Folded,
        ),
        cell(
            [a.clone(), p, i.clone(), z.clone()],
            vec![0],
            CellRole::Residual,
        ),
        cell(
            [zp.clone(), i.clone(), q, b.clone()],
            vec![0],
            CellRole::Residual,
        ),
        cell(
            [y.clone(), z.clone(), i, zp.clone()],
            vec![0],
            CellRole::Residual,
        ),
    ];
    let fold = FoldPair {
        cells: [0, 1],
        corner: e.clone(),
        source_corner: Some(corner),
        outer: [a, e, b],
        inner: [z, y, zp],
    };
    finish(std::slice::from_ref(quad), cells, vec![fold], protected)
}

/// Four folded pairs and one unsplit core. Inner midpoints are physical affine
/// midpoints, preserving straight inner traces even for non-affine source quads.
pub fn prepare_t2(quad: &Quad, gamma: &Q, protected: &[Point]) -> Result<PreparedSection> {
    let half = Q::new(1.into(), 2.into());
    if gamma <= &Q::zero() || gamma >= &half {
        return Err(TemplateError::InvalidParameter);
    }
    certificate::strict_sources(std::slice::from_ref(quad))?;
    let coordinates = [
        [half.clone(), &half + gamma],
        [&half - gamma, half.clone()],
        [half.clone(), &half - gamma],
        [&half + gamma, half.clone()],
    ];
    let core: Quad = coordinates.map(|p| bilinear(quad, &p[0], &p[1]));
    let mids: Quad = std::array::from_fn(|i| planar::lerp(&quad[i], &quad[(i + 1) % 4], &half));
    let mut cells = Vec::new();
    let mut folds = Vec::new();
    for i in 0..4 {
        let previous = (i + 3) % 4;
        let (e, a, b, z, zp) = (
            quad[i].clone(),
            mids[i].clone(),
            mids[previous].clone(),
            core[i].clone(),
            core[previous].clone(),
        );
        let y = planar::lerp(&z, &zp, &half);
        let first = cells.len();
        cells.push(cell(
            [e.clone(), a.clone(), z.clone(), y.clone()],
            vec![0],
            CellRole::Folded,
        ));
        cells.push(cell(
            [e.clone(), y.clone(), zp.clone(), b.clone()],
            vec![0],
            CellRole::Folded,
        ));
        folds.push(FoldPair {
            cells: [first, first + 1],
            corner: e.clone(),
            source_corner: Some(i),
            outer: [a, e, b],
            inner: [z, y, zp],
        });
    }
    cells.push(cell(core, vec![0], CellRole::Core));
    finish(std::slice::from_ref(quad), cells, folds, protected)
}
