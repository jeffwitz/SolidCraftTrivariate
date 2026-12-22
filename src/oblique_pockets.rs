//! Whole-face arrangement of two translated graph strips. The clipping
//! graph is polynomial in the same parameter as the lower wall. The two
//! lateral wings carry the full arrangement across each footprint end.
mod input;
mod sources;
use crate::{
    bracket::BracketBlock,
    exact::{bezier::Q, vector::encode_homogeneous_q},
    incidence::{enumerate_faces, BlockSide, Incidence},
    json::Json,
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
    stations::Frame,
};
use num_traits::{One, Signed, Zero};
pub use sources::Source;
use std::{array::from_fn, collections::BTreeMap};
type Result<T> = std::result::Result<T, &'static str>;

struct Tool {
    owner: String,
    slope: Q,
    depth: Q,
}
struct Span {
    x: [Q; 3],
    y: [Q; 3],
}
struct Design {
    x: [Q; 2],
    y: [Q; 2],
    z: [Q; 2],
    spans: Vec<Span>,
    a: Tool,
    b: Tool,
    base: Q,
    width: Q,
    frame: Frame,
}

/// The four consecutive slabs have five possible bands. Inside the
/// footprint omit exactly the intervals occupied by at least one tool.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Slab {
    Approach,
    Reversed,
    Deep,
    Stock,
}
use Slab::*;
impl Slab {
    fn bands(self, wing: bool) -> &'static [usize] {
        match (self, wing) {
            (Approach | Reversed, false) => &[0, 4],
            (Deep, false) => &[0, 1, 4],
            _ => &[0, 1, 2, 3, 4],
        }
    }
}
struct Row {
    z: Q,
    y: [Q; 6],
}
type Column = [Row; 5];

impl Design {
    /// Form all event *coefficients* by affine combinations of the same
    /// quadratic graph. Strict order of the Bernstein coefficients suffices
    /// everywhere, including between knots and at both blind floors.
    fn column(&self, f: &Q, wing: bool) -> Result<Column> {
        let Self {
            a,
            b,
            base,
            width,
            y,
            z,
            ..
        } = self;
        let gap = base - f;
        let speed = &a.slope - &b.slope;
        let meet = &gap / &speed;
        let offset = &speed * &b.depth - &gap;
        if !gap.is_positive() || gap >= *width || meet >= b.depth {
            return Err("oblique opening or crossing not strictly internal");
        }
        let row = |t: &Q, active: bool, approach: bool| {
            let al = f + &a.slope * t;
            let bl = base + &b.slope * t;
            let (lo, hi) = if approach {
                (al.clone(), &bl + width)
            } else {
                (bl.clone(), &al + width)
            };
            let (m, n) = if !active {
                (al, &bl + width)
            } else if wing {
                // Only on a wing (constant f). Interpolate two interior
                // lines to the exposed width breakpoints of the shallow
                // floor. Never multiply polynomial wall and time in x.
                let half = width / (Q::one() + Q::one());
                let quarter = &half / (Q::one() + Q::one());
                let r = t / &b.depth;
                (
                    &bl + &half + &r * (&offset - &half),
                    &bl + width - &quarter + &r * quarter,
                )
            } else {
                // The two middle bands do not exist in this open interval.
                (lo.clone(), hi.clone())
            };
            Row {
                z: &z[1] - t,
                y: [y[0].clone(), lo, m, n, hi, y[1].clone()],
            }
        };
        let mut bottom = row(&a.depth, false, false);
        bottom.z = z[0].clone();
        let rows = [
            row(&Q::zero(), true, true),
            row(&meet, true, false),
            row(&b.depth, false, false),
            row(&a.depth, false, false),
            bottom,
        ];
        for (i, r) in rows.iter().enumerate() {
            if r.y
                .windows(2)
                .enumerate()
                .any(|(band, p)| (wing || i >= 2 || band == 0 || band == 4) && p[0] >= p[1])
            {
                return Err("oblique wall or separator order not certified");
            }
        }
        Ok(rows)
    }
    fn place(&self, x: &Q, y: &Q, z: &Q) -> [Q; 4] {
        let Frame {
            origin,
            axes: [u, v, w],
        } = &self.frame;
        from_fn(|k| {
            if k == 3 {
                Q::one()
            } else {
                &origin[k] + x * &u[k] + y * &v[k] + z * &w[k]
            }
        })
    }
    fn zone(&self, out: &mut Arrangement, name: &str, s: &Span, wing: Option<bool>) -> Result<()> {
        let columns =
            s.y.each_ref()
                .map(|f| self.column(f, wing.is_some()))
                .into_iter()
                .collect::<Result<Vec<_>>>()?;
        for (level, (slab, label)) in [
            (Approach, "before_cross"),
            (Reversed, "after_cross"),
            (Deep, "first_floor"),
            (Stock, "full"),
        ]
        .into_iter()
        .enumerate()
        {
            for &band in slab.bands(wing.is_some()) {
                // Preserve piece handles, including the compact numbering
                // of the two outer bands before the shallow floor.
                let piece = if wing.is_none() && matches!(slab, Approach | Reversed) && band == 4 {
                    1
                } else {
                    band
                };
                let id = format!("{name}_{label}_band{piece}");
                let mut net = Vec::new();
                for (x, c) in s.x.iter().zip(&columns) {
                    for row in &c[level..=level + 1] {
                        for y in &row.y[band..=band + 1] {
                            net.push(self.place(x, y, &row.z));
                        }
                    }
                }
                self.label(&mut out.sources, &id, wing, slab, band);
                out.blocks.push(BracketBlock {
                    id,
                    degrees: [2, 1, 1],
                    controls: encode_homogeneous_q(&net)?,
                });
            }
        }
        Ok(())
    }
    fn wing(&self, upper: bool) -> Span {
        let p = &self.spans[if upper { self.spans.len() - 1 } else { 0 }];
        let (lo, hi, h) = if upper {
            (&p.x[2], &self.x[1], &p.y[2])
        } else {
            (&self.x[0], &p.x[0], &p.y[0])
        };
        Span {
            x: [lo.clone(), (lo + hi) / (Q::one() + Q::one()), hi.clone()],
            y: from_fn(|_| h.clone()),
        }
    }
    fn partition(&self) -> Result<Arrangement> {
        let required = [Approach, Reversed, Deep, Stock]
            .iter()
            .map(|slab| slab.bands(true).len() * 2 + slab.bands(false).len() * self.spans.len())
            .sum::<usize>();
        if required > crate::exact::spline::MAX_EXTRACTED_CELLS {
            return Err("oblique arrangement exceeds the cell budget");
        }
        let mut out = Arrangement::default();
        self.zone(&mut out, "left_wing", &self.wing(false), Some(false))?;
        for (i, s) in self.spans.iter().enumerate() {
            let name = if i == 0 {
                "interior_left".into()
            } else if i + 1 == self.spans.len() {
                "interior_right".into()
            } else {
                format!("interior_{i}")
            };
            self.zone(&mut out, &name, s, None)?;
        }
        self.zone(&mut out, "right_wing", &self.wing(true), Some(true))?;
        Ok(out)
    }
}

#[derive(Default)]
struct Arrangement {
    blocks: Vec<BracketBlock>,
    sources: BTreeMap<BlockSide, Source>,
}
/// Exact source bindings of the exterior and the closed-domain spatial
/// certificate for a reconstructed block complex.
pub struct CertifiedPockets {
    pub blocks: Vec<BracketBlock>,
    pub incidence: Incidence,
    pub sources: BTreeMap<BlockSide, Source>,
    pub determinant_lower_bound_mm3: f64,
}

/// Construct, certify and bind all faces of the input design. Disjointness
/// follows from the strict event and wall orders; a Jacobian alone would not
/// suffice. Check incidence against the boundary predicted before stitching.
pub fn certify_oblique_pockets(recipe: &Json) -> Result<CertifiedPockets> {
    let Arrangement { blocks, sources } = input::read(recipe)?.partition()?;
    let incidence = enumerate_faces(&blocks)?;
    if !incidence.collapsed.is_empty() || !sources.keys().eq(incidence.exterior.iter()) {
        return Err("unexpected oblique pocket face or incomplete interface");
    }
    let mut lower = f64::INFINITY;
    for block in &blocks {
        let cert = certify_spatial(block.degrees, &block.controls, CertificateBudget::default());
        let Some(bound) = cert.determinant_lower_bound_mm3 else {
            return Err("oblique pocket chart lacks a strict Jacobian certificate");
        };
        if cert.status != CertificateStatus::Valid || !bound.is_finite() || bound <= 0.0 {
            return Err("oblique pocket Jacobian not certified");
        }
        lower = lower.min(bound);
    }
    Ok(CertifiedPockets {
        blocks,
        incidence,
        sources,
        determinant_lower_bound_mm3: lower,
    })
}
/// Build only the blocks, retaining the same mandatory audit.
pub fn build_oblique_blind_pockets(recipe: &Json) -> Result<Vec<BracketBlock>> {
    Ok(certify_oblique_pockets(recipe)?.blocks)
}
/// Replay the complete request rather than guessing dimensions from blocks.
pub fn audit_oblique_blind_pockets(recipe: &Json, blocks: &[BracketBlock]) -> Result<()> {
    if blocks != build_oblique_blind_pockets(recipe)? {
        return Err("oblique_blind_pocket_coefficients_mismatch");
    }
    Ok(())
}
