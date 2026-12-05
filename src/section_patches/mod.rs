//! Few-patch sections without triangulation (owner rule of 2026-12-05).
//!
//! A `sketch_layers_v2` section is cut by straight segments (up to four per
//! hole or pocket contour, one per reentrant outline corner) into simply
//! connected faces. Each face becomes one tensor patch whose four sides are
//! the exact contour and cut pieces (curves stay curves, intermediate
//! corners are C0 joints), mapped by a rational Coons combination and
//! extruded over each z layer. Every Bézier cell of every patch is certified
//! with an exact spatial Jacobian certificate.
//!
//! Phase 1 of `docs/plans/2026-12-05-few-patch-sections.md`: the planner and
//! its certificates. Global coverage is checked by construction of the
//! arrangement (selection uses floating tangents) and is not yet certified;
//! serialization as `native_nurbs_body_v1` parents is phase 2.

mod coons;
mod cuts;
mod faces;
mod geometry;

use crate::exact::bezier::Q;
use crate::json::Json;
pub use crate::spatial_certificate::CertificateStatus;
pub use coons::{CoonsPatch, PatchCell};
use geometry::*;

/// A piece of a contour with the design entity it comes from.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    pub controls: Vec<H>,
    pub entity: String,
}

#[derive(Clone, Debug)]
pub(crate) struct Contour {
    pub pieces: Vec<Piece>,
}

impl Contour {
    /// Floating signed area (selection only).
    pub(crate) fn orientation(&self) -> f64 {
        let polyline: Vec<[f64; 2]> = self
            .pieces
            .iter()
            .flat_map(|p| {
                let s = samples(&p.controls, 16);
                s[..s.len() - 1].to_vec()
            })
            .collect();
        let n = polyline.len();
        (0..n)
            .map(|i| {
                let (a, b) = (polyline[i], polyline[(i + 1) % n]);
                a[0] * b[1] - b[0] * a[1]
            })
            .sum()
    }

    fn polyline(&self) -> Vec<[f64; 2]> {
        self.pieces
            .iter()
            .flat_map(|p| {
                let s = samples(&p.controls, 32);
                s[..s.len() - 1].to_vec()
            })
            .collect()
    }
}

/// One patch of one z layer.
#[derive(Clone, Debug)]
pub struct SectionPatch {
    pub face: usize,
    pub z: [Q; 2],
    pub patch: CoonsPatch,
}

#[derive(Clone, Debug)]
pub struct SectionPlan {
    pub faces: usize,
    pub cuts: usize,
    pub patches: Vec<SectionPatch>,
}

impl SectionPlan {
    pub fn certified(&self) -> bool {
        self.patches
            .iter()
            .all(|p| p.patch.status == CertificateStatus::Valid)
    }
}

/// Plan the few-patch section of a `sketch_layers_v2` recipe.
pub fn plan(recipe: &Json) -> Result<SectionPlan, &'static str> {
    let sketch = crate::curved_skeleton::parse_section(recipe)?;
    let contour = |l: &crate::curved_skeleton::Loop| Contour {
        pieces: l
            .spans
            .iter()
            .map(|s| Piece {
                controls: s.controls.clone(),
                entity: s.entity_id.clone(),
            })
            .collect(),
    };
    let mut contours = vec![contour(&sketch.outer)];
    contours.extend(sketch.operations.iter().map(|op| contour(&op.contour)));
    let cuts = cuts::cuts(&mut contours)?;
    let arrangement = faces::arrangement(&contours, &cuts);
    let faces = faces::faces(&arrangement);
    // z layers from the operation intervals.
    let mut levels = vec![Q::from_integer(0.into()), sketch.height.clone()];
    for op in &sketch.operations {
        levels.extend(op.z.iter().cloned());
    }
    levels.sort();
    levels.dedup();
    let polylines: Vec<Vec<[f64; 2]>> = contours.iter().map(Contour::polyline).collect();
    let mut patches = Vec::new();
    for (f, face) in faces.iter().enumerate() {
        if !inside(&polylines[0], face.probe) {
            continue;
        }
        for layer in levels.windows(2) {
            let removed = sketch.operations.iter().enumerate().any(|(k, op)| {
                !op.add
                    && op.z[0] <= layer[0]
                    && layer[1] <= op.z[1]
                    && inside(&polylines[k + 1], face.probe)
            });
            if removed {
                continue;
            }
            let pieces = face.sides.iter().map(|(c, _)| c.clone()).collect();
            let patch = coons::patch(pieces, [layer[0].clone(), layer[1].clone()])?;
            patches.push(SectionPatch {
                face: f,
                z: [layer[0].clone(), layer[1].clone()],
                patch,
            });
        }
    }
    Ok(SectionPlan {
        faces: faces.len(),
        cuts: cuts.len(),
        patches,
    })
}
