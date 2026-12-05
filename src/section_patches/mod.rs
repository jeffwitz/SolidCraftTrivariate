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

struct Item {
    face: faces::Face,
    layers: Vec<bool>,
    certified: bool,
}

fn pieces(face: &faces::Face) -> Vec<Vec<H>> {
    face.sides.iter().map(|(c, _)| c.clone()).collect()
}

/// Whether the face's patch certifies (the planar map does not depend on the
/// layer: unit height).
fn certified_patch(face: &faces::Face) -> bool {
    let unit = [Q::from_integer(0.into()), Q::from_integer(1.into())];
    matches!(coons::patch(pieces(face), unit), Ok(p) if p.status == CertificateStatus::Valid)
}

/// Merge faces that share one cut and the same material layers while the
/// merged patch certifies: uncertified faces first, then for compactness.
fn merge_faces(arrangement: &faces::Arrangement, items: &mut Vec<Item>) {
    let mut tried = std::collections::BTreeSet::new();
    loop {
        let mut pairs: Vec<(usize, usize)> = (0..items.len())
            .flat_map(|i| (i + 1..items.len()).map(move |j| (i, j)))
            .filter(|&(i, j)| items[i].layers == items[j].layers)
            .collect();
        pairs.sort_by_key(|&(i, j)| (items[i].certified && items[j].certified, i, j));
        let mut merged = false;
        for (i, j) in pairs {
            let key = {
                let mut k = [items[i].face.cycle.clone(), items[j].face.cycle.clone()];
                k.sort();
                k
            };
            if !tried.insert(key) {
                continue;
            }
            let Some(union) = arrangement.merge(&items[i].face, &items[j].face) else {
                continue;
            };
            if certified_patch(&union) {
                items[i].face = union;
                items[i].certified = true;
                items.remove(j);
                merged = true;
                break;
            }
        }
        if !merged {
            return;
        }
    }
}

/// Plan the few-patch section of a `sketch_layers_v2` recipe.
pub fn plan(recipe: &Json) -> Result<SectionPlan, &'static str> {
    // Both turning orders of the cuts around holes; the first fully
    // certified plan, otherwise the one with the fewest uncertified patches.
    let first = plan_with(recipe, false);
    if matches!(&first, Ok(p) if p.certified()) {
        return first;
    }
    let second = plan_with(recipe, true);
    let uncertified = |p: &Result<SectionPlan, &'static str>| match p {
        Ok(p) => p
            .patches
            .iter()
            .filter(|x| x.patch.status != CertificateStatus::Valid)
            .count(),
        Err(_) => usize::MAX,
    };
    if uncertified(&second) < uncertified(&first) {
        second
    } else {
        first
    }
}

fn plan_with(recipe: &Json, mirror: bool) -> Result<SectionPlan, &'static str> {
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
    let cuts = cuts::cuts(&mut contours, mirror)?;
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
    let layers: Vec<[Q; 2]> = levels
        .windows(2)
        .map(|l| [l[0].clone(), l[1].clone()])
        .collect();
    let material = |face: &faces::Face| -> Vec<bool> {
        layers
            .iter()
            .map(|layer| {
                !sketch.operations.iter().enumerate().any(|(k, op)| {
                    !op.add
                        && op.z[0] <= layer[0]
                        && layer[1] <= op.z[1]
                        && inside(&polylines[k + 1], face.probe)
                })
            })
            .collect()
    };
    let mut items: Vec<Item> = Vec::new();
    for face in faces {
        if !inside(&polylines[0], face.probe) {
            continue;
        }
        let layers = material(&face);
        if !layers.iter().any(|&m| m) {
            continue;
        }
        if !arrangement.is_simple(&face) {
            return Err("section_patches_face_not_simply_connected");
        }
        let certified = certified_patch(&face);
        items.push(Item {
            face,
            layers,
            certified,
        });
    }
    let total_faces = items.len();
    merge_faces(&arrangement, &mut items);
    let mut patches = Vec::new();
    for (f, item) in items.iter().enumerate() {
        for (layer, &present) in layers.iter().zip(&item.layers) {
            if present {
                patches.push(SectionPatch {
                    face: f,
                    z: layer.clone(),
                    patch: coons::patch(pieces(&item.face), layer.clone())?,
                });
            }
        }
    }
    let faces = total_faces;
    Ok(SectionPlan {
        faces,
        cuts: cuts.len(),
        patches,
    })
}
