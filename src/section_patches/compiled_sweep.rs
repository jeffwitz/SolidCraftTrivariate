//! U1: one multispan native parent per certified section chart. The plan is
//! consumed during compilation. Only certificates and lineage survive next
//! to the immutable body; there is no second lattice for the solver.
mod cavity;
mod collar;
mod surgery;
use super::native::{lineage, ratio};
use crate::{
    analysis_annulus::Element,
    analysis_recipe::{plan, Column, Trace, View},
    constraint_system::Ratio,
    exact::{
        bezier::Q,
        sweep::{Proof, Result},
    },
    incidence::Orientation,
    json::{object, Json},
    nurbs_body::{codec::text, DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};
use std::{collections::BTreeMap, sync::Arc};

pub(super) const CONTEXT: &str = "compiled-straight-sweep:exact-closed-50";

pub(super) const LOCAL: &str = "compiled-core-insert:exact-closed-50";

#[derive(Clone, Debug)]
struct Certificate {
    bounds: Vec<Proof>,
    wall: Option<(usize, usize, Trace)>,
}

#[derive(Debug)]
pub(super) struct Compiled {
    pub body: Arc<NurbsBody>,
    certificates: Vec<Certificate>,
    pub local: bool,
    pub cap: Option<super::CapTreatment>,
    stock: String,
    opening: Option<String>,
    layers: usize,
    floor_layer: Option<usize>,
}

// Each span has degree two in z. Store each shared endpoint once, with
// multiplicity two at the exact fractional height. Do not assign a parent
// identity to a proof cell. Short disk columns end at the physical floor.
fn parent(i: usize, elements: &[Element]) -> Result<NurbsVolume> {
    pack(format!("sweep_{i}"), elements, false)
}

fn pack(id: String, elements: &[Element], uniform_clock: bool) -> Result<NurbsVolume> {
    let degrees = elements[0].degree;
    let mut shape = degrees.map(|d| d + 1);
    shape[2] = 2 * elements.len() + 1;
    let mut knots =
        degrees.map(|d| [vec![Ratio::zero(); d + 1], vec![Ratio::one(); d + 1]].concat());
    let top = |e: &Element| &e.net[2][2] / &e.net[2][3];
    let height = top(&elements[elements.len() - 1]);
    let mut z = vec![Ratio::zero(); 3];
    for (i, e) in elements.iter().enumerate() {
        let t = if uniform_clock {
            Q::new((i + 1).into(), elements.len().into())
        } else {
            top(e) / &height
        };
        z.extend([ratio(&t)?; 2]);
    }
    z.push(Ratio::one());
    knots[2] = z;
    let mut controls = Vec::new();
    for k in 0..shape[0] * shape[1] {
        controls.push(elements[0].net[3 * k].clone());
        for e in elements {
            controls.extend_from_slice(&e.net[3 * k + 1..3 * k + 3]);
        }
    }
    NurbsVolume::from_exact(id, degrees, knots, shape, &controls)
        .map_err(|_| "sweep parent outside exact native storage")
}

/// The planner fixes every section corner weight to one. Undo only the
/// *single* common integer gauge chosen by exact native extraction.
fn extract(parent: &NurbsVolume, cert: &Certificate) -> Result<Column> {
    let cells = parent
        .extract_bezier()
        .map_err(|_| "sweep extraction failed")?;
    if cells.len() != cert.bounds.len() {
        return Err("sweep span count changed");
    }
    let elements = cells
        .into_iter()
        .zip(&cert.bounds)
        .map(|(cell, proof)| {
            let gauge = cell.block.controls[0][3];
            let net = cell
                .block
                .controls
                .into_iter()
                .map(|h| h.map(|x| Q::new(x.into(), gauge.into())))
                .collect();
            Element {
                degree: cell.block.degrees,
                net,
                proof: proof.clone(),
            }
        })
        .collect();
    Ok(Column {
        elements,
        wall: cert.wall.clone(),
    })
}

fn region(p: &NurbsVolume, axis: usize, upper: bool) -> Result<BoundaryRegion> {
    BoundaryRegion::whole(p, axis, upper).map_err(|_| "invalid sweep side")
}

fn boundary(
    recipe: &Json,
    plan: &View,
    column: &Column,
    p: &NurbsVolume,
) -> Result<Vec<DesignBoundaryRegion>> {
    let mut faces = Vec::new();
    let cut = || {
        recipe
            .field("operations")?
            .items()?
            .first()
            .ok_or("missing sweep cut")?
            .field("id")?
            .text()
    };
    for upper in [false, true] {
        let (feature, op, role) = if !upper {
            ("start".into(), &plan.stock, "cap_start")
        } else if column.elements.len() == plan.layers {
            ("end".into(), &plan.stock, "cap_end")
        } else {
            (
                format!("feature/{}/lower", cut()?),
                plan.opening.as_ref().ok_or("missing sweep removal")?,
                "pocket_floor",
            )
        };
        faces.push(DesignBoundaryRegion {
            region: region(p, 2, upper)?,
            feature,
            lineage: lineage(op, role, None),
            metadata: object([]),
        });
    }
    if let Some((side, first, t)) = &column.wall {
        let (feature, role) = if *side == 1 {
            (
                format!("outer/{}", recipe.field("outer")?.field("id")?.text()?),
                "lateral",
            )
        } else {
            (
                format!("feature/{}/wall", cut()?),
                if *first == 0 {
                    "through_wall"
                } else {
                    "pocket_wall"
                },
            )
        };
        let mut wall = region(p, 0, *side == 1)?;
        wall.domain[1][0] = p.knots[2][2 + 2 * first];
        // Unlike the legacy affine source_domain, the sketch parameter can
        // have a fractional-linear clock. Preserve that clock explicitly.
        faces.push(DesignBoundaryRegion {
            region: wall,
            feature,
            lineage: lineage(&t.operation, role, Some(&t.entity)),
            metadata: object([(
                "sketch_clock",
                object([
                    (
                        "endpoints",
                        Json::Array(t.interval.iter().map(|x| text(x.to_string())).collect()),
                    ),
                    ("ratio", text(t.clock_ratio.to_string())),
                ]),
            )]),
        });
    }
    Ok(faces)
}

// Every vertical join preserves the height direction. Identify the section
// trace by *all* its oriented homogeneous coefficients. The native comparator
// then certifies the complete two-dimensional restricted traces.
fn incidence(parents: &[NurbsVolume], plan: &View, local: bool) -> Result<Vec<VolumeInterface>> {
    let mut edges = BTreeMap::<_, Vec<_>>::new();
    // Elevate keys only, never the neighbouring native controls. The
    // subsequent native audit checks the full vertical traces as well.
    let degree = parents
        .iter()
        .flat_map(|p| &p.degrees[..2])
        .max()
        .copied()
        .ok_or("empty body")?;
    for (p, column) in parents.iter().zip(&plan.columns) {
        let e = &column.elements[0];
        for axis in 0..2 {
            for upper in [false, true] {
                let mut side = region(p, axis, upper)?;
                if let Some((s, first, _)) = &column.wall {
                    if axis == 0 && *s == usize::from(upper) {
                        if *first == 0 {
                            continue;
                        }
                        side.domain[1][1] = p.knots[2][2 + 2 * first];
                    }
                }
                let at = usize::from(upper) * e.degree[axis];
                let key: Vec<_> = (0..=e.degree[1 - axis])
                    .map(|j| {
                        let (u, v) = if axis == 0 { (at, j) } else { (j, at) };
                        e.net[3 * (u * (e.degree[1] + 1) + v)].clone()
                    })
                    .collect();
                let key = if local {
                    crate::exact::bezier::elevate(&key, degree)?
                } else {
                    key
                };
                let rev: Vec<_> = key.iter().rev().cloned().collect();
                let reversed = rev < key;
                edges
                    .entry(key.min(rev))
                    .or_default()
                    .push((side, reversed));
            }
        }
    }
    edges
        .into_values()
        .map(|sides| {
            let [(first, a), (second, b)] = sides.try_into().map_err(|_| "unpaired sweep side")?;
            Ok(VolumeInterface {
                first,
                second,
                orientation: Orientation {
                    swap: false,
                    flip_first: a != b,
                    flip_second: false,
                },
            })
        })
        .collect()
}

impl Compiled {
    pub fn new(recipe: &Json) -> Result<Self> {
        // A ray-derived spoke can introduce a large denominator. Keep
        // searching certified correspondences when its whole parent would
        // overflow, never round the spoke or the design geometry.
        let v = plan(recipe, Some(|elements| parent(0, elements).map(drop)))?;
        Self::assemble(recipe, v, &[])
    }

    pub fn context(&self) -> &'static str {
        if self.local {
            LOCAL
        } else {
            CONTEXT
        }
    }

    fn assemble(recipe: &Json, v: View, kept: &[NurbsVolume]) -> Result<Self> {
        let local = !kept.is_empty();
        let mut parents = Vec::new();
        let mut boundary_regions = Vec::new();
        let mut certificates = Vec::new();
        for (i, c) in v.columns.iter().enumerate() {
            let p = if let Some(old) = kept.get(i) {
                old.clone()
            } else if local {
                pack(format!("cavity_{}", i - kept.len()), &c.elements, true)?
            } else {
                parent(i, &c.elements)?
            };
            let cert = Certificate {
                bounds: c.elements.iter().map(|e| e.proof.clone()).collect(),
                wall: c.wall.clone(),
            };
            // Transfer the constructive material and closed-cube proofs by
            // exact coefficient equality, not by resampling the stored solid.
            if extract(&p, &cert)?.elements != c.elements {
                return Err("sweep parent changes certified map");
            }
            boundary_regions.extend(boundary(recipe, &v, c, &p)?);
            parents.push(p);
            certificates.push(cert);
        }
        let interfaces = incidence(&parents, &v, local)?;
        let body = NurbsBody {
            parents,
            interfaces,
            boundary_regions,
            embedded_edges: vec![],
        };
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        Ok(Self {
            body: Arc::new(body),
            certificates,
            local,
            cap: None,
            stock: v.stock,
            opening: v.opening,
            layers: v.layers,
            floor_layer: v.floor_layer,
        })
    }

    pub fn spans(&self, budget: usize) -> Result<Vec<Column>> {
        if self
            .certificates
            .iter()
            .map(|c| c.bounds.len())
            .sum::<usize>()
            > budget
        {
            return Err("compiled sweep cell budget");
        }
        self.body
            .parents
            .iter()
            .zip(&self.certificates)
            .map(|(p, c)| extract(p, c))
            .collect::<Result<_>>()
    }

    pub fn view(&self, budget: usize) -> Result<View> {
        if self.cap.is_some() || self.local {
            return Err("nonproduct sweep needs a volumetric field");
        }
        let columns = self.spans(budget)?;
        Ok(View {
            columns,
            stock: self.stock.clone(),
            opening: self.opening.clone(),
            layers: self.layers,
            floor_layer: self.floor_layer,
        })
    }
}
