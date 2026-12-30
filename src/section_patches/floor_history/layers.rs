//! Analysis-only replay. Read the operation IDs and support directions
//! in world coordinates before resolving exact witnesses in the complex.
use super::*;
use crate::{
    edge_layers::{
        margin, Edge, Finish as Profile, FinishSet, FittedView, NamedSupport, Prepared, Seed,
    },
    json::object,
};
use num_traits::{One, Signed, Zero};
use std::collections::BTreeMap;

pub(super) fn feature<'a>(prefix: &'a Json, op: &str) -> Result<&'a Json> {
    let commands = prefix.field("script")?.field("commands")?.items()?;
    let mut features = commands
        .iter()
        .filter_map(|c| c.field("params").and_then(|p| p.field("feature")).ok())
        .filter(|f| {
            f.field("id")
                .and_then(|v| v.number::<u64>())
                .is_ok_and(|id| format!("feature-{id}") == op)
        });
    let f = features.next().ok_or("missing source feature")?;
    if features.next().is_some() {
        return Err("ambiguous source identity");
    }
    if f.field("suppressed").and_then(Json::bool) == Ok(true) {
        return Err("suppressed source feature");
    }
    Ok(f)
}

fn extrusion(prefix: &Json, f: &Json, role: &str, cut: bool) -> Result<NamedSupport> {
    use super::super::solidcraft_columns::raw_literal;
    let id = f.field("sketch")?.number::<u64>()?;
    let sketch = feature(prefix, &format!("feature-{id}"))?;
    if sketch.field("type")?.text()? != "sketch" {
        return Err("missing source sketch");
    }
    if let Some(curve) = role.strip_prefix("side:") {
        if curve.is_empty() {
            return Err("missing sketch curve");
        }
        return Ok(NamedSupport::Sketch {
            id,
            curve: curve.to_owned(),
        });
    }
    let mut plane = sketch.field("plane")?;
    if plane.field("type")?.text()? == "offset" {
        plane = plane.field("base")?;
    }
    if plane.field("type")?.text()? != "origin" || plane.field("name")?.text()? != "XY" {
        return Err("unsupported extrusion frame");
    }
    let extent = f.field("extent")?;
    let depth = raw_literal(extent.field("distance")?)?;
    let end = if depth.is_negative() { "bottom" } else { "top" };
    if extent.field("direction")?.text()? != "positive"
        || depth.is_zero()
        || (role != end && role != "start")
    {
        return Err("unmatched extrusion cap");
    }
    let z = if cut == (role == end) {
        -depth.signum()
    } else {
        depth.signum()
    };
    Ok(NamedSupport::Plane([Zero::zero(), Zero::zero(), z]))
}

fn face(prefix: &Json, (op, role): &(String, String)) -> Result<(String, NamedSupport)> {
    let f = feature(prefix, op)?;
    let cut = f.field("operation")?.text()? == "cut";
    let n = match (f.field("type")?.text()?, role.as_str()) {
        ("extrude", _) => extrusion(prefix, f, role, cut)?,
        ("cylinder", "side") => {
            use super::super::solidcraft_columns::{axis_components, raw_literal, xyz};
            let geometry = || -> Result<_> {
                if !cut {
                    return Err("not an internal cylindrical support");
                }
                Ok(Box::new(margin::Cylinder {
                    axis: axis_components(f.field("axis")?)?,
                    center: xyz(f.field("base")?)?,
                    radius: raw_literal(f.field("radius")?)?,
                }))
            };
            NamedSupport::Cylinder(geometry().ok())
        }
        ("cylinder", "top" | "bottom") => {
            let [a, b, c] = f.field("axis")?.items()? else {
                return Err("missing cylinder axis");
            };
            let dir = [decimal(a)?, decimal(b)?, decimal(c)?];
            if dir.iter().filter(|v| !v.is_zero()).count() != 1 {
                return Err("non-Cartesian cylinder cap");
            }
            NamedSupport::Plane(dir.map(|x| {
                if cut == (role == "top") {
                    -x.signum()
                } else {
                    x.signum()
                }
            }))
        }
        ("box", _) => {
            let [sign @ (b'+' | b'-'), dim @ b'x'..=b'z'] = role.as_bytes() else {
                return Err("unknown box face");
            };
            let mut n = std::array::from_fn(|_| crate::exact::bezier::Q::zero());
            n[usize::from(dim - b'x')] = if (*sign == b'+') ^ cut {
                crate::exact::bezier::Q::one()
            } else {
                -crate::exact::bezier::Q::one()
            };
            NamedSupport::Plane(n)
        }
        _ => return Err("unsupported named layer support"),
    };
    Ok((op.clone(), n))
}

fn tag(view: &mut FittedView, jobs: &[(String, Vec<Edge>)]) -> std::result::Result<(), String> {
    let mut ids = BTreeMap::new();
    for (op, edges) in jobs {
        for &e in edges {
            ids.insert(e, op);
        }
    }
    for (i, (_, rail)) in view.origins.iter().enumerate() {
        let id = if let Some(e) = rail {
            ids.get(e).copied()
        } else if let Some(v) = view.corners.get(&i) {
            ids.iter().find(|(e, _)| e.contains(v)).map(|(_, op)| *op)
        } else {
            continue;
        };
        let name = id.ok_or("missing finish identity")?;
        mark(&mut view.body.boundary_regions[i], name);
    }
    Ok(())
}

fn mark(region: &mut crate::nurbs_body::DesignBoundaryRegion, name: &str) {
    region.feature = format!("{name}/{}", region.feature);
    region.lineage = object([
        ("operation_id", Json::String(name.into())),
        ("role", Json::String("edge_finish".into())),
    ]);
}

fn profile(f: &Finish) -> Profile {
    if f.bevel {
        Profile::Bevel
    } else {
        Profile::Round
    }
}

impl FloorRound {
    /// Reserve room for outward radial displacement. For r >= d,
    /// homothety amplifies a radial defect by at most two.
    pub(crate) fn profile_limit(&self) -> Option<crate::exact::bezier::Q> {
        self.edits
            .iter()
            .filter_map(|(op, picks)| {
                picks
                    .iter()
                    .flat_map(|p| &p.faces)
                    .any(|p| {
                        matches!(
                            face(&self.prefix, p),
                            Ok((_, NamedSupport::Cylinder(Some(_))))
                        )
                    })
                    .then(|| margin::allowance(&crate::nurbs_volume::rational(op.size)))
            })
            .min()
    }

    // A dependent finish is fitted on the already bevelled stock.
    // The local budget is per radius/distance on this last operation.
    pub(crate) fn bevel_limit(&self) -> Option<crate::exact::bezier::Q> {
        self.edits
            .iter()
            .filter_map(|(op, picks)| {
                picks
                    .iter()
                    .flat_map(|p| &p.faces)
                    .any(|(_, r)| r.starts_with("blend("))
                    .then(|| margin::allowance(&crate::nurbs_volume::rational(op.size)))
            })
            .max()
    }

    fn seed_face(&self, index: usize, side: &incident::Side) -> Result<(String, NamedSupport)> {
        let (op, role) = side;
        if !role.starts_with("blend(") {
            return face(&self.prefix, side);
        }
        if index + 1 != self.edits.len() {
            return Err("unqualified edit after a bounded bevel support");
        }
        let pair = incident::sides(role)?;
        let (_, prior) = self.edits[..index]
            .iter()
            .find(|(f, _)| f.bevel && f.operation == *op)
            .ok_or("missing earlier bevel owner")?;
        // A witness cannot turn a sibling bevel made by the same
        // operation into the requested support.
        let normal = |sides: &[incident::Side]| -> Result<_> {
            use crate::exact::vector::{add3_q, dot3_q};
            let [a, b] = sides else {
                return Err("missing bevel sides");
            };
            let (NamedSupport::Plane(u), NamedSupport::Plane(v)) =
                (face(&self.prefix, a)?.1, face(&self.prefix, b)?.1)
            else {
                return Err("bevel needs planar ancestors");
            };
            if !dot3_q(&u, &v).is_zero() {
                return Err("non-orthogonal bevel ancestors");
            }
            Ok(add3_q(&u, &v))
        };
        let direction = normal(&pair)?;
        let mut found = false;
        for pick in prior {
            if normal(&pick.faces)? == direction {
                if found || !(pick.faces == pair || pick.faces.iter().eq(pair.iter().rev())) {
                    return Err("ambiguous or mismatched bevel supports");
                }
                found = true;
            }
        }
        if !found {
            return Err("unknown bevel supports");
        }
        Ok((op.clone(), NamedSupport::Bevel(direction)))
    }

    fn seeds(&self, index: usize, picks: &[Pick]) -> Result<Vec<Seed>> {
        picks
            .iter()
            .map(|p| {
                let [a, b] = p.faces.as_slice() else {
                    return Err("two incident faces required");
                };
                Ok(Seed {
                    point: p.at.clone().ok_or("missing edge witness")?,
                    faces: [self.seed_face(index, a)?, self.seed_face(index, b)?],
                })
            })
            .collect()
    }

    /// Disjoint collars keep both their physical size and the operation
    /// that selected them. An unresolved or repeated support must go
    /// through the ordinary ordered edit path on the untouched source.
    fn on_margin(
        &self,
        source: &WideNurbsBody,
        picks: &[Vec<Seed>],
        budget: usize,
    ) -> std::result::Result<FittedView, String> {
        let selections = picks
            .iter()
            .enumerate()
            .flat_map(|(owner, seeds)| {
                let f = &self.edits[owner].0;
                seeds.iter().map(move |seed| margin::Selection {
                    seed,
                    treatment: margin::Treatment {
                        owner,
                        d: crate::nurbs_volume::rational(f.size),
                        kind: profile(f),
                    },
                })
            })
            .collect::<Vec<_>>();
        let margin::Placement { mut view, owners } = margin::place(source, &selections, budget)?;
        let mut seen = BTreeSet::new();
        for ((_, rail), region) in view.origins.iter().zip(&mut view.body.boundary_regions) {
            if rail.is_some() {
                let owner = *owners
                    .get(&region.region.parent_id)
                    .ok_or("missing contact operation")?;
                mark(region, &self.edits[owner].0.operation);
                seen.insert(owner);
            }
        }
        if seen.len() != self.edits.len() {
            return Err("incomplete margin edit sequence".into());
        }
        Ok(view)
    }

    /// Temporary trivariates, never an update to a stored CAD operand.
    /// The caller must verify the active host and each selected region.
    pub fn analysis_layers(
        &self,
        source: &WideNurbsBody,
        budget: usize,
    ) -> std::result::Result<FittedView, String> {
        let selections = self
            .edits
            .iter()
            .enumerate()
            .map(|(i, (_, picks))| self.seeds(i, picks))
            .collect::<Result<Vec<_>>>()?;
        let sharp = if margin::applicable(source) {
            match self.on_margin(source, &selections, budget) {
                Ok(placed) => return Ok(placed),
                Err(reason) => Prepared::new(source, budget)
                    .map_err(|other| format!("{reason}, global closure: {other}"))?,
            }
        } else {
            Prepared::new(source, budget)?
        };
        // Prove the largest independent prefix once. Each selection must
        // resolve on the untouched operand and place() proves pairwise
        // clearance of distinct edits before fitting their common view.
        let mut jobs = vec![];
        for ((f, _), seeds) in self.edits.iter().zip(&selections) {
            match sharp.resolve(seeds) {
                Ok(edges) => jobs.push((f.operation.clone(), edges)),
                Err(why) if jobs.is_empty() => return Err(why),
                Err(_) => break,
            }
        }
        let mut result = loop {
            if jobs.is_empty() {
                return Err("empty finish sequence".into());
            }
            let sets = jobs
                .iter()
                .zip(&self.edits)
                .map(|((_, e), (op, _))| FinishSet {
                    edges: e,
                    kind: profile(op),
                    size: op.size,
                })
                .collect::<Vec<_>>();
            match sharp.place(&sets) {
                Ok(mut view) => {
                    tag(&mut view, &jobs)?;
                    break view;
                }
                Err(why) if jobs.len() == 1 => return Err(why),
                Err(_) => {
                    jobs.pop();
                }
            }
        };
        // Resolve every dependent edit on the actual changed surface.
        for ((f, _), seeds) in self.edits.iter().zip(&selections).skip(jobs.len()) {
            let modified = Prepared::new(&result.body, budget)?;
            let edges = modified.resolve(seeds)?;
            let mut view = modified.place(&[FinishSet {
                edges: &edges,
                kind: profile(f),
                size: f.size,
            }])?;
            tag(&mut view, &[(f.operation.clone(), edges)])?;
            result = view;
        }
        Ok(result)
    }
}
