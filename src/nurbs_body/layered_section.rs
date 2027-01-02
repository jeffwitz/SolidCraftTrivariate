//! Exact trivariate parents lifted from a certified rounded planar section.
//!
//! This constructor proves the section complex and its height-cell assembly.
//! It does not claim that caller-supplied cells match a SolidCraft history;
//! source-history correspondence is a separate host-facing certificate.

use super::{assembly, geometry, DesignBoundaryRegion, NurbsBody};
use crate::{
    constraint_system::Ratio,
    exact::bezier::Q,
    json::{object, Json},
    nurbs_volume::NurbsVolume,
    rounded_planar_section::{
        certify_rounded_planar_section, RoundedPlanarBlock, RoundedPlanarSectionCertificate,
    },
};
use num_bigint::BigInt;
use std::{
    collections::{BTreeMap, BTreeSet},
    str::FromStr,
};

type Result<T> = std::result::Result<T, &'static str>;

/// A planar block complex with material occupancy on ordered physical-height
/// intervals. `material[block][interval]` selects solid cells.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LayeredSectionInput {
    pub blocks: Vec<RoundedPlanarBlock>,
    pub heights: Vec<Q>,
    pub material: Vec<Vec<bool>>,
}

/// Result of lifting each maximal occupied block-height run to one NURBS parent.
#[derive(Debug)]
pub struct LayeredSectionBody {
    pub body: NurbsBody,
    pub section: RoundedPlanarSectionCertificate,
    pub parent_runs: usize,
}

impl LayeredSectionInput {
    /// Parse the current audit-file pair without converting rational values
    /// through binary floating point. The files are inputs, not a new body
    /// persistence schema.
    pub fn from_documents(blocks: &Json, layers: &Json) -> Result<Self> {
        blocks.keys(&["blocks"])?;
        layers.keys(&["z", "material"])?;
        let blocks = blocks
            .field("blocks")?
            .items()?
            .iter()
            .map(parse_block)
            .collect::<Result<Vec<_>>>()?;
        let heights = layers
            .field("z")?
            .items()?
            .iter()
            .map(parse_scalar)
            .collect::<Result<Vec<_>>>()?;
        let material = layers
            .field("material")?
            .items()?
            .iter()
            .map(|row| row.items()?.iter().map(Json::bool).collect())
            .collect::<Result<Vec<Vec<bool>>>>()?;
        Ok(Self {
            blocks,
            heights,
            material,
        })
    }
}

fn parse_block(record: &Json) -> Result<RoundedPlanarBlock> {
    record.keys(&["degrees", "controls"])?;
    let degree = record.field("degrees")?.items()?;
    if degree.len() != 2 {
        return Err("a rounded planar block needs two degrees");
    }
    let controls = record
        .field("controls")?
        .items()?
        .iter()
        .map(|control| {
            let values = control.items()?;
            if values.len() != 3 {
                return Err("a planar homogeneous control needs three values");
            }
            Ok([
                parse_scalar(&values[0])?,
                parse_scalar(&values[1])?,
                parse_scalar(&values[2])?,
            ])
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(RoundedPlanarBlock {
        degrees: [degree[0].number()?, degree[1].number()?],
        controls,
    })
}

fn parse_scalar(value: &Json) -> Result<Q> {
    if let Json::String(text) | Json::Number(text) = value {
        if let Some((numerator, denominator)) = text.split_once('/') {
            let numerator =
                BigInt::from_str(numerator).map_err(|_| "invalid rational numerator")?;
            let denominator =
                BigInt::from_str(denominator).map_err(|_| "invalid rational denominator")?;
            if denominator <= BigInt::from(0) {
                return Err("rational denominator must be positive");
            }
            return Ok(Q::new(numerator, denominator));
        }
    }
    crate::curved_skeleton::decimal(value)
}

#[derive(Clone, Copy)]
struct CellOrigin {
    block: usize,
    interval_start: usize,
    interval_end_exclusive: usize,
}

/// Build an exact extrusion complex from already rounded rational section
/// blocks. Every planar block is certified before any 3D parent is created.
pub fn build(input: &LayeredSectionInput) -> Result<LayeredSectionBody> {
    validate_layers(input)?;
    let section = certify_rounded_planar_section(&input.blocks)
        .map_err(|_| "rounded planar section is not certified")?;
    let mut parents = Vec::new();
    let mut origins = BTreeMap::new();
    for (block_index, block) in input.blocks.iter().enumerate() {
        for (interval_start, interval_end_exclusive) in occupied_runs(&input.material[block_index])
        {
            let id =
                format!("section-cell-{block_index}-{interval_start}-{interval_end_exclusive}");
            let parent = lift_block(
                block,
                &input.heights[interval_start..=interval_end_exclusive],
                id.clone(),
            )?;
            if origins
                .insert(
                    id,
                    CellOrigin {
                        block: block_index,
                        interval_start,
                        interval_end_exclusive,
                    },
                )
                .is_some()
            {
                return Err("duplicate lifted cell identity");
            }
            parents.push(parent);
        }
    }
    if parents.is_empty() {
        return Err("layer occupancy contains no solid cells");
    }
    let faces = parents
        .iter()
        .map(geometry::pieces)
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let interfaces = assembly::incidence(&parents, &faces)?;
    let mut covered: Vec<&crate::nurbs_interface::BoundaryRegion> = Vec::new();
    for interface in &interfaces {
        for region in [&interface.first, &interface.second] {
            if !faces.iter().any(|face| same_region(&face.region, region))
                || covered.iter().any(|seen| same_region(seen, region))
            {
                return Err("layered section produced a partial or repeated interface");
            }
            covered.push(region);
        }
    }
    certify_face_connected(&parents, &interfaces)?;
    let mut boundary_regions = Vec::new();
    for face in &faces {
        if covered
            .iter()
            .any(|region| same_region(region, &face.region))
        {
            continue;
        }
        let origin = origins
            .get(&face.region.parent_id)
            .ok_or("missing lifted cell provenance")?;
        boundary_regions.push(DesignBoundaryRegion {
            region: face.region.clone(),
            feature: "section-derived-boundary".into(),
            lineage: object([
                ("kind", Json::String("rounded_planar_layer_cell".into())),
                ("block_index", Json::Number(origin.block.to_string())),
                (
                    "height_interval_start",
                    Json::Number(origin.interval_start.to_string()),
                ),
                (
                    "height_interval_end_exclusive",
                    Json::Number(origin.interval_end_exclusive.to_string()),
                ),
            ]),
            metadata: object([
                ("section_axis", Json::Number(face.region.axis.to_string())),
                ("section_upper", Json::Bool(face.region.upper)),
            ]),
        });
    }
    let body = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: Vec::new(),
    };
    body.validate_interface_orientation()?;
    body.validate_structure()?;
    Ok(LayeredSectionBody {
        parent_runs: body.parents.len(),
        body,
        section,
    })
}

fn certify_face_connected(
    parents: &[NurbsVolume],
    interfaces: &[crate::nurbs_interface::VolumeInterface],
) -> Result<()> {
    let mut adjacency: BTreeMap<&str, Vec<&str>> = parents
        .iter()
        .map(|parent| (parent.id.as_str(), Vec::new()))
        .collect();
    for interface in interfaces {
        let first = interface.first.parent_id.as_str();
        let second = interface.second.parent_id.as_str();
        adjacency
            .get_mut(first)
            .ok_or("interface refers to an unknown parent")?
            .push(second);
        adjacency
            .get_mut(second)
            .ok_or("interface refers to an unknown parent")?
            .push(first);
    }
    let start = parents
        .first()
        .ok_or("layer occupancy contains no solid cells")?
        .id
        .as_str();
    let mut reached = BTreeSet::from([start]);
    let mut pending = vec![start];
    while let Some(current) = pending.pop() {
        for &next in adjacency
            .get(current)
            .ok_or("interface graph lost a parent")?
        {
            if reached.insert(next) {
                pending.push(next);
            }
        }
    }
    if reached.len() != parents.len() {
        return Err("layer occupancy creates face-disconnected material components");
    }
    Ok(())
}

fn validate_layers(input: &LayeredSectionInput) -> Result<()> {
    if input.heights.len() < 2 || input.material.len() != input.blocks.len() {
        return Err("height intervals and block occupancy have incompatible shapes");
    }
    if input.heights.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err("physical heights must be strictly increasing rationals");
    }
    let intervals = input.heights.len() - 1;
    if input.material.iter().any(|row| row.len() != intervals) {
        return Err("each planar block needs one material flag per height interval");
    }
    Ok(())
}

fn occupied_runs(row: &[bool]) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut start = None;
    for (interval, occupied) in row.iter().copied().enumerate() {
        match (start, occupied) {
            (None, true) => start = Some(interval),
            (Some(first), false) => {
                runs.push((first, interval));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(first) = start {
        runs.push((first, row.len()));
    }
    runs
}

fn lift_block(block: &RoundedPlanarBlock, z: &[Q], id: String) -> Result<NurbsVolume> {
    let [degree_u, degree_v] = block.degrees;
    let expected = degree_u
        .checked_add(1)
        .and_then(|u| degree_v.checked_add(1).and_then(|v| u.checked_mul(v)))
        .ok_or("section control count overflow")?;
    if z.len() < 2 || block.controls.len() != expected {
        return Err("invalid planar block or occupied height run");
    }
    let capacity = expected
        .checked_mul(z.len())
        .ok_or("lifted cell control count overflow")?;
    let mut controls = Vec::with_capacity(capacity);
    for i in 0..=degree_u {
        for j in 0..=degree_v {
            let [x, y, w] = &block.controls[i * (degree_v + 1) + j];
            for height in z {
                controls.push([x.clone(), y.clone(), height * w, w.clone()]);
            }
        }
    }
    let degrees = [degree_u, degree_v, 1];
    let planar_knots = |degree: usize| {
        [
            vec![Ratio::zero(); degree + 1],
            vec![Ratio::one(); degree + 1],
        ]
        .concat()
    };
    let first = z.first().ok_or("empty occupied height run")?;
    let last = z.last().ok_or("empty occupied height run")?;
    let physical_height = last - first;
    if physical_height <= Q::from_integer(BigInt::from(0)) {
        return Err("occupied height run must have positive physical height");
    }
    // Keep the physical z values in the controls, but use a unit parameter
    // interval. This is an exact affine reparameterization of the same volume
    // and lets analysis adapters rely on a stable [0, 1] parametric domain.
    let mut axial_knots = Vec::with_capacity(z.len() + 2);
    axial_knots.extend([Ratio::zero(); 2]);
    for height in &z[1..z.len() - 1] {
        let parameter = (height - first) / &physical_height;
        axial_knots.push(
            crate::exact::store_ratio(&parameter)
                .map_err(|_| "height run exceeds the exact NURBS knot storage contract")?,
        );
    }
    axial_knots.extend([Ratio::one(); 2]);
    let knots = [planar_knots(degree_u), planar_knots(degree_v), axial_knots];
    NurbsVolume::from_exact(
        id,
        degrees,
        knots,
        [degree_u + 1, degree_v + 1, z.len()],
        &controls,
    )
    .map_err(|_| "lifted cell exceeds the current exact NURBS storage contract")
}

fn same_region(
    first: &crate::nurbs_interface::BoundaryRegion,
    second: &crate::nurbs_interface::BoundaryRegion,
) -> bool {
    first.parent_id == second.parent_id
        && first.axis == second.axis
        && first.upper == second.upper
        && first.domain == second.domain
}
