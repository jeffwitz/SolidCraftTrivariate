//! Whole-face tensor complex to the same working mesh as the mixed builder.
use super::*;
use crate::{
    bracket::BracketBlock,
    complex_audit::{audit_complex, require_analysis_regularity},
    exact::{spline::SplineError, spline_tensor::map_axis},
    incidence::BlockSide,
};

pub struct NativeExtraction {
    /// Lookup from plan wall indices to opaque design provenance.
    pub wall_names: Vec<String>,
    pub plan: Plan,
    /// Element parent is the index into the unmodified block slice.
    pub spline: Spline,
}

/// Protect every design face. Repeated provenance denotes one wall, not
/// one connected component. Input must already describe the material.
pub fn from_complex(
    blocks: &[BracketBlock],
    design: &[(BlockSide, String)],
    budget: usize,
) -> Result<NativeExtraction> {
    let (mesh, labels, wall_names) = prepare_native(blocks, design, budget)?;
    let (plan, spline) = mesh.extract_wall_first(&labels)?;
    Ok(NativeExtraction {
        wall_names,
        plan,
        spline,
    })
}

pub(super) fn prepare_native(
    blocks: &[BracketBlock],
    design: &[(BlockSide, String)],
    budget: usize,
) -> Result<(Mesh, Labels, Vec<String>)> {
    if blocks.len() > budget {
        return Err("wall_cell_budget");
    }
    if blocks
        .iter()
        .any(|b| b.degrees.iter().any(|p| !(1..=3).contains(p)))
    {
        return Err("wall_degree");
    }
    let audit = audit_complex(blocks, design)?;
    // This adapter only covers regular boxes. The mixed-mesh entry retains
    // its original validity/regularity requirements, including its prisms.
    require_analysis_regularity(&audit)?;
    let index: BTreeMap<_, _> = blocks.iter().enumerate().map(|(i, b)| (&b.id, i)).collect();
    let mut faces = Vec::new();
    for link in &audit.incidence.interfaces {
        let (a, b) = (&link.first, &link.second);
        let o = link.orientation;
        if a.axis != b.axis || a.upper == b.upper || o.swap || o.flip_first || o.flip_second {
            return Err("wall_chart_orientation");
        }
        let (l, r) = if a.upper { (a, b) } else { (b, a) };
        faces.push(Face::new(index[&l.block], index[&r.block], a.axis));
    }
    let mut mesh = Mesh {
        elements: vec![],
        faces,
        points: vec![],
    };
    for (parent, b) in blocks.iter().enumerate() {
        let window = std::array::from_fn(|_| [Q::zero(), Q::one()]);
        mesh.elements.push(Element {
            parent,
            kind: Kind::Hex,
            window,
            first: mesh.points.len(),
        });
        mesh.points.extend(cubic(b)?);
    }
    let wall_names: Vec<_> = design
        .iter()
        .map(|(_, name)| name.clone())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let labels = design
        .iter()
        .map(|(s, name)| {
            let id = wall_names
                .binary_search(name)
                .expect("enumerated provenance");
            ((index[&s.block], s.axis, s.upper), Some(id))
        })
        .collect();
    Ok((mesh, labels, wall_names))
}

fn cubic(block: &BracketBlock) -> Result<Vec<H>> {
    let mut shape = block.degrees.map(|n| n + 1);
    let mut points: Vec<_> = block
        .controls
        .iter()
        .map(|p| p.map(|x| Q::from_integer(x.into())))
        .collect();
    for axis in 0..3 {
        if shape[axis] != 4 {
            (shape, points) = map_axis(shape, &points, axis, |line| {
                bezier::elevate(line, 3).map_err(|_| SplineError::InvalidDegree)
            })
            .map_err(|_| "wall_elevation")?;
        }
    }
    Ok(points)
}
