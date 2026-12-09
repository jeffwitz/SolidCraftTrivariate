//! Assemble the frozen FieldCraft h0 rational Q2 system from the neutral manifest.
//!
//! This driver exposes the Rust kernel's full C0 stiffness and load vector in
//! canonical interleaved order. It does not solve the system; the frozen
//! `solve-job` path remains the Rust solution implementation.

use solidcraft_trivariate::{
    analysis_space::{AnalysisBlock, AnalysisSpace},
    boundary_traction::{integrate_traction, LoadPatch},
    elasticity::assemble,
    incidence::BlockSide,
    json::{object, parse, Json},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::PathBuf,
};

const MANIFEST_SHA256: &str = "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36";

fn number(value: impl ToString) -> Json {
    Json::Number(value.to_string())
}

fn string(value: impl Into<String>) -> Json {
    Json::String(value.into())
}

fn array(values: impl IntoIterator<Item = Json>) -> Json {
    Json::Array(values.into_iter().collect())
}

fn side(item: &Json) -> Result<BlockSide, String> {
    let name = item
        .field("side")
        .map_err(|error| error.to_string())?
        .text()
        .map_err(|error| error.to_string())?;
    let bytes = name.as_bytes();
    if bytes.len() != 2 || !matches!(bytes[1], b'0' | b'1') {
        return Err("invalid tensor side in frozen manifest".into());
    }
    let axis = match bytes[0] {
        b'u' => 0,
        b'v' => 1,
        b'w' => 2,
        _ => return Err("invalid tensor side axis".into()),
    };
    Ok(BlockSide {
        block: item
            .field("patch")
            .map_err(|error| error.to_string())?
            .text()
            .map_err(|error| error.to_string())?
            .to_owned(),
        axis,
        upper: bytes[1] == b'1',
    })
}

fn read_json(path: &PathBuf) -> Result<Json, String> {
    let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
    parse(&text).map_err(|error| error.to_string())
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: cargo run --release --example gismo_fieldcraft_h0_assembly -- MANIFEST q16|q32 OUTPUT.json".into());
    }
    let manifest_path = PathBuf::from(&args[0]);
    let order: usize = args[1]
        .to_str()
        .ok_or("quadrature argument is not UTF-8")?
        .strip_prefix('q')
        .ok_or("quadrature must be q16 or q32")?
        .parse()
        .map_err(|_| "invalid quadrature order")?;
    if !matches!(order, 16 | 32) {
        return Err("quadrature must be q16 or q32".into());
    }
    let output_path = PathBuf::from(&args[2]);
    let manifest = read_json(&manifest_path)?;
    if manifest.field("schema").and_then(Json::text) != Ok("fieldcraft_rational_q2_c0_manifest_v1")
        || manifest.field("case").and_then(Json::text) != Ok("x64_y64")
        || manifest.field("space")?.field("level")?.number::<usize>()? != 0
    {
        return Err("driver accepts only the frozen x64_y64 h0 manifest".into());
    }
    let scalar_ndof = manifest
        .field("space")?
        .field("scalar_ndof")?
        .number::<usize>()?;
    let mut blocks = Vec::new();
    for cell in manifest.field("cells")?.items()? {
        let controls = cell
            .field("controls_homogeneous")?
            .items()?
            .iter()
            .map(|control| {
                let values = control
                    .items()?
                    .iter()
                    .map(Json::number::<i128>)
                    .collect::<Result<Vec<_>, _>>()?;
                values
                    .try_into()
                    .map_err(|_| "invalid homogeneous Q2 control net")
            })
            .collect::<Result<Vec<[i128; 4]>, &'static str>>()?;
        let dofs = cell
            .field("scalar_dofs")?
            .items()?
            .iter()
            .map(Json::number::<usize>)
            .collect::<Result<Vec<_>, _>>()?;
        blocks.push(AnalysisBlock {
            id: cell.field("id")?.text()?.to_owned(),
            controls,
            dofs,
        });
    }
    let space = AnalysisSpace {
        ndof: scalar_ndof,
        blocks,
        boundary_dofs: BTreeMap::new(),
    };
    if space.ndof != 171 || space.blocks.len() != 10 {
        return Err("h0 analysis space count differs from the frozen protocol".into());
    }

    let mut exterior = BTreeSet::new();
    for face in manifest.field("boundary_faces")?.items()? {
        exterior.insert(side(face)?);
    }
    let load_faces: Vec<LoadPatch> = manifest
        .field("frozen_boundary_sets")?
        .field("load_faces")?
        .items()?
        .iter()
        .map(|face| Ok(LoadPatch::whole(side(face)?)))
        .collect::<Result<_, String>>()?;
    let support_sides: Vec<BlockSide> = manifest
        .field("frozen_boundary_sets")?
        .field("support_faces")?
        .items()?
        .iter()
        .map(side)
        .collect::<Result<_, _>>()?;
    if load_faces.len() != 1 || support_sides.len() != 5 {
        return Err("frozen h0 support/load face counts differ from the protocol".into());
    }
    let mut fixed_dofs = BTreeSet::new();
    let blocks_by_id: BTreeMap<_, _> = space
        .blocks
        .iter()
        .map(|block| (block.id.as_str(), block))
        .collect();
    for face in &support_sides {
        let block = blocks_by_id
            .get(face.block.as_str())
            .ok_or("support references an unknown h0 patch")?;
        let tangents: Vec<_> = (0..3).filter(|axis| *axis != face.axis).collect();
        for a in 0..3 {
            for b in 0..3 {
                let mut local = [0; 3];
                local[face.axis] = if face.upper { 2 } else { 0 };
                local[tangents[0]] = a;
                local[tangents[1]] = b;
                let local_id = (local[0] * 3 + local[1]) * 3 + local[2];
                let scalar = *block
                    .dofs
                    .get(local_id)
                    .ok_or("support local node is outside the Q2 net")?;
                for component in 0..3 {
                    fixed_dofs.insert(3 * scalar + component);
                }
            }
        }
    }

    let stiffness = assemble(&space, 210000.0, 0.3, order).map_err(str::to_owned)?;
    let load = integrate_traction(&space, &exterior, &load_faces, order, |_, _| {
        [6.25, 0.0, 0.0]
    })
    .map_err(str::to_owned)?;
    let matrix_values = stiffness
        .values
        .iter()
        .map(|block| array(block.iter().flat_map(|row| row.iter()).copied().map(number)));
    let support_json = support_sides.iter().map(|face| {
        object([
            ("patch", string(&face.block)),
            ("axis", number(face.axis)),
            ("upper", Json::Bool(face.upper)),
        ])
    });
    let result = object([
        ("schema", string("rust_gismo_fieldcraft_h0_assembly_v1")),
        ("source_manifest", string(manifest_path.to_string_lossy())),
        ("source_manifest_sha256", string(MANIFEST_SHA256)),
        ("case", string("x64_y64")),
        ("level", number(0)),
        ("quadrature_order", number(order)),
        ("young_mpa", number(210000.0)),
        ("poisson", number(0.3)),
        ("patch_count", number(space.blocks.len())),
        ("scalar_dof_count", number(space.ndof)),
        ("vector_dof_count", number(stiffness.size())),
        (
            "matrix_offsets",
            array(stiffness.offsets.iter().copied().map(number)),
        ),
        (
            "matrix_columns",
            array(stiffness.columns.iter().copied().map(number)),
        ),
        ("matrix_block_values_row_major", array(matrix_values)),
        (
            "rhs_interleaved_xyz",
            array(load.nodal_force_n.iter().copied().map(number)),
        ),
        ("support_faces", array(support_json)),
        (
            "fixed_boundary_vector_dofs",
            array(fixed_dofs.iter().copied().map(number)),
        ),
        ("loaded_area_mm2", number(load.area_mm2)),
        (
            "applied_resultant_n_xyz",
            array(load.resultant_n.map(number)),
        ),
        (
            "applied_moment_n_mm_xyz",
            array(load.moment_n_mm.map(number)),
        ),
        ("mechanics_solved", Json::Bool(false)),
    ]);
    let serialized = result.to_string();
    fs::write(&output_path, serialized).map_err(|error| error.to_string())?;
    println!(
        "assembled Rust h0 q{order}; mechanics_solved=false; output={}",
        output_path.display()
    );
    Ok(())
}
