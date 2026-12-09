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
    process::Command,
};

const MANIFEST_SHA256: &str = "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36";
const PROTOCOL_COMMIT: &str = "17cb84e39a15d44f8fa58e248790ad2de18fdeba";
const INPUT_REVISION: &str = "8f9639ebc8ab888918dc3722b052476c25911287";
const GENERATOR_SHA256: &str = "7f5ac16498bc3f157d8a7173acbe0dc428c9bda8ac9cddbf6bddb9cae0a2afdc";
const RUST_MAP_SHA256: &str = "780c34c6875098c7cb9ed4b42e9e3fd3b2ca07c33500156b176f3780a7d9f2e6";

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

fn sha256_file(path: &PathBuf) -> Result<String, String> {
    let output = Command::new("sha256sum")
        .arg("--")
        .arg(path)
        .output()
        .map_err(|error| format!("could not run sha256sum: {error}"))?;
    if !output.status.success() {
        return Err("sha256sum failed for a frozen pilot input".into());
    }
    let text = std::str::from_utf8(&output.stdout).map_err(|_| "sha256sum output is not UTF-8")?;
    let digest = text
        .split_whitespace()
        .next()
        .ok_or("sha256sum output is empty")?;
    if digest.len() != 64 || !digest.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("sha256sum returned a malformed digest".into());
    }
    Ok(digest.to_owned())
}

fn require_pilot_gate(sequence_sha256: &str) -> Result<(), String> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let gate_path =
        root.join("tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json");
    let gate = read_json(&gate_path)?;
    if gate.field("schema")?.text()? != "fieldcraft_elasticity_pre_run_gate_status_v1"
        || gate.field("frozen_protocol_commit")?.text()? != PROTOCOL_COMMIT
        || gate.field("frozen_input_revision")?.text()? != INPUT_REVISION
    {
        return Err("FieldCraft pre-run gate does not match the frozen protocol".into());
    }
    let sequence_path = root.join("docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md");
    let actual_sequence_sha256 = sha256_file(&sequence_path)?;
    if actual_sequence_sha256 != sequence_sha256
        || gate.field("pilot_sequence_sha256")?.text()? != sequence_sha256
    {
        return Err("pilot sequence SHA-256 does not match the recorded gate".into());
    }
    if !gate.field("fieldcraft_solve_enabled")?.bool()? {
        return Err("FieldCraft mechanics assembly is still blocked by pre-run gates".into());
    }
    if !gate
        .field("passed")?
        .field("campaign_environment_snapshot")?
        .field("campaign_launch_allowed")?
        .bool()?
        || !gate
            .field("passed")?
            .field("campaign_environment_snapshot")?
            .field("gismo_campaign_mechanics_binary_pinned")?
            .bool()?
    {
        return Err(
            "pinned mechanics binary and refreshed campaign environment are required".into(),
        );
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: cargo run --release --example gismo_fieldcraft_h0_assembly -- MANIFEST q16|q32 OUTPUT.json PILOT_SEQUENCE_SHA256".into());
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
    let sequence_sha256 = args[3].to_str().ok_or("pilot sequence hash is not UTF-8")?;
    require_pilot_gate(sequence_sha256)?;
    let manifest_bytes = fs::read(&manifest_path).map_err(|error| error.to_string())?;
    if manifest_bytes.as_slice()
        != include_bytes!(
            "../tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"
        )
    {
        return Err("input is not the byte-identical frozen x64_y64 h0 manifest".into());
    }
    if sha256_file(&manifest_path)? != MANIFEST_SHA256 {
        return Err("frozen h0 manifest SHA-256 mismatch".into());
    }
    let manifest_text =
        std::str::from_utf8(&manifest_bytes).map_err(|_| "frozen h0 manifest is not UTF-8")?;
    let manifest = parse(manifest_text).map_err(|error| error.to_string())?;
    if manifest.field("schema").and_then(Json::text) != Ok("fieldcraft_rational_q2_c0_manifest_v1")
        || manifest.field("case").and_then(Json::text) != Ok("x64_y64")
        || manifest.field("space")?.field("level")?.number::<usize>()? != 0
    {
        return Err("driver accepts only the frozen x64_y64 h0 manifest".into());
    }
    if manifest.field("frozen_protocol_commit")?.text()? != PROTOCOL_COMMIT
        || manifest.field("frozen_input_revision")?.text()? != INPUT_REVISION
        || manifest.field("generator_sha256")?.text()? != GENERATOR_SHA256
        || manifest.field("source")?.field("model_sha256")?.text()?
            != "82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09"
        || manifest.field("source")?.field("recipe_sha256")?.text()?
            != "5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971"
        || manifest.field("mapping_hashes")?.field("rust")?.text()? != RUST_MAP_SHA256
    {
        return Err("h0 manifest provenance differs from the frozen protocol".into());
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
    if space.ndof != 171
        || manifest
            .field("space")?
            .field("vector_ndof")?
            .number::<usize>()?
            != 513
        || space.blocks.len() != 10
        || manifest.field("c0_faces")?.items()?.len() != 11
        || manifest.field("boundary_faces")?.items()?.len() != 38
        || space.blocks.iter().any(|block| {
            block.controls.len() != 27
                || block.controls.iter().any(|control| control[3] <= 0)
                || block.dofs.len() != 27
                || block.dofs.iter().any(|&dof| dof >= space.ndof)
        })
    {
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
    let distinct_supports: BTreeSet<_> = support_sides.iter().cloned().collect();
    if load_faces.len() != 1
        || support_sides.len() != 5
        || distinct_supports.len() != support_sides.len()
        || support_sides.iter().any(|face| !exterior.contains(face))
        || load_faces.iter().any(|face| !exterior.contains(&face.side))
        || support_sides
            .iter()
            .any(|support| load_faces.iter().any(|load| support == &load.side))
    {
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
        (
            "source_manifest",
            string("tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"),
        ),
        ("source_manifest_sha256", string(MANIFEST_SHA256)),
        ("case", string("x64_y64")),
        ("level", number(0)),
        ("quadrature_order", number(order)),
        ("young_mpa", number(210000.0)),
        ("poisson", number(0.3)),
        ("patch_count", number(space.blocks.len())),
        ("scalar_dof_count", number(space.ndof)),
        ("vector_dof_count", number(stiffness.size())),
        ("stiffness_format", string("block_csr_3x3")),
        ("stiffness_block_size", number(3)),
        ("stiffness_index_semantics", string("scalar_dof_block")),
        ("stiffness_index_base", number(0)),
        ("stiffness_block_value_order", string("row_major")),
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
