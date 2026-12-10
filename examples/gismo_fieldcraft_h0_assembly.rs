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
    path::{Component, Path, PathBuf},
    process::Command,
};

const MANIFEST_SHA256: &str = "44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36";
const PROTOCOL_COMMIT: &str = "17cb84e39a15d44f8fa58e248790ad2de18fdeba";
const INPUT_REVISION: &str = "8f9639ebc8ab888918dc3722b052476c25911287";
const PILOT_SEQUENCE_SHA256: &str =
    "f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b";
const GENERATOR_SHA256: &str = "7f5ac16498bc3f157d8a7173acbe0dc428c9bda8ac9cddbf6bddb9cae0a2afdc";
const RUST_MAP_SHA256: &str = "780c34c6875098c7cb9ed4b42e9e3fd3b2ca07c33500156b176f3780a7d9f2e6";
const MANIFEST_INDEX_SHA256: &str =
    "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7";
const MAPPER_AUDIT_SHA256: &str =
    "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a";
const BOUNDARY_AUDIT_SHA256: &str =
    "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524";
const AUTHORIZATION_SCHEMA: &str = "fieldcraft_h0_pilot_authorization_v1";
const PILOT_INPUTS: [(&str, &str); 32] = [
    (
        "manifest",
        "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json",
    ),
    (
        "manifest_index",
        "tests/references/gismo_elasticity/manifests/index.json",
    ),
    (
        "pilot_sequence",
        "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md",
    ),
    (
        "pre_run_gate",
        "tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json",
    ),
    (
        "campaign_environment",
        "tests/references/gismo_elasticity/campaign_environment.json",
    ),
    (
        "oracle_environment",
        "tests/references/gismo_elasticity/oracle_environment.json",
    ),
    (
        "gismo_mapper_audit",
        "tests/references/gismo_elasticity/gismo_mapper_audit.json",
    ),
    (
        "boundary_load_audit",
        "tests/references/gismo_elasticity/boundary_load_audit.json",
    ),
    (
        "scipy_oracle",
        "tests/references/gismo_elasticity/scipy_oracle.py",
    ),
    (
        "structural_oracle",
        "tests/references/gismo_elasticity/oracle.py",
    ),
    (
        "oracle_lock",
        "tests/references/gismo_elasticity/requirements-oracle.lock",
    ),
    (
        "python_version",
        "tests/references/gismo_elasticity/python-version.txt",
    ),
    (
        "pilot_protocol",
        "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md",
    ),
    (
        "campaign_capture_script",
        "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py",
    ),
    (
        "runner",
        "scripts/benchmarking/gismo_fieldcraft/run_scipy_h0_reference.py",
    ),
    (
        "rust_runner",
        "scripts/benchmarking/gismo_fieldcraft/run_rust_h0_reference.py",
    ),
    (
        "mechanical_job",
        "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json",
    ),
    (
        "source_model",
        "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json",
    ),
    (
        "source_recipe",
        "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json",
    ),
    (
        "campaign_wrapper",
        "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
    ),
    (
        "rust_h0_assembly_source",
        "examples/gismo_fieldcraft_h0_assembly.rs",
    ),
    (
        "gismo_validator_source",
        "tools/gismo/fieldcraft_elasticity.cpp",
    ),
    (
        "gismo_solver_source",
        "tools/gismo/fieldcraft_elasticity_solver.cpp",
    ),
    (
        "gismo_pilot_authorization_source",
        "tools/gismo/fieldcraft_pilot_authorization.cpp",
    ),
    (
        "gismo_internal_header",
        "tools/gismo/fieldcraft_elasticity_internal.hpp",
    ),
    ("gismo_cmake", "tools/gismo/CMakeLists.txt"),
    (
        "bundle_converter",
        "scripts/benchmarking/gismo_fieldcraft/export_h0_bundle.py",
    ),
    (
        "campaign_environment_support",
        "scripts/benchmarking/gismo_fieldcraft/campaign_environment_support.py",
    ),
    (
        "pilot_comparator",
        "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py",
    ),
    (
        "pilot_comparator_cli",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py",
    ),
    (
        "pilot_comparator_matrices",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py",
    ),
    (
        "pilot_comparator_provenance",
        "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py",
    ),
];
const BUNDLE_FILES: [&str; 6] = [
    "geometry.xml",
    "geometry-map.json",
    "analysis-map.json",
    "boundary-map.json",
    "source-manifest.json",
    "export-audit.json",
];
const COMMAND_NAMES: [&str; 8] = [
    "scipy_q16",
    "scipy_q32",
    "rust_assembly_q16",
    "rust_assembly_q32",
    "rust_q16",
    "rust_q32",
    "gismo_q16",
    "gismo_q32",
];
const EVIDENCE_NAMES: [&str; 8] = [
    "all_pre_run_gates_passed",
    "q16_bundle_read_by_pinned_gismo",
    "q32_bundle_read_by_pinned_gismo",
    "gismo_mechanics_binary_pinned",
    "rust_h0_assembly_binary_pinned",
    "frozen_rust_cli_binary_pinned",
    "campaign_environment_refreshed_after_builds",
    "locked_scipy_environment_verified",
];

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

fn require_digest(value: &str, label: &str) -> Result<(), String> {
    if value.len() != 64
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(format!("{label} is not a SHA-256 digest"));
    }
    Ok(())
}

fn require_file_matches_head(root: &Path, relative: &str) -> Result<PathBuf, String> {
    let relative_path = Path::new(relative);
    if relative_path.is_absolute()
        || relative_path
            .components()
            .any(|component| !matches!(component, Component::Normal(_)))
    {
        return Err("pilot input path must be a normalized repository-relative path".into());
    }
    let listed = Command::new("git")
        .args(["ls-files", "--error-unmatch", "--", relative])
        .current_dir(root)
        .output()
        .map_err(|error| format!("could not inspect Git-tracked pilot input: {error}"))?;
    if !listed.status.success() {
        return Err(format!("pilot input is not tracked: {relative}"));
    }
    let status = Command::new("git")
        .args(["status", "--porcelain", "--", relative])
        .current_dir(root)
        .output()
        .map_err(|error| format!("could not inspect pilot input status: {error}"))?;
    if !status.status.success() || !status.stdout.is_empty() {
        return Err(format!("pilot input is dirty relative to HEAD: {relative}"));
    }
    let committed = Command::new("git")
        .args(["show", &format!("HEAD:{relative}")])
        .current_dir(root)
        .output()
        .map_err(|error| format!("could not read committed pilot input: {error}"))?;
    let path = root.join(relative_path);
    if !committed.status.success()
        || committed.stdout != fs::read(&path).map_err(|error| error.to_string())?
    {
        return Err(format!("pilot input differs from HEAD: {relative}"));
    }
    Ok(path)
}

fn verify_authorized_inputs(root: &Path, authorization: &Json) -> Result<(), String> {
    let input_hashes = authorization.field("input_sha256")?;
    input_hashes.keys(&PILOT_INPUTS.map(|(name, _)| name))?;
    for (name, relative) in PILOT_INPUTS {
        let path = require_file_matches_head(root, relative)?;
        let expected = input_hashes.field(name)?.text()?;
        require_digest(expected, name)?;
        if sha256_file(&path)? != expected {
            return Err(format!("authorization input hash differs for {name}"));
        }
    }
    let authorization_path =
        root.join("tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json");
    let committed_auth = require_file_matches_head(
        root,
        "tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json",
    )?;
    if committed_auth != authorization_path {
        return Err("authorization path is not the shared repository record".into());
    }
    Ok(())
}

fn verify_binary_record(
    environment: &Json,
    authorization: &Json,
    name: &str,
    environment_name: &str,
) -> Result<(), String> {
    let record = environment
        .field("campaign_executables")?
        .field(environment_name)?;
    let path = PathBuf::from(record.field("path")?.text()?);
    let declared = record.field("sha256")?.text()?;
    require_digest(declared, environment_name)?;
    let resolved = path
        .canonicalize()
        .map_err(|error| format!("campaign executable is unavailable: {error}"))?;
    if sha256_file(&resolved)? != declared
        || authorization.field("binary_sha256")?.field(name)?.text()? != declared
    {
        return Err(format!(
            "campaign executable hash mismatch: {environment_name}"
        ));
    }
    if name == "rust_h0_assembly" {
        let current = env::current_exe().map_err(|error| error.to_string())?;
        if current.canonicalize().map_err(|error| error.to_string())? != resolved {
            return Err("running Rust assembly binary differs from the pinned executable".into());
        }
    }
    Ok(())
}

fn verify_authorization_shape(authorization: &Json, order: usize) -> Result<(), String> {
    if authorization.field("schema")?.text()? != AUTHORIZATION_SCHEMA
        || authorization.field("status")?.text()? != "authorized"
        || !authorization
            .field("fieldcraft_h0_pilot_authorized")?
            .bool()?
        || authorization.field("case")?.text()? != "x64_y64"
        || authorization.field("level")?.number::<usize>()? != 0
        || authorization.field("quadrature_orders")?.items()? != [number(16), number(32)]
        || authorization.field("pilot_sequence_sha256")?.text()? != PILOT_SEQUENCE_SHA256
        || authorization.field("manifest_sha256")?.text()? != MANIFEST_SHA256
    {
        return Err("pre-run authorization does not cover this frozen h0 pilot".into());
    }
    authorization.field("binary_sha256")?.keys(&[
        "frozen_rust_cli",
        "gismo_mechanics",
        "rust_h0_assembly",
    ])?;
    let evidence = authorization.field("evidence")?;
    evidence.keys(&EVIDENCE_NAMES)?;
    for name in EVIDENCE_NAMES {
        if !evidence.field(name)?.bool()? {
            return Err(format!("pre-run evidence is not passed: {name}"));
        }
    }
    let bundles = authorization.field("bundle_file_sha256")?;
    bundles.keys(&["q16", "q32"])?;
    for label in ["q16", "q32"] {
        let bundle = bundles.field(label)?;
        bundle.keys(&BUNDLE_FILES)?;
        for filename in BUNDLE_FILES {
            require_digest(bundle.field(filename)?.text()?, filename)?;
        }
    }
    let commands = authorization.field("commands")?;
    commands.keys(&COMMAND_NAMES)?;
    for name in COMMAND_NAMES {
        if commands
            .field(name)?
            .items()?
            .iter()
            .any(|argument| !matches!(argument, Json::String(value) if !value.is_empty()))
            || commands.field(name)?.items()?.is_empty()
        {
            return Err(format!("pre-run command argv is invalid: {name}"));
        }
    }
    if !matches!(order, 16 | 32) {
        return Err("quadrature must be q16 or q32".into());
    }
    Ok(())
}

fn command_option(command: &Json, name: &str) -> Result<String, String> {
    let arguments = command.items()?;
    let mut values = Vec::new();
    for pair in arguments.windows(2) {
        if pair[0].text()? == name {
            values.push(pair[1].text()?.to_owned());
        }
    }
    if values.len() != 1 {
        return Err(format!("authorized command must contain one {name} option"));
    }
    Ok(values.remove(0))
}

fn verify_authorized_assembly_argv(
    authorization: &Json,
    order: usize,
    actual_argv: &[String],
) -> Result<(), String> {
    let command_name = format!("rust_assembly_q{order}");
    let expected_argv = authorization
        .field("commands")?
        .field(&command_name)?
        .items()?
        .iter()
        .map(|argument| argument.text().map(str::to_owned))
        .collect::<Result<Vec<_>, _>>()?;
    if expected_argv != actual_argv {
        return Err(format!(
            "current Rust assembly argv does not match authorized {command_name}"
        ));
    }
    Ok(())
}

fn verify_bundle_files(authorization: &Json) -> Result<(), String> {
    let recorded = authorization.field("bundle_file_sha256")?;
    let commands = authorization.field("commands")?;
    for (label, order) in [("q16", 16), ("q32", 32)] {
        let command = commands.field(&format!("gismo_{label}"))?;
        if command_option(command, "--quadrature-order")? != order.to_string() {
            return Err(format!(
                "{label} G+Smo command has a different quadrature order"
            ));
        }
        let bundle_path = PathBuf::from(command_option(command, "--bundle")?);
        let bundle_dir =
            if bundle_path.file_name().and_then(|name| name.to_str()) == Some("geometry.xml") {
                bundle_path
                    .parent()
                    .ok_or("authorized geometry.xml has no parent directory")?
                    .to_owned()
            } else {
                bundle_path
            };
        let bundle_dir = bundle_dir
            .canonicalize()
            .map_err(|error| format!("authorized {label} bundle is unavailable: {error}"))?;
        for filename in BUNDLE_FILES {
            let path = bundle_dir.join(filename);
            let expected = recorded.field(label)?.field(filename)?.text()?;
            if sha256_file(&path)? != expected {
                return Err(format!(
                    "authorized {label} bundle hash mismatch: {filename}"
                ));
            }
        }
    }
    Ok(())
}

fn require_pilot_gate(
    root: &Path,
    sequence_sha256: &str,
    order: usize,
    actual_argv: &[String],
) -> Result<String, String> {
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
    let authorization_path =
        root.join("tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json");
    let authorization = read_json(&authorization_path)?;
    verify_authorization_shape(&authorization, order)?;
    verify_authorized_assembly_argv(&authorization, order, actual_argv)?;
    verify_authorized_inputs(root, &authorization)?;
    verify_bundle_files(&authorization)?;
    let input_hashes = authorization.field("input_sha256")?;
    for (name, expected) in [
        ("manifest", MANIFEST_SHA256),
        ("manifest_index", MANIFEST_INDEX_SHA256),
        ("pilot_sequence", PILOT_SEQUENCE_SHA256),
        ("gismo_mapper_audit", MAPPER_AUDIT_SHA256),
        ("boundary_load_audit", BOUNDARY_AUDIT_SHA256),
    ] {
        if input_hashes.field(name)?.text()? != expected {
            return Err(format!("authorization has a mismatched frozen {name} hash"));
        }
    }
    if !gate.field("fieldcraft_solve_enabled")?.bool()? {
        return Err("FieldCraft mechanics assembly is still blocked by pre-run gates".into());
    }
    let campaign_gate = gate
        .field("passed")?
        .field("campaign_environment_snapshot")?;
    let environment_path = root.join("tests/references/gismo_elasticity/campaign_environment.json");
    let environment_sha = sha256_file(&environment_path)?;
    if campaign_gate.field("file_sha256")?.text()? != environment_sha
        || input_hashes.field("campaign_environment")?.text()? != environment_sha
        || !campaign_gate.field("campaign_launch_allowed")?.bool()?
        || !campaign_gate
            .field("gismo_campaign_mechanics_binary_pinned")?
            .bool()?
    {
        return Err("campaign environment or mechanics executable is not pinned".into());
    }
    let environment = read_json(&environment_path)?;
    let wrapper = environment.field("process_local_protocol_wrapper")?;
    if wrapper.field("path")?.text()?
        != "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"
        || wrapper.field("sha256")?.text()? != input_hashes.field("campaign_wrapper")?.text()?
    {
        return Err("campaign environment does not pin the authorized process wrapper".into());
    }
    verify_binary_record(
        &environment,
        &authorization,
        "gismo_mechanics",
        "gismo_campaign_mechanics_driver",
    )?;
    verify_binary_record(
        &environment,
        &authorization,
        "rust_h0_assembly",
        "rust_h0_assembly_driver",
    )?;
    verify_binary_record(&environment, &authorization, "frozen_rust_cli", "rust_cli")?;
    sha256_file(&authorization_path)
}

#[derive(Debug, PartialEq)]
struct R2Invocation {
    manifest_path: PathBuf,
    order: usize,
    output_path: PathBuf,
}

fn parse_r2_invocation(args: &[std::ffi::OsString]) -> Result<Option<R2Invocation>, String> {
    if args.first().and_then(|argument| argument.to_str()) != Some("--r2") {
        return Ok(None);
    }
    if args.len() != 4 {
        return Err("usage: gismo_fieldcraft_h0_assembly --r2 MANIFEST q16|q32 OUTPUT.json".into());
    }
    let order = args[2]
        .to_str()
        .ok_or("quadrature argument is not UTF-8")?
        .strip_prefix('q')
        .ok_or("quadrature must be q16 or q32")?
        .parse::<usize>()
        .map_err(|_| "invalid quadrature order")?;
    if !matches!(order, 16 | 32) {
        return Err("quadrature must be q16 or q32".into());
    }
    Ok(Some(R2Invocation {
        manifest_path: PathBuf::from(&args[1]),
        order,
        output_path: PathBuf::from(&args[3]),
    }))
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let r2_invocation = parse_r2_invocation(&args)?;
    let r2_mode = r2_invocation.is_some();
    let (manifest_path, order, output_path, sequence_sha256) = if let Some(invocation) =
        r2_invocation
    {
        (
            invocation.manifest_path,
            invocation.order,
            invocation.output_path,
            None,
        )
    } else {
        if args.len() != 4 {
            return Err("usage: cargo run --release --example gismo_fieldcraft_h0_assembly -- MANIFEST q16|q32 OUTPUT.json PILOT_SEQUENCE_SHA256".into());
        }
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
        let sequence_sha256 = args[3]
            .to_str()
            .ok_or("pilot sequence hash is not UTF-8")?
            .to_owned();
        (
            PathBuf::from(&args[0]),
            order,
            PathBuf::from(&args[2]),
            Some(sequence_sha256),
        )
    };
    let executable_path = env::current_exe()
        .map_err(|error| error.to_string())?
        .canonicalize()
        .map_err(|error| error.to_string())?;
    let executable = executable_path.to_string_lossy().into_owned();
    let actual_argv = std::iter::once(executable)
        .chain(
            args.iter()
                .map(|argument| {
                    argument
                        .to_str()
                        .map(str::to_owned)
                        .ok_or("assembly argument is not UTF-8")
                })
                .collect::<Result<Vec<_>, _>>()?,
        )
        .collect::<Vec<_>>();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    if output_path.exists() || output_path.is_symlink() {
        return Err("refusing to overwrite an existing pilot assembly result".into());
    }
    let authorization_sha256 = sequence_sha256
        .as_deref()
        .map(|sequence| require_pilot_gate(&root, sequence, order, &actual_argv))
        .transpose()?;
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

    if let Some(sequence) = sequence_sha256.as_deref() {
        let latest_authorization_sha256 = require_pilot_gate(&root, sequence, order, &actual_argv)?;
        if Some(latest_authorization_sha256) != authorization_sha256 {
            return Err("pre-run authorization changed before Rust assembly".into());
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
    let authorization_json = authorization_sha256
        .as_deref()
        .map(string)
        .unwrap_or(Json::Null);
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
        ("authorization_record_sha256", authorization_json),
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
    let mut result = result;
    if r2_mode {
        let Json::Object(fields) = &mut result else {
            return Err("internal assembly result is not an object".into());
        };
        fields.insert("execution_protocol".into(), string("fieldcraft_h0_r2"));
        fields.insert("frozen_input_revision".into(), string(INPUT_REVISION));
        fields.insert("parent_protocol_commit".into(), string(PROTOCOL_COMMIT));
        fields.insert(
            "source_model_sha256".into(),
            manifest.field("source")?.field("model_sha256")?.clone(),
        );
        fields.insert(
            "assembly_binary_sha256".into(),
            string(sha256_file(&executable_path)?),
        );
    }
    let serialized = result.to_string();
    fs::write(&output_path, serialized).map_err(|error| error.to_string())?;
    println!(
        "assembled Rust h0 q{order}; mechanics_solved=false; output={}",
        output_path.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn os_args(values: &[&str]) -> Vec<std::ffi::OsString> {
        values.iter().map(std::ffi::OsString::from).collect()
    }

    #[test]
    fn r2_command_accepts_only_the_fixed_h0_quadrature_orders() {
        let parsed = parse_r2_invocation(&os_args(&[
            "--r2",
            "h0-manifest.json",
            "q16",
            "assembly.json",
        ]))
        .unwrap()
        .unwrap();
        assert_eq!(parsed.order, 16);
        assert_eq!(parsed.manifest_path, PathBuf::from("h0-manifest.json"));
        assert_eq!(parsed.output_path, PathBuf::from("assembly.json"));

        assert!(parse_r2_invocation(&os_args(&[
            "--r2",
            "h0-manifest.json",
            "q8",
            "assembly.json",
        ]))
        .is_err());
        assert!(parse_r2_invocation(&os_args(&[
            "--r2",
            "h0-manifest.json",
            "q16",
            "assembly.json",
            "extra",
        ]))
        .is_err());
    }

    #[test]
    fn positional_r1_invocation_is_not_reclassified_as_r2() {
        assert!(parse_r2_invocation(&os_args(&[
            "h0-manifest.json",
            "q16",
            "assembly.json",
            "sequence-sha",
        ]))
        .unwrap()
        .is_none());
    }

    #[test]
    fn rust_assembly_command_must_match_complete_process_argv() {
        let authorization = parse(
            r#"{"commands":{"rust_assembly_q16":["/opt/pilot/rust-assembly","manifest.json","q16","assembly.json","sequence-sha"]}}"#,
        )
        .expect("synthetic authorization JSON parses");
        let expected = vec![
            "/opt/pilot/rust-assembly".to_owned(),
            "manifest.json".to_owned(),
            "q16".to_owned(),
            "assembly.json".to_owned(),
            "sequence-sha".to_owned(),
        ];
        assert!(verify_authorized_assembly_argv(&authorization, 16, &expected).is_ok());

        let mut changed = expected.clone();
        changed[3] = "unapproved-output.json".to_owned();
        assert!(verify_authorized_assembly_argv(&authorization, 16, &changed).is_err());
    }
}
