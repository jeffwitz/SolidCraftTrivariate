//! Thin filesystem adapter for the versioned native construction service.

use solidcraft_trivariate::interchange::{audit, build, SECTION_FAMILIES};
use solidcraft_trivariate::json::{object, parse, Json};
use solidcraft_trivariate::RationalBezierMap;
use std::env;
use std::fs::{self, OpenOptions};
use std::io::{ErrorKind, Write};
use std::path::Path;
use std::process::ExitCode;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Audit of a stored native feature revision (S3 sidecar): digests and
/// certificate context checked on load, the state rebuilt from its
/// definition and compared with the stored body, the split-edge STEP of the
/// stored body written to `target` (compared with the host import by
/// `scripts/check_native_feature_document.py`).
fn audit_native_feature(path: &str, target: &str) -> Result<Json, String> {
    use solidcraft_trivariate::section_patches::{verified_revision, EditEngine, FeatureReference};
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let revision = solidcraft_trivariate::digest::sha256_hex(text.as_bytes());
    let value = solidcraft_trivariate::json::parse(&text).map_err(|e| format!("{e:?}"))?;
    let reference = FeatureReference {
        uuid: value.field("uuid")?.text()?.to_owned(),
        revision: revision.clone(),
        host_feature: None,
    };
    let feature = verified_revision(&text, &reference)?;
    let rebuilt = feature.definition_body()?;
    let step = feature.export_feature_step()?;
    publish(Path::new(target), &step).map_err(|e| e.to_string())?;
    let engines = feature
        .edits()
        .iter()
        .map(|e| {
            Json::String(match &e.engine {
                EditEngine::NativeParentEdit => "native_parent_edit".into(),
                EditEngine::NativeTopologyEdit => "native_topology_edit".into(),
                EditEngine::SectionRebuild { reason, .. } => format!("section_rebuild ({reason})"),
            })
        })
        .collect();
    // Typed operations: kind and partition change of every edit.
    let operations = feature
        .edits()
        .iter()
        .map(|e| {
            let kind = if matches!(
                &e.operation,
                solidcraft_trivariate::section_patches::NativeOperation::PassageRound { .. }
            ) {
                "passage_round"
            } else if matches!(
                &e.operation,
                solidcraft_trivariate::section_patches::NativeOperation::StockJunction { .. }
            ) {
                "stock_junction"
            } else if e.cap().is_some() {
                "cap_treatment"
            } else if e.operation.blind_pocket().is_some() {
                "blind_pocket"
            } else if e.operation.cut().is_some() {
                "through_cut"
            } else {
                "transverse_profile_cut"
            };
            Json::String(format!("{kind} ({})", e.partition_change.name()))
        })
        .collect();
    Ok(object([
        ("uuid", Json::String(reference.uuid)),
        ("operations", Json::Array(operations)),
        ("revision", Json::String(revision)),
        ("body_digest", value.field("body_digest")?.clone()),
        ("context", value.field("context")?.clone()),
        ("edits", Json::Number(feature.edits().len().to_string())),
        ("engines", Json::Array(engines)),
        (
            "definition_reproduces_body",
            Json::Bool(&rebuilt == feature.body()),
        ),
    ]))
}

fn read(path: &str) -> Result<Json, String> {
    parse(&fs::read_to_string(path).map_err(|e| e.to_string())?).map_err(str::to_owned)
}

/// Resolve existing symlinks before comparing export destinations. For new
/// directories resolve their nearest existing ancestor. Refuse ambiguous
/// parent traversal below a directory which has not been created yet.
fn export_path_key(path: &Path) -> std::io::Result<std::path::PathBuf> {
    match fs::symlink_metadata(path) {
        Ok(_) => fs::canonicalize(path),
        Err(e) if e.kind() == ErrorKind::NotFound => {
            let name = path.file_name().ok_or(e)?;
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Ok(export_path_key(parent)?.join(name))
        }
        Err(e) => Err(e),
    }
}

fn distinct_export_paths(paths: &[&String]) -> Result<(), String> {
    let mut keys = std::collections::BTreeSet::new();
    #[cfg(unix)]
    let mut inodes = std::collections::BTreeSet::new();
    for path in paths {
        let path = Path::new(path);
        let key = export_path_key(path).map_err(|e| format!("{}: {e}", path.display()))?;
        if !keys.insert(key) {
            return Err("export-gismo input and output paths must be distinct".into());
        }
        #[cfg(unix)]
        if let Ok(metadata) = fs::metadata(path) {
            use std::os::unix::fs::MetadataExt;
            if !inodes.insert((metadata.dev(), metadata.ino())) {
                return Err("export-gismo input and output paths must be distinct".into());
            }
        }
    }
    Ok(())
}

fn publish(target: &Path, contents: &str) -> std::io::Result<()> {
    publish_text(target, contents, true)
}
fn publish_text(target: &Path, contents: &str, newline: bool) -> std::io::Result<()> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let dir = target
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(dir)?;
    loop {
        let name = format!(
            ".trivariate-{}-{}.tmp",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        );
        let temp = dir.join(name);
        if temp == target {
            continue;
        }
        let mut file = match OpenOptions::new().write(true).create_new(true).open(&temp) {
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            other => other?,
        };
        let result = (|| {
            file.write_all(contents.as_bytes())?;
            if newline && !contents.ends_with('\n') {
                file.write_all(b"\n")?;
            }
            file.sync_all()?;
            drop(file);
            fs::rename(&temp, target)
        })();
        if result.is_err() {
            let _ = fs::remove_file(temp);
        }
        return result;
    }
}

const COMMANDS_AND_EVALUATORS: &str = r#"{"commands":["build","audit","classify-transverse-transitions","crossed-bending","conforming-bending","cover-cylinder","compose-axial","annulus-edges","assemble-patches","plan-patches","reduce-axial-knots","recover-spline-parent","recover-pair-parents","refine-thb-strip","export-thb-extraction","solve-thb-strip","check-thb-galerkin","export-parent-field","audit-parent-field","check-parent-galerkin","export-parent-stiffness","solve-parent-field","spline-eligibility","recover-translation-columns","solve-inherited","export-inherited-space","audit-inherited-space","solve-inherited-space","plan-sketch","crossed-boolean","evaluate","capabilities","export-step","export-host-step","certify-map","export-analysis","export-sketch-analysis","export-nurbs-space","export-adaptive","inspect-travel","solve-job","differentiate-job","import-solidcraft","import-solidcraft-sketch","sketch-preview","extrude-sketch","export-field-vtu","export-geometry-vtu","edit-bore-intervals","edit-s3-stock-rim","edit-fieldcraft-bore-rims","audit-native-feature","compile-station-solid"],"evaluators":{"rational_bezier_tensor":{"degrees":[[1,1,1],[1,1,2],[1,1,3],[1,2,1],[1,2,2],[1,2,3],[1,3,1],[1,3,2],[1,3,3],[2,1,1],[2,1,2],[2,1,3],[2,2,1],[2,2,2],[2,2,3],[2,3,1],[2,3,2],[2,3,3],[3,1,1],[3,1,2],[3,1,3],[3,2,1],[3,2,2],[3,2,3],[3,3,1],[3,3,2],[3,3,3]],"domain":[[0,1],[0,1],[0,1]]}}}"#;

fn capabilities() -> Result<Json, String> {
    let mut result = parse(COMMANDS_AND_EVALUATORS)?;
    let Json::Object(fields) = &mut result else {
        return Err("invalid capabilities".into());
    };
    if let Some(Json::Array(commands)) = fields.get_mut("commands") {
        commands.push(Json::String("export-gismo".into()));
        commands.push(Json::String("revolve-sketch".into()));
    }
    let families = [
        "affine_pair_v1",
        "annular_pair_v1",
        "filleted_bracket_v1",
        "movable_bore_v1",
        "pocket_depth_v1",
        "exact_bore_v1",
        "row_bores_v1",
        "overlap_bore_v1",
        "axial_boolean_v1",
        "crescent_pocket_v1",
        "parameterized_bracket_v1",
        "travelling_bore_v1",
        "travelling_bore_bounded_v1",
        "ruled_section_sweep_v1",
        "coaxial_feature_program_v1",
        "circular_bend_v1",
        "orthogonal_feature_program_v1",
        "polygon_prism_v1",
        "polygonal_perforated_prism_v1",
        "polygon_circular_bores_v1",
        "polygon_interval_bores_v1",
        "polygon_counterbores_v1",
        "polygon_countersinks_v1",
        "nurbs_multiloop_v1",
        "nurbs_edge_loops_v1",
        "g2_cross_plate_v1",
        "s3_face_pocket_v1",
        "primitive_sweep_v1",
        "nurbs_sketch_strip_v1",
        "sketch_layer_partition_v1",
        "sketch_boolean_layers_v1",
        "orthogonal_sketch_features_v1",
        "nurbs_cross_bores_v1",
        "nurbs_cross_bores_bounded_v1",
        "nurbs_cross_oval_v1",
        "rational_sector_prism_v1",
        "affine_image_v1",
        "curved_sketch_layers_v1",
        "box_cylinder_boolean_v1",
        "box_cylinder_boolean_suite_v1",
        "oblique_blind_pockets_v1",
    ]
    .into_iter()
    .chain(SECTION_FAMILIES)
    .map(|s| Json::String(s.to_owned()))
    .collect();
    fields.insert("families".into(), Json::Array(families));
    Ok(result)
}

fn diagnostic(status: &str, reason: &str) -> Json {
    object([
        ("status", Json::String(status.into())),
        ("reason", Json::String(reason.into())),
    ])
}

fn map_data<T: std::str::FromStr>(map: &Json) -> Result<([usize; 3], Vec<[T; 4]>), &'static str> {
    map.keys(&["degrees", "controls"])?;
    let degrees = map
        .field("degrees")?
        .items()?
        .iter()
        .map(Json::number)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected three degrees")?;
    let mut controls = Vec::new();
    for point in map.field("controls")?.items()? {
        controls.push(
            point
                .items()?
                .iter()
                .map(Json::number)
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "expected four homogeneous coordinates")?,
        );
    }
    Ok((degrees, controls))
}

fn certify_map(map: &Json, leaves: &str, depth: &str) -> Result<Json, &'static str> {
    use solidcraft_trivariate::spatial_certificate::{
        certify_spatial, CertificateBudget, CertificateStatus,
    };
    let (degrees, controls) = map_data::<i64>(map)?;
    let budget = CertificateBudget {
        max_leaves: leaves.parse().map_err(|_| "invalid leaf budget")?,
        max_depth: depth.parse().map_err(|_| "invalid depth budget")?,
    };
    let result = certify_spatial(degrees, &controls, budget);
    let numeric = |x: f64| Json::Number(x.to_string());
    let integer = |x: usize| Json::Number(x.to_string());
    let witness = result.witness.map(|w| {
        object([
            (
                "axes",
                Json::Array(
                    w.domain
                        .axes
                        .map(|interval| {
                            object([
                                ("numerator", integer(interval.numerator as usize)),
                                ("depth", integer(interval.depth.into())),
                            ])
                        })
                        .into(),
                ),
            ),
            (
                "upper_corner",
                Json::Array(w.upper_corner.map(Json::Bool).into()),
            ),
            (
                "determinant_upper_bound_mm3",
                numeric(w.determinant_upper_bound_mm3),
            ),
        ])
    });
    let status = match result.status {
        CertificateStatus::Valid => "valid",
        CertificateStatus::Invalid => "invalid",
        CertificateStatus::Indeterminate => "indeterminate",
    };
    Ok(object([
        ("status", Json::String(status.into())),
        (
            "quantity",
            Json::String("local Jacobian determinant on the closed unit cube".into()),
        ),
        (
            "method",
            Json::String("outward_interval_tensor_Bernstein".into()),
        ),
        (
            "determinant_lower_bound_mm3",
            result
                .determinant_lower_bound_mm3
                .map_or(Json::Null, numeric),
        ),
        ("witness", witness.unwrap_or(Json::Null)),
        ("leaves_used", integer(result.leaves_used)),
        (
            "max_depth_reached",
            integer(result.max_depth_reached.into()),
        ),
        (
            "reason",
            result.reason.map_or(Json::Null, |s| Json::String(s.into())),
        ),
    ]))
}

fn inspect_travel(center: &str) -> Result<Json, &'static str> {
    use solidcraft_trivariate::travelling_bore_events::analyze_travelling_bore;
    let r = analyze_travelling_bore(
        center
            .parse()
            .map_err(|_| "invalid integer center in micrometres")?,
    )?;
    let a = r.areas;
    let n = |x: f64| Json::Number(x.to_string());
    Ok(object([
        ("status", Json::String("evaluated".into())),
        ("center_x_um", Json::Number(r.center_um.to_string())),
        ("ideal_volume_mm3", n(r.volume_mm3)),
        ("dvolume_dcenter_mm2", n(r.dvolume_dcenter_mm2)),
        (
            "domain_signature",
            object([
                (
                    "bore_plate",
                    Json::String(format!("{:?}", r.physical.bore_plate)),
                ),
                (
                    "bore_pocket",
                    Json::String(format!("{:?}", r.physical.bore_pocket)),
                ),
            ]),
        ),
        (
            "partition_locally_fixed",
            Json::Bool(r.representation.locally_fixed_partition),
        ),
        (
            "center_sides_in_x_order",
            Json::Array(
                r.representation
                    .center_sides
                    .map(|s| Json::Number(s.to_string()))
                    .into(),
            ),
        ),
        (
            "integer_cut_ordinates",
            Json::Bool(r.representation.integer_cut_ordinates),
        ),
        (
            "geometry_derivative_status",
            Json::String("unavailable".into()),
        ),
        (
            "tangencies",
            Json::Array(
                r.events
                    .into_iter()
                    .flatten()
                    .map(|e| Json::String(e.feature.into()))
                    .collect(),
            ),
        ),
        (
            "ideal_boundary_areas_mm2",
            object([
                ("lower_bore", n(a.bore_wall_below_pocket_mm2)),
                ("upper_bore", n(a.bore_wall_above_pocket_mm2)),
                ("pocket_walls", n(a.pocket_vertical_walls_mm2)),
                ("pocket_floor", n(a.pocket_floor_mm2)),
                ("top", n(a.plate_top_mm2)),
                ("bottom", n(a.plate_bottom_mm2)),
                ("outer_vertical", n(a.plate_outer_vertical_walls_mm2)),
            ]),
        ),
    ]))
}

const USAGE: &str = "usage: solidcraft-trivariate classify-transverse-transitions MODEL OUTPUT | refine-thb-strip MODEL PLAN PACKAGE | export-thb-extraction PACKAGE OUT | solve-thb-strip PACKAGE prepared|local JOB OUT | check-thb-galerkin PACKAGE ORDER | recover-spline-parent MODEL OUT | recover-pair-parents MODEL REPORT | export-parent-field MODEL OUT | audit-parent-field MODEL FIELD | check-parent-galerkin MODEL ORDER | export-parent-stiffness MODEL ORDER OUT | solve-parent-field MODEL JOB OUT | recover-translation-columns MODEL AXIS | spline-eligibility MODEL | export-inherited-space MODEL PLAN OUT | audit-inherited-space PACKAGE | solve-inherited-space PACKAGE JOB OUT | solve-inherited MODEL JOB OUT | cover-cylinder MODEL 2|3 OUT | compose-axial JOB OUT | annulus-edges LAYOUT PROFILE OUT | assemble-patches MODEL LAYOUT OUTPUT | plan-patches MODEL OUTPUT | reduce-axial-knots PATCHES OUTPUT | capabilities | crossed-boolean RECIPE OP OUTPUT | crossed-bending MODEL NV NW QUADRATURE OUTPUT | conforming-bending MODEL NV NW QUADRATURE C0|C1 OUTPUT | plan-sketch RECIPE | build RECIPE OUTPUT | audit MODEL | evaluate MAP U V W | export-step MODEL OUTPUT | export-host-step MODEL OUTPUT | certify-map MAP MAX_LEAVES MAX_DEPTH | export-analysis MODEL GAUSS_ORDER OUTPUT | export-sketch-analysis MODEL GAUSS_ORDER OUTPUT | export-nurbs-space MODEL OUTPUT | export-adaptive MODEL PLAN GAUSS_ORDER OUTPUT | extrude-sketch TIMELINE OUTPUT | sketch-preview TIMELINE SKETCH_ID OUTPUT | import-solidcraft SCRIPT OUTPUT | import-solidcraft-sketch TIMELINE OUTPUT | solve-job MODEL JOB OUTPUT | differentiate-job MODEL JOB DIRECTION OUTPUT | export-field-vtu RESULT SUBDIVISIONS OUTPUT | export-geometry-vtu MODEL SUBDIVISIONS OUTPUT | edit-bore-intervals MODEL EDITS OUTPUT | edit-s3-stock-rim MODEL sharp|chamfer|fillet OUTPUT.json|OUTPUT.step | edit-fieldcraft-bore-rims MODEL STATE OUTPUT.json|OUTPUT.step | inspect-travel CENTER_X_UM | compile-station-solid RECIPE OUTPUT.json|OUTPUT.step | audit-native-feature SIDECAR OUTPUT.step";

fn run(args: &[String]) -> Result<Json, String> {
    match args {
        [cmd, source, direction, offset, degrees, target] if cmd == "revolve-sketch" => {
            distinct_export_paths(&[source, target])
                .map_err(|e| e.replace("export-gismo", "revolve-sketch"))?;
            let axis = match direction.as_str() {
                "x" => 0,
                "y" => 1,
                _ => return Err("expected x or y".into()),
            };
            let (body, error) = solidcraft_trivariate::revolution::revolve(
                &read(source)?,
                axis,
                offset
                    .parse()
                    .map_err(|_| "expected rational offset in mm")?,
                degrees.parse().map_err(|_| "expected integer degrees")?,
            )?;
            let output = match Path::new(target).extension().and_then(|s| s.to_str()) {
                Some("step" | "stp") => body.export_step_split_edges()?,
                Some("json") => body.to_json().to_string(),
                _ => return Err("expected .json or .step".into()),
            };
            publish(Path::new(target), &output).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("parents", Json::Number(body.parents.len().to_string())),
                ("trim_error_bound_mm", Json::String(error.to_string())),
            ]))
        }
        [cmd] if cmd == "capabilities" => capabilities(),
        [cmd, model, target] if cmd == "classify-transverse-transitions" => {
            let report = solidcraft_trivariate::transverse_transitions::classify(&read(model)?)
                .map_err(str::to_owned)?;
            publish(Path::new(target), &report.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("classified".into())),
                (
                    "interfaces",
                    Json::Number(report.items().map_err(str::to_owned)?.len().to_string()),
                ),
            ]))
        }
        [cmd, path, state, target]
            if matches!(
                cmd.as_str(),
                "edit-fieldcraft-bore-rims" | "edit-s3-stock-rim"
            ) =>
        {
            use solidcraft_trivariate::{fieldcraft_rims, s3_stock_rim};
            let source = read(path)?;
            let path = Path::new(target);
            let step = match path.extension().and_then(|s| s.to_str()) {
                Some("json") => false,
                Some("step") => true,
                _ => return Err("expected .json or .step output".into()),
            };
            let contents = if cmd == "edit-fieldcraft-bore-rims" {
                if step {
                    fieldcraft_rims::export_step(&source, state)?
                } else {
                    fieldcraft_rims::construct(&source, state)?.to_string()
                }
            } else {
                let state = match state.as_str() {
                    "sharp" => s3_stock_rim::RimState::Sharp,
                    "chamfer" => s3_stock_rim::RimState::Chamfer,
                    "fillet" => s3_stock_rim::RimState::Fillet,
                    _ => return Err("expected sharp, chamfer or fillet".into()),
                };
                if step {
                    s3_stock_rim::export_step(&source, state)?
                } else {
                    s3_stock_rim::construct(&source, state)?.to_string()
                }
            };
            publish(path, &contents).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("rim_state", Json::String(state.to_owned())),
            ]))
        }
        [cmd, path, op, target] if cmd == "crossed-boolean" => {
            let model = solidcraft_trivariate::g2_cross_plate::boolean::report(&read(path)?, op)?;
            publish(Path::new(target), &model.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                (
                    "blocks",
                    Json::Number(model.field("blocks")?.items()?.len().to_string()),
                ),
            ]))
        }
        [cmd, model, nv, nw, q, target] if cmd == "crossed-bending" => {
            let result = solidcraft_trivariate::crossed_bending::analyze(
                &read(model)?,
                nv.parse().map_err(|_| "invalid v refinement")?,
                nw.parse().map_err(|_| "invalid w refinement")?,
                q.parse().map_err(|_| "invalid quadrature order")?,
            )
            .map_err(str::to_owned)?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("solved".into())),
                ("result", result),
            ]))
        }
        [cmd, model, nv, nw, q, continuity, target] if cmd == "conforming-bending" => {
            let result = solidcraft_trivariate::conforming_bending::analyze(
                &read(model)?,
                nv.parse().map_err(|_| "invalid v refinement")?,
                nw.parse().map_err(|_| "invalid w refinement")?,
                q.parse().map_err(|_| "invalid quadrature order")?,
                continuity,
            )
            .map_err(str::to_owned)?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("solved".into())),
                ("result", result),
            ]))
        }
        [cmd, model, target] if cmd == "recover-pair-parents" => {
            let source = read(model)?;
            let audit = solidcraft_trivariate::interchange::audit(&source)?;
            if audit.field("status")?.text()? != "valid" {
                return Err("pair parent recovery requires an audited valid source model".into());
            }
            let report = solidcraft_trivariate::pair_parent::recover_model_interfaces(&source)?;
            publish(Path::new(target), &report.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("interfaces", report.field("interface_count")?.clone()),
                ("recovered", report.field("recovered_count")?.clone()),
                ("refused", report.field("refused_count")?.clone()),
                (
                    "indeterminate",
                    report.field("indeterminate_count")?.clone(),
                ),
            ]))
        }
        [cmd, model, plan, target] if cmd == "refine-thb-strip" => {
            let source = read(model)?;
            let package = match solidcraft_trivariate::thb_job::compile(&source, &read(plan)?) {
                Ok(value) => value,
                Err(reason) => return Ok(solidcraft_trivariate::thb_job::refusal(&source, reason)),
            };
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                (
                    "scalar_dofs",
                    package.field("field")?.field("local_scalar_dofs")?.clone(),
                ),
            ]))
        }
        [cmd, package, target] if cmd == "export-thb-extraction" => {
            let field = solidcraft_trivariate::thb_job::replay(&read(package)?)?;
            publish(Path::new(target), &field.document().to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("leaf_count", Json::Number(field.leaves.len().to_string())),
            ]))
        }
        [cmd, package, q] if cmd == "check-thb-galerkin" => {
            Ok(solidcraft_trivariate::thb_job::galerkin(
                &read(package)?,
                q.parse().map_err(|_| "invalid quadrature order")?,
            )?)
        }
        [cmd, package, mode, job, target] if cmd == "solve-thb-strip" => {
            let result = solidcraft_trivariate::thb_job::solve(&read(package)?, mode, &read(job)?)?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(result)
        }
        [cmd, model, target] if cmd == "export-parent-field" => {
            let field = solidcraft_trivariate::parent_field::build(&read(model)?)?;
            publish(Path::new(target), &field.extraction.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("scalar_dofs", Json::Number(field.ndof.to_string())),
            ]))
        }
        [cmd, model, q, target] if cmd == "export-parent-stiffness" => {
            let package = solidcraft_trivariate::parent_field::stiffness_package(
                &read(model)?,
                q.parse().map_err(|_| "invalid quadrature order")?,
            )?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([("status", Json::String("exported".into()))]))
        }
        [cmd, model, q] if cmd == "check-parent-galerkin" => {
            Ok(solidcraft_trivariate::parent_field::check_galerkin(
                &read(model)?,
                q.parse().map_err(|_| "invalid quadrature order")?,
            )?)
        }
        [cmd, model, field] if cmd == "audit-parent-field" => {
            let parent = solidcraft_trivariate::parent_field::build(&read(model)?)?;
            if parent.extraction != read(field)? {
                return Err("parent field differs from exact extraction replay".into());
            }
            Ok(object([
                ("status", Json::String("valid".into())),
                ("scalar_dofs", Json::Number(parent.ndof.to_string())),
            ]))
        }
        [cmd, model, job, target] if cmd == "solve-parent-field" => {
            let field = solidcraft_trivariate::parent_field::build(&read(model)?)?;
            let answer = field.solve(&read(job)?)?;
            publish(Path::new(target), &answer.to_string()).map_err(|e| e.to_string())?;
            Ok(answer)
        }
        [cmd, model] if cmd == "spline-eligibility" => Ok(
            solidcraft_trivariate::spline_support::eligibility_report(&read(model)?)?,
        ),
        [cmd, model, axis] if cmd == "recover-translation-columns" => Ok(
            solidcraft_trivariate::spline_support::recover_translation_columns(
                &read(model)?,
                axis.parse().map_err(|_| "expected a local axis in 0..3")?,
            )?,
        ),
        [cmd, model, job, target] if cmd == "solve-inherited" => {
            let result = solidcraft_trivariate::extracted_space::solve_inherited(
                &read(model)?,
                &read(job)?,
            )?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(result)
        }
        [cmd, model, target] if cmd == "recover-spline-parent" => {
            use solidcraft_trivariate::spline_support::{
                audit_parent, recover_complete_parent, serialize_support,
            };
            let parent = recover_complete_parent(&read(model)?)?;
            publish(Path::new(target), &serialize_support(&parent).to_string())
                .map_err(|e| e.to_string())?;
            Ok(audit_parent(&parent))
        }
        [cmd, model, plan, target] if cmd == "export-inherited-space" => {
            let package =
                solidcraft_trivariate::inherited_space::compile(&read(model)?, &read(plan)?)?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                (
                    "scalar_dofs",
                    package.field("field")?.field("scalar_dofs")?.clone(),
                ),
            ]))
        }
        [cmd, package, job, target] if cmd == "solve-inherited-space" => {
            let package = read(package)?;
            let model = package.field("geometry")?;
            let space = solidcraft_trivariate::inherited_space::replay(&package)?;
            let result =
                solidcraft_trivariate::section_manufactured::solve(model, &space, &read(job)?)?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(result)
        }
        [cmd, model] if cmd == "audit-inherited-space" => Ok(
            solidcraft_trivariate::inherited_space::audit_package(&read(model)?)?,
        ),
        [cmd, model, count, target] if cmd == "cover-cylinder" => {
            let cover = solidcraft_trivariate::cylinder_tensor_covers::build_cover(
                &read(model)?,
                count.parse().map_err(|_| "invalid patch count")?,
            )?;
            publish(Path::new(target), &cover.to_string()).map_err(|e| e.to_string())?;
            Ok(object([(
                "patch_count",
                cover.field("patch_count")?.clone(),
            )]))
        }
        [cmd, job, target] if cmd == "compose-axial" => {
            let result = solidcraft_trivariate::composed_axial::build_document(&read(job)?)?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(object([(
                "volume_mm3",
                result.field("volume_mm3")?.clone(),
            )]))
        }
        [cmd, layout, profile, target] if cmd == "annulus-edges" => {
            use solidcraft_trivariate::annulus_edges::{build_edge_model, EdgeLayout, EdgeProfile};
            let layout = match layout.as_str() {
                "four-linear" => EdgeLayout::OriginalLinear,
                "four-quadratic" => EdgeLayout::OriginalQuadratic,
                "prepared-ten" => EdgeLayout::PreparedTen,
                "prepared-twenty" => EdgeLayout::PreparedTwenty,
                _ => return Err("unknown annulus layout".into()),
            };
            let profile = match profile.as_str() {
                "sharp" => EdgeProfile::Sharp,
                "chamfer" => EdgeProfile::Chamfer,
                "fillet" => EdgeProfile::Fillet,
                _ => return Err("unknown annulus profile".into()),
            };
            let model = build_edge_model(layout, profile)?;
            publish(Path::new(target), &model.to_string()).map_err(|e| e.to_string())?;
            Ok(object([("status", Json::String("exported".into()))]))
        }
        [cmd, model, layout, target] if cmd == "assemble-patches" => {
            let model = read(model)?;
            audit(&model)?;
            let cover = solidcraft_trivariate::nurbs_tensor_assembly::assemble_cover(
                &model,
                &read(layout)?,
            )?;
            publish(Path::new(target), &cover.to_string()).map_err(|e| e.to_string())?;
            Ok(object([(
                "patch_count",
                Json::Number(cover.field("patches")?.items()?.len().to_string()),
            )]))
        }
        [cmd, model_path, target] if cmd == "plan-patches" => {
            let model = read(model_path)?;
            let mut cover = solidcraft_trivariate::gallery_patch_planner::plan(&model)?;
            if let Json::Object(fields) = &mut cover {
                fields.entry("source_model".into()).or_insert_with(|| {
                    Json::String(
                        Path::new(model_path.as_str())
                            .to_string_lossy()
                            .into_owned(),
                    )
                });
            }
            publish(Path::new(target), &cover.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                (
                    "patch_count",
                    Json::Number(cover.field("patches")?.items()?.len().to_string()),
                ),
                (
                    "source_block_count",
                    cover.field("source_block_count")?.clone(),
                ),
                ("schema", cover.field("schema")?.clone()),
            ]))
        }
        [cmd, path, target] if cmd == "reduce-axial-knots" => {
            let compact =
                solidcraft_trivariate::nurbs_knot_reduction::reduce_patch_document(&read(path)?)?;
            publish(Path::new(target), &compact.to_string()).map_err(|e| e.to_string())?;
            Ok(object([(
                "patch_count",
                Json::Number(compact.field("patches")?.items()?.len().to_string()),
            )]))
        }
        [cmd, path] if cmd == "plan-sketch" => Ok(solidcraft_trivariate::interchange::plan_sketch(
            &read(path)?,
        )?),
        [cmd, center] if cmd == "inspect-travel" => Ok(inspect_travel(center)?),
        [cmd, path, target] if cmd == "export-nurbs-space" => {
            let package = solidcraft_trivariate::nurbs_space::export(&read(path)?)?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("scalar_ndof", package.field("scalar_ndof")?.clone()),
            ]))
        }
        [cmd, path, target] if cmd == "compile-station-solid" => {
            use solidcraft_trivariate::section_patches::{derived_uuid, NativeFeature};
            distinct_export_paths(&[path, target])
                .map_err(|_| "station input and output must be distinct")?;
            let design = read(path)?;
            let uuid = derived_uuid(design.to_string().as_bytes());
            let feature = NativeFeature::compile_station(uuid, design)?;
            let (revision, digest) = feature.revision();
            let out = Path::new(target);
            let data = match out.extension().and_then(|v| v.to_str()) {
                Some("json") => revision,
                Some("step" | "stp") => feature.export_feature_step()?,
                _ => return Err("expected a .json or .step station output".into()),
            };
            publish_text(out, &data, false).map_err(|e| e.to_string())?;
            Ok(object([
                ("uuid", Json::String(feature.uuid().into())),
                ("revision", Json::String(digest)),
                (
                    "certificate",
                    feature
                        .station_report()
                        .ok_or("missing station report")?
                        .clone(),
                ),
            ]))
        }
        [cmd, path, target] if cmd == "audit-native-feature" => audit_native_feature(path, target),
        [cmd, path] if cmd == "audit" => Ok(audit(&read(path)?).unwrap_or_else(|reason| {
            diagnostic(
                if reason.ends_with("_indeterminate_bernstein") {
                    "indeterminate"
                } else {
                    "invalid"
                },
                reason,
            )
        })),
        [cmd, recipe, target] if cmd == "build" => {
            let model = build(&read(recipe)?)?;
            let report = audit(&model)?;
            if report.field("status")?.text()? == "valid" {
                publish(Path::new(target), &model.to_string()).map_err(|e| e.to_string())?;
            }
            Ok(report)
        }
        [cmd, source, target] if cmd == "extrude-sketch" => {
            let model = solidcraft_trivariate::solidcraft_polygon::extrude_preview(&read(source)?)?;
            let report = audit(&model)?;
            if report.field("status")?.text()? != "valid" {
                return Err("extrusion failed native audit".into());
            }
            publish(Path::new(target), &model.to_string()).map_err(|e| e.to_string())?;
            Ok(report)
        }
        [cmd, source, id, target] if cmd == "sketch-preview" => {
            let descriptor = solidcraft_trivariate::solidcraft_preview::descriptor(
                &read(source)?,
                id.parse().map_err(|_| "invalid sketch id")?,
            )?;
            publish(Path::new(target), &descriptor.to_string()).map_err(|e| e.to_string())?;
            Ok(object([(
                "block_count",
                descriptor.field("block_count")?.clone(),
            )]))
        }
        [cmd, source, target]
            if cmd == "import-solidcraft" || cmd == "import-solidcraft-sketch" =>
        {
            let input = read(source)?;
            let model = if cmd == "import-solidcraft-sketch" {
                solidcraft_trivariate::solidcraft_sketch_features::import_sketch_timeline(&input)?
            } else {
                solidcraft_trivariate::solidcraft_bridge::import_script(&input)?
            };
            let report = audit(&model)?;
            publish(Path::new(target), &model.to_string()).map_err(|e| e.to_string())?;
            Ok(report)
        }
        [cmd, model, job, direction, target] if cmd == "differentiate-job" => {
            let result = solidcraft_trivariate::mechanical_job::differentiate_job(
                &read(model)?,
                &read(job)?,
                &read(direction)?,
            )?;
            publish(Path::new(target), &result.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("evaluated".into())),
                ("schema", result.field("schema")?.clone()),
            ]))
        }
        [cmd, model, edits, target] if cmd == "edit-bore-intervals" => {
            let (candidate, report) =
                solidcraft_trivariate::interval_bores_edit::edit(&read(model)?, &read(edits)?)?;
            publish(Path::new(target), &candidate.to_string()).map_err(|e| e.to_string())?;
            Ok(report)
        }
        [cmd, model, job, target] if cmd == "solve-job" => {
            let solution =
                solidcraft_trivariate::mechanical_job::solve_job(&read(model)?, &read(job)?)?;
            publish(Path::new(target), &solution.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("solved".into())),
                ("schema", solution.field("schema")?.clone()),
                (
                    "relative_residual",
                    solution.field("relative_residual")?.clone(),
                ),
            ]))
        }
        [cmd, path, samples, target] if cmd == "export-geometry-vtu" => {
            let n = samples
                .parse()
                .map_err(|_| "invalid geometry subdivision count")?;
            let vtu = solidcraft_trivariate::geometry_vtu::export_geometry_vtu(&read(path)?, n)?;
            publish(Path::new(target), &vtu).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("format", Json::String("VTK XML UnstructuredGrid".into())),
            ]))
        }
        [cmd, path, samples, target] if cmd == "export-field-vtu" => {
            let n = samples
                .parse()
                .map_err(|_| "invalid field subdivision count")?;
            let vtu = solidcraft_trivariate::field_vtu::export_field_vtu(&read(path)?, n)?;
            publish(Path::new(target), &vtu).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("format", Json::String("VTK XML UnstructuredGrid".into())),
            ]))
        }
        [cmd, path, order, target] if cmd == "export-analysis" => {
            let package = solidcraft_trivariate::solver_package::export_analysis(
                &read(path)?,
                order.parse().map_err(|_| "invalid quadrature order")?,
            )?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("schema", package.field("schema")?.clone()),
            ]))
        }
        [cmd, model_path, mode, geometry_path, geometry_map_path, boundary_map_path, audit_path]
            if cmd == "export-gismo" =>
        {
            if mode == "conforming-analysis" {
                return Err("refused:gismo_conforming_analysis_export_not_implemented: analysis space, trace constraints, quadrature and field qualification are separate contracts".into());
            }
            if mode != "native-parents" {
                return Err(
                    "export-gismo mode must be native-parents or conforming-analysis".into(),
                );
            }
            let paths = [
                model_path,
                geometry_path,
                geometry_map_path,
                boundary_map_path,
                audit_path,
            ];
            distinct_export_paths(&paths)?;
            let body = solidcraft_trivariate::nurbs_body::NurbsBody::from_json(&read(model_path)?)
                .map_err(str::to_owned)?;
            let exported =
                solidcraft_trivariate::gismo_export::export_native_parent_representation(&body)
                    .map_err(|reason| reason.to_owned())?;
            publish(Path::new(geometry_path), &exported.geometry_xml)
                .map_err(|error| error.to_string())?;
            publish(
                Path::new(geometry_map_path),
                &exported.geometry_map_json.to_string(),
            )
            .map_err(|error| error.to_string())?;
            publish(
                Path::new(boundary_map_path),
                &exported.boundary_map_json.to_string(),
            )
            .map_err(|error| error.to_string())?;
            publish(
                Path::new(audit_path),
                &exported.export_audit_json.to_string(),
            )
            .map_err(|error| error.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("mode", Json::String("native-parents".into())),
                ("geometry_format", Json::String("G+Smo XML".into())),
                (
                    "geometry_map_schema",
                    exported.geometry_map_json.field("schema")?.clone(),
                ),
                (
                    "boundary_map_schema",
                    exported.boundary_map_json.field("schema")?.clone(),
                ),
                (
                    "audit_schema",
                    exported.export_audit_json.field("schema")?.clone(),
                ),
                ("parent_count", Json::Number(body.parents.len().to_string())),
                (
                    "interface_count",
                    Json::Number(body.interfaces.len().to_string()),
                ),
            ]))
        }
        [cmd, path, order, target] if cmd == "export-sketch-analysis" => {
            let package = solidcraft_trivariate::solver_package::export_sketch_analysis(
                &read(path)?,
                order.parse().map_err(|_| "invalid quadrature order")?,
            )?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("schema", package.field("schema")?.clone()),
            ]))
        }
        [cmd, model, plan, order, target] if cmd == "export-adaptive" => {
            let package = solidcraft_trivariate::adaptive_package::export_adaptive_package(
                &read(model)?,
                &read(plan)?,
                order.parse().map_err(|_| "invalid quadrature order")?,
            )?;
            publish(Path::new(target), &package.to_string()).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("schema", package.field("schema")?.clone()),
                (
                    "package_extension",
                    package.field("package_extension")?.clone(),
                ),
            ]))
        }
        [cmd, path, target] if cmd == "export-step" || cmd == "export-host-step" => {
            let model = read(path)?;
            let step = if cmd == "export-host-step"
                && model.field("schema").and_then(Json::text)
                    == Ok(solidcraft_trivariate::nurbs_body::codec::SCHEMA)
            {
                solidcraft_trivariate::nurbs_body::NurbsBody::from_json(&model)?
                    .export_step_split_edges()?
            } else if solidcraft_trivariate::embedded_edge_edit::is_operand(&model)
                && cmd == "export-host-step"
            {
                use solidcraft_trivariate::embedded_edge_edit::HostProjection;
                HostProjection::from_operand(&model)
                    .and_then(|projection| projection.export_step())
                    .map_err(|error| error.details.explanation)?
            } else if model.field("schema").and_then(Json::text)
                == Ok("fieldcraft_bore_rim_spans_v1")
            {
                solidcraft_trivariate::fieldcraft_rims::export_stored_step(&model)?
            } else if cmd == "export-host-step" {
                solidcraft_trivariate::edge_treatment_complex::export_host_operand_step(&model)?
            } else {
                if model.field("solidcraft_operand").is_ok() {
                    solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(
                        &model,
                    )?;
                }
                solidcraft_trivariate::step_boundary::export_step(&model)?
            };
            publish(Path::new(target), &step).map_err(|e| e.to_string())?;
            Ok(object([
                ("status", Json::String("exported".into())),
                ("format", Json::String("STEP AP214 boundary".into())),
            ]))
        }
        [cmd, path, leaves, depth] if cmd == "certify-map" => {
            Ok(certify_map(&read(path)?, leaves, depth)?)
        }
        [cmd, path, u, v, w] if cmd == "evaluate" => {
            let (degrees, controls) = map_data::<f64>(&read(path)?)?;
            let map = match RationalBezierMap::new(degrees, controls) {
                Ok(map) => map,
                Err(solidcraft_trivariate::MapError::UnsupportedDegrees) => {
                    return Ok(diagnostic("unsupported", "unsupported degree family"))
                }
                Err(error) => return Err(error.to_string()),
            };
            let parameter = |s: &str| s.parse::<f64>().map_err(|_| "invalid parameter");
            let res = map
                .evaluate([parameter(u)?, parameter(v)?, parameter(w)?])
                .map_err(|e| e.to_string())?;
            let vector = |a: [f64; 3]| {
                Json::Array(a.into_iter().map(|x| Json::Number(x.to_string())).collect())
            };
            Ok(object([
                ("status", Json::String("evaluated".into())),
                ("position", vector(res.position)),
                (
                    "jacobian_columns",
                    Json::Array(res.jacobian_columns.into_iter().map(vector).collect()),
                ),
            ]))
        }
        _ => Err(USAGE.into()),
    }
}

fn main() -> ExitCode {
    let args: Vec<_> = env::args().skip(1).collect();
    if matches!(args.as_slice(), [flag] if flag == "--help" || flag == "-h") {
        println!("{USAGE} | revolve-sketch SECTION x|y OFFSET_MM DEGREES OUTPUT.json|OUTPUT.step | export-gismo NATIVE_BODY native-parents|conforming-analysis geometry.xml geometry-map.json boundary-map.json export-audit.json");
        return ExitCode::SUCCESS;
    }
    let report = run(&args).unwrap_or_else(|e| {
        object([
            (
                "status",
                Json::String(
                    if e.starts_with("refused:") {
                        "refused"
                    } else if e.ends_with("_indeterminate_bernstein")
                        || e.starts_with("indeterminate:")
                    {
                        "indeterminate"
                    } else {
                        "error"
                    }
                    .into(),
                ),
            ),
            ("reason", Json::String(e)),
        ])
    });
    println!("{report}");
    match report.field("status").and_then(Json::text) {
        Ok("valid" | "evaluated" | "exported" | "solved" | "updated" | "classified") | Err(_) => {
            ExitCode::SUCCESS
        }
        _ => ExitCode::FAILURE,
    }
}
