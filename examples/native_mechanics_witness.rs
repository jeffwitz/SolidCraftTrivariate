//! Produce a reproducible native design and the derived Q2 mechanics geometry.
use num_rational::BigRational;
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    gismo_export::export_native_parent_representation,
    mechanical_job::native_q2_analysis_body,
    section_patches::{section_recipe_from_spans, NativeFeature, ThroughCut, ThroughCutRequest},
};
use std::fs;
use std::path::Path;

fn emit(
    dir: &Path,
    feature: &NativeFeature,
    native_parents: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    fs::create_dir_all(dir)?;
    let (definition, revision) = feature.revision();
    fs::write(dir.join("feature.json"), definition)?;
    fs::write(dir.join("revision.sha256"), revision)?;
    fs::write(dir.join("body.json"), feature.body().to_json().to_string())?;
    let analysis = if native_parents {
        feature.regular_analysis_parents()?
    } else {
        native_q2_analysis_body(&feature.to_json())?
    };
    let xml = export_native_parent_representation(&analysis)?;
    for (name, value) in [
        ("geometry-map", xml.geometry_map_json),
        ("boundary-map", xml.boundary_map_json),
        ("analysis-body", analysis.to_json()),
        ("export-audit", xml.export_audit_json),
    ] {
        fs::write(dir.join(format!("{name}.json")), value.to_string())?;
    }
    fs::write(dir.join("geometry.xml"), xml.geometry_xml)?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [output, stage] = args.as_slice() else {
        return Err("usage: native_mechanics_witness OUTPUT extrusion|cut|chamfer".into());
    };
    let pts = [[0., 0.], [12., 0.], [12., 16.], [0., 16.]];
    let spans = (0..4)
        .map(|i| {
            let a = pts[i];
            let b = pts[(i + 1) % 4];
            vec![[a[0], a[1], 1.], [b[0], b[1], 1.]]
        })
        .collect::<Vec<_>>();
    let recipe = section_recipe_from_spans(
        &spans,
        &["front", "right", "back", "left"].map(str::to_owned),
        5.,
        "mount",
    )?;
    let mut f = NativeFeature::new("mechanics-mount".into(), recipe)?;
    let rational = |n: i64| BigRational::from_integer(n.into());
    if stage == "cut" || stage == "chamfer" {
        f.through_cut(ThroughCutRequest {
            cut: ThroughCut {
                contour: "bore".into(),
                operation_id: "drill".into(),
                entity: "circle".into(),
                centre: [rational(6), rational(8)],
                radius: rational(2),
            },
            sketch_feature: "drill-sketch".into(),
            entities: vec!["circle".into()],
            upper: true,
        })?;
        if stage == "chamfer" {
            let m = RationalMeasure {
                numerator: 1,
                denominator: 4,
            };
            f.cap_edit(
                "bore",
                true,
                EdgeOperation::Chamfer {
                    setback_first_mm: m,
                    setback_second_mm: m,
                },
            )?;
        }
    } else if stage != "extrusion" {
        return Err("unknown witness stage".into());
    }
    emit(Path::new(output), &f, stage == "chamfer")
}
