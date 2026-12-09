//! Write the two-parent partial-interface witness to a directory for the
//! optional pinned G+Smo reader and explicit-interface preflight.

use std::{env, fs, path::PathBuf};

use solidcraft_trivariate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    gismo_conforming_export::export_conforming_geometry_view,
    incidence::Orientation,
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn ratio(numerator: i128, denominator: i128) -> Ratio {
    Ratio::new(numerator, denominator).expect("valid witness rational")
}

fn box_parent(id: &str, x0: i64, x1: i64, y1: i64) -> NurbsVolume {
    let controls = (0..=1)
        .flat_map(|u| {
            (0..=1).flat_map(move |v| (0..=1).map(move |w| [x0 + (x1 - x0) * u, y1 * v, w, 1]))
        })
        .collect();
    NurbsVolume::from_bezier(&BracketBlock {
        id: id.into(),
        degrees: [1; 3],
        controls,
    })
    .expect("valid linear parent")
}

fn swapped_reversed_neighbor() -> NurbsVolume {
    let controls = (0..=1)
        .flat_map(|u| (0..=1).flat_map(move |v| (0..=1).map(move |w| [1 + u, w, 1 - v, 1])))
        .collect();
    NurbsVolume::from_bezier(&BracketBlock {
        id: "small-parent".into(),
        degrees: [1; 3],
        controls,
    })
    .expect("valid swapped/reversed neighbor")
}

fn face(
    parent: &NurbsVolume,
    axis: usize,
    upper: bool,
    domain: [[Ratio; 2]; 2],
) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region: BoundaryRegion {
            parent_id: parent.id.clone(),
            axis,
            upper,
            domain,
        },
        feature: format!("{}-{}-{upper}", parent.id, axis),
        lineage: Json::Null,
        metadata: object([]),
    }
}

fn partial_two_parent_body(swap_reversed: bool) -> NurbsBody {
    let large = box_parent("large-parent", 0, 1, 2);
    let small = if swap_reversed {
        swapped_reversed_neighbor()
    } else {
        box_parent("small-parent", 1, 2, 1)
    };
    let full = |parent: &NurbsVolume, axis, upper| {
        BoundaryRegion::whole(parent, axis, upper).expect("valid full side")
    };
    let interface = VolumeInterface {
        first: BoundaryRegion {
            parent_id: large.id.clone(),
            axis: 0,
            upper: true,
            domain: [[ratio(0, 1), ratio(1, 2)], [ratio(0, 1), ratio(1, 1)]],
        },
        second: full(&small, 0, false),
        orientation: if swap_reversed {
            Orientation {
                swap: true,
                flip_first: false,
                flip_second: true,
            }
        } else {
            Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            }
        },
    };

    let mut boundary_regions = Vec::new();
    for (parent, is_large) in [(&large, true), (&small, false)] {
        for axis in 0..3 {
            for upper in [false, true] {
                if parent.id == small.id && axis == 0 && !upper {
                    continue;
                }
                if is_large && axis == 0 && upper {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        [[ratio(1, 2), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
                    ));
                } else {
                    boundary_regions.push(face(
                        parent,
                        axis,
                        upper,
                        full(parent, axis, upper).domain,
                    ));
                }
            }
        }
    }

    NurbsBody {
        parents: vec![large, small],
        interfaces: vec![interface],
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn run() -> Result<(), String> {
    let output_dir = env::args_os().nth(1).map(PathBuf::from).ok_or_else(|| {
        "usage: cargo run --example gismo_conforming_witness -- OUTPUT_DIR [identity|swap-reversed]"
            .to_owned()
    })?;
    let swap_reversed = match env::args().nth(2).as_deref().unwrap_or("identity") {
        "identity" => false,
        "swap-reversed" => true,
        other => return Err(format!("unsupported witness orientation: {other}")),
    };
    let body = partial_two_parent_body(swap_reversed);
    let representation = export_conforming_geometry_view(&body)?;
    let cells = representation
        .geometry_map_json
        .field("parents")
        .map_err(str::to_owned)?
        .items()
        .map_err(str::to_owned)?;
    let _target = cells
        .iter()
        .find(|cell| {
            cell.field("native_parent_id")
                .and_then(Json::text)
                .is_ok_and(|parent| parent == "large-parent")
                && cell
                    .field("source_parameter_domain")
                    .map(Json::to_string)
                    .is_ok_and(|domain| domain == "[[[0,1],[1,1]],[[0,1],[1,2]],[[0,1],[1,1]]]")
        })
        .ok_or_else(|| "lower large-parent temporary cell missing from map".to_owned())?;

    fs::create_dir_all(&output_dir).map_err(|error| error.to_string())?;
    fs::write(
        output_dir.join("native-body.json"),
        body.to_json().to_string(),
    )
    .map_err(|error| error.to_string())?;
    fs::write(output_dir.join("geometry.xml"), representation.geometry_xml)
        .map_err(|error| error.to_string())?;
    fs::write(
        output_dir.join("geometry-map.json"),
        representation.geometry_map_json.to_string(),
    )
    .map_err(|error| error.to_string())?;
    fs::write(
        output_dir.join("boundary-map.json"),
        representation.boundary_map_json.to_string(),
    )
    .map_err(|error| error.to_string())?;
    fs::write(
        output_dir.join("export-audit.json"),
        representation.export_audit_json.to_string(),
    )
    .map_err(|error| error.to_string())?;
    println!("wrote conforming-view witness to {}", output_dir.display());
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("gismo_conforming_witness status=fail reason={error}");
        std::process::exit(1);
    }
}
