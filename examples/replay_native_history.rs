//! Replay the same timeline as the default SolidCraft companion. Keep the
//! history and displacement evidence with the candidate. A replay alone
//! cannot qualify the host material, selection or analysis.
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::WideNurbsBody,
    section_patches::{
        columns::contact_record,
        solidcraft_columns::{Construction, GeometryReview},
    },
};
use std::{env, fs, path::PathBuf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let history = fs::read_to_string(args.next().ok_or("missing timeline export")?)?;
    let out = PathBuf::from(args.next().ok_or("missing new output directory")?);
    if args.next().is_some() || out.exists() {
        return Err("expected TIMELINE.json NEW_OUTPUT_DIRECTORY".into());
    }
    let input = parse(&history)?;
    let plan = Construction::plan(&input)?;
    let (mut construction, mut bound) = plan.description();
    let mut records = Vec::new();
    let joints = plan.sketch_joints()?;
    let review = plan.review_geometry()?;
    let evidence = review.contact_evidence(joints);
    if !evidence.items()?.is_empty() {
        records.push(("sketch-contacts.json", evidence.to_string()));
    }
    let mut rails = false;
    let (body, route, vertices) = match review {
        GeometryReview::Primary(placed, contacts) => {
            if !contacts.is_empty() {
                records.push(("placed.contacts.txt", contact_record(&contacts)));
            }
            (placed.body, placed.route.label(), placed.layer_contacts)
        }
        GeometryReview::Transition(trial) => {
            construction = "column_transition";
            bound = trial.profile_bound_mm.as_ref().map(ToString::to_string);
            if !trial.rails.is_empty() {
                rails = true;
                records.push(("rails.txt", format!("{:?}", trial.rails)));
            }
            records.push(("changes.tsv", trial.change_record()));
            records.push(("vertices.txt", format!("{:?}", trial.isolated)));
            (trial.body, "none", Some(trial.isolated))
        }
    };
    let encoded = body.to_json().to_string();
    let restored = WideNurbsBody::from_json(&parse(&encoded)?)?;
    if restored != body {
        return Err("body changed on restore".into());
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let step = body.export_step_wide()?;
    let regularity = match vertices.as_deref() {
        _ if rails => "simple_contact_rails",
        Some([]) => "strict",
        Some(_) => "isolated_simple_vertices",
        None => "constructor_specific",
    };
    fs::create_dir(&out)?;
    for (name, data) in records {
        fs::write(out.join(name), data)?;
    }
    fs::write(out.join("placed.body.json"), encoded)?;
    fs::write(out.join("placed.step"), step)?;
    fs::write(out.join("placed.timeline.json"), history)?;
    println!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
        body.parents.len(),
        body.interfaces.len(),
        body.boundary_regions.len(),
        construction,
        route,
        regularity,
        bound.as_deref().unwrap_or("-")
    );
    Ok(())
}
