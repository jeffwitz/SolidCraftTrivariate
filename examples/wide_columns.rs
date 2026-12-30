//! Offline checked construction, exact native restoration and split-edge STEP.
mod column_record;
use solidcraft_trivariate::{
    json::parse, nurbs_body::WideNurbsBody, section_patches::columns::placed_cells_wide,
    section_patches::solidcraft_columns::ColumnFrame,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let recipe = parse(&std::fs::read_to_string(
        args.next().ok_or("missing history")?,
    )?)?;
    let stem = args.next().ok_or("missing output stem")?;
    let (frame, recipe) = match args.next().as_deref() {
        Some("--placed") => (ColumnFrame::default(), recipe),
        Some("--oriented") => ColumnFrame::align(&recipe)?,
        _ => return Err("expected --placed or --oriented".into()),
    };
    let cap = match args.next().as_deref() {
        None => None,
        Some("--cap-mm") => Some(parse(&args.next().ok_or("missing limit")?)?),
        _ => return Err("unexpected option".into()),
    };
    if args.next().is_some() {
        return Err("unexpected argument".into());
    }
    let (mut answer, contacts) = placed_cells_wide(&recipe, cap.as_ref())?;
    frame.restore(&mut answer.body);
    let encoded = answer.body.to_json().to_string();
    let restored = WideNurbsBody::from_json(&parse(&encoded)?)?;
    restored.validate_interface_orientation()?;
    if restored != answer.body {
        return Err("body changed on restore".into());
    }
    let step = restored.export_step_wide()?;
    let clock = if answer.reflected_clock {
        "reflected"
    } else {
        "direct"
    };
    let record = column_record::text(contacts);
    std::fs::write(format!("{stem}.clock.txt"), clock)?;
    std::fs::write(format!("{stem}.contacts.txt"), &record)?;
    std::fs::write(format!("{stem}.step"), step)?;
    std::fs::write(format!("{stem}.body.json"), encoded)?;
    println!("generated quadrant clock {clock}");
    if let Some(bound) = answer.profile_bound_mm {
        println!("input profile bound {bound} mm");
    }
    print!("{record}");
    println!(
        "{} parents, {} shared regions",
        restored.parents.len(),
        answer.shared_regions
    );
    Ok(())
}
