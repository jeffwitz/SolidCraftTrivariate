//! Offline diagnostic. Store a complete body and STEP only on success.
#[path = "../tests/references/stations/mod.rs"]
mod reference;
use solidcraft_trivariate::{
    json::parse,
    section_patches::columns::{aligned_layered_section, bounded_layered_section, layered_section},
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let input = std::fs::read_to_string(args.next().ok_or("missing recipe")?)?;
    let stem = args.next().ok_or("missing output stem")?;
    let recipe = parse(&input)?;
    let (answer, cert) = match args.next().as_deref() {
        None => (layered_section(&recipe)?, None),
        Some("--aligned") => (aligned_layered_section(&recipe)?, None),
        Some("--bounded") => bounded_layered_section(&recipe)?,
        _ => return Err("unknown mode".into()),
    };
    let volume = reference::oracle::checked_moments(&answer.body, true, |_| true)?[0];
    println!("{volume}");
    if let Some(c) = cert {
        println!(
            "bounded translation {:?} {} {} events {} bound_mm2 {}",
            c.operation_id, c.shift[0], c.shift[1], c.events, c.bound_mm2
        );
    }
    let step = answer.body.export_step_split_edges()?;
    std::fs::write(format!("{stem}.step"), step)?;
    std::fs::write(
        format!("{stem}.body.json"),
        answer.body.to_json().to_string(),
    )?;
    println!(
        "{} parents, {} shared regions",
        answer.body.parents.len(),
        answer.shared_regions
    );
    for r in answer.reports {
        println!(
            "level {:?}, {} to {} spans, angle {}, volume {}",
            r.level, r.before, r.after, r.angle_ceiling, r.volume_ceiling
        );
    }
    Ok(())
}
