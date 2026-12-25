//! Offline diagnostic. Store a complete body and STEP only on success.
#[path = "../tests/references/stations/mod.rs"]
mod reference;
use solidcraft_trivariate::{json::parse, section_patches::columns::layered_section};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let input = std::fs::read_to_string(args.next().ok_or("missing recipe")?)?;
    let stem = args.next().ok_or("missing output stem")?;
    let answer = layered_section(&parse(&input)?)?;
    let volume = reference::oracle::checked_moments(&answer.body, true, |_| true)?[0];
    println!("{volume}");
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
