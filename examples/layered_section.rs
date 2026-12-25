//! Offline diagnostic. Store a complete body and STEP only on success.
#[path = "../tests/references/stations/mod.rs"]
mod reference;
use solidcraft_trivariate::{
    json::parse,
    section_patches::columns::{
        aligned_layered_section, bounded_columns, layered_section, material_cells,
        normalize_clocks, placed_cells_with_cap,
    },
    section_patches::solidcraft_columns::{decimal_recipe, timeline_recipe},
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let input = std::fs::read_to_string(args.next().ok_or("missing recipe")?)?;
    let stem = args.next().ok_or("missing output stem")?;
    let recipe = parse(&input)?;
    let mode = args.next();
    let cap = match args.next().as_deref() {
        None => None,
        Some("--cap-mm") if mode.as_deref() == Some("--placed") => {
            Some(parse(&args.next().ok_or("missing contact limit")?)?)
        }
        _ => return Err("unexpected option".into()),
    };
    if args.next().is_some() {
        return Err("only one mode is supported".into());
    }
    let cells = matches!(
        mode.as_deref(),
        Some("--cells" | "--cells-relative" | "--placed")
    );
    let recipe = if cells {
        recipe
    } else if recipe.field("family").is_ok() {
        decimal_recipe(&recipe)?
    } else {
        timeline_recipe(&recipe)?
    };
    if mode.as_deref() == Some("--translate") {
        std::fs::write(format!("{stem}.recipe.json"), recipe.to_string())?;
        return Ok(());
    }
    let mut normalized = None;
    let mut placements = String::new();
    let (answer, cert) = match mode.as_deref() {
        Some("--placed") => {
            let (answer, contacts) = placed_cells_with_cap(&recipe, cap.as_ref())?;
            for c in contacts {
                let [[x, y], [u, v]] = c.original_line;
                let [a, b] = c.original_parameter;
                let [px, py] = c.position;
                placements.push_str(&format!("contact {:?} {:?} line {x} {y} {u} {v} root {a} {b} point {px} {py} arc_t {} bound_mm2 {} local_mm2 {} split_plane {}\n",c.line,c.arc,c.arc_parameter,c.bound_mm2,c.local_mm2,c.split_plane));
            }
            (answer, vec![])
        }
        Some("--cells") => material_cells(&recipe, false)?,
        Some("--cells-relative") => material_cells(&recipe, true)?,
        Some("--aligned-clocks") => {
            let (copy, changes) = normalize_clocks(&recipe)?;
            let result = aligned_layered_section(&copy)?;
            normalized = Some((copy, changes));
            (result, vec![])
        }
        None => (layered_section(&recipe)?, vec![]),
        Some("--aligned") => (aligned_layered_section(&recipe)?, vec![]),
        Some("--bounded") => bounded_columns(&recipe)?,
        _ => return Err("unknown mode".into()),
    };
    let volume = reference::oracle::checked_moments(&answer.body, true, |_| true)?[0];
    println!("{volume}");
    for c in cert {
        println!(
            "bounded translation {:?} {} {} events {} bound_mm2 {}",
            c.operation_id, c.shift[0], c.shift[1], c.events, c.bound_mm2
        );
    }
    let encoded = answer.body.to_json().to_string();
    if mode.as_deref() == Some("--placed") {
        let restored = solidcraft_trivariate::nurbs_body::NurbsBody::from_json(&parse(&encoded)?)?;
        if restored != answer.body {
            return Err("body changed on restore".into());
        }
    }
    let step = answer.body.export_step_split_edges()?;
    if mode.as_deref() == Some("--placed") {
        let clock = if answer.reflected_clock {
            "reflected"
        } else {
            "direct"
        };
        println!("generated quadrant clock {clock}");
        std::fs::write(format!("{stem}.clock.txt"), clock)?;
        print!("{placements}");
        std::fs::write(format!("{stem}.contacts.txt"), placements)?;
    }
    if !cells {
        std::fs::write(format!("{stem}.recipe.json"), recipe.to_string())?;
    }
    if let Some((copy, changes)) = normalized {
        std::fs::write(format!("{stem}.normalized.json"), copy.to_string())?;
        let mut record = String::new();
        for c in changes {
            let line = format!(
                "clock {:?} {:?} span {} interval {} {} lambda {}\n",
                c.operation_id, c.entity_id, c.span_index, c.interval[0], c.interval[1], c.lambda
            );
            print!("{line}");
            record.push_str(&line);
        }
        std::fs::write(format!("{stem}.clocks.txt"), record)?;
    }
    std::fs::write(format!("{stem}.step"), step)?;
    std::fs::write(format!("{stem}.body.json"), encoded)?;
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
