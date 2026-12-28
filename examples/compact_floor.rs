//! Offline candidate from a validated column body. Never replace the source.
use solidcraft_trivariate::{
    constraint_system::Ratio, json::parse, nurbs_body::WideNurbsBody,
    section_patches::floor_round::round_floor,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let (source, body, stem) = match args.as_slice() {
        [input, stem] => {
            use solidcraft_trivariate::section_patches::{
                columns::placed_cells_wide, floor_history::FloorRound,
            };
            let doc = parse(&std::fs::read_to_string(input)?)?;
            let (prefix, edits) = FloorRound::split(&doc)?.ok_or("no terminal finishes")?;
            let source = placed_cells_wide(&prefix, None)?.0.body;
            let body = edits.apply(&source)?;
            (source, body, stem)
        }
        [mode,input,floor,operation,x,y,z,r,gx,gy,gz,stem] if mode=="--varying" || mode=="--eased" || mode=="--bounded-eased"=>{
            use solidcraft_trivariate::section_patches::floor_round::{round_floor_eased_bounded,round_floor_eased,round_floor_varying,FloorRadius};
            let source = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(input)?)?)?;
            let value=|s:&str|->Result<Ratio,Box<dyn std::error::Error>>{
                let (n,d)=s.split_once('/').unwrap_or((s,"1"));
                Ok(Ratio::new(n.parse()?,d.parse()?)?)
            };
            let field=FloorRadius{ origin:[value(x)?,value(y)?,value(z)?],radius:value(r)?,gradient:[value(gx)?,value(gy)?,value(gz)?]};
            let build=if mode=="--bounded-eased"{round_floor_eased_bounded}else if mode=="--eased"{round_floor_eased}else{round_floor_varying};
            let body=build(&source,floor,operation,field)?;
            (source,body,stem)
        }
        [input, floor, operation, num, den, stem] => {
            let source = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(input)?)?)?;
            let body = round_floor(
                &source,
                floor,
                operation,
                Ratio::new(num.parse()?, den.parse()?)?,
            )?;
            (source, body, stem)
        }
        _ => return Err(
            "expected timeline.json stem or body.json floor operation numerator denominator stem or (--varying | --eased | --bounded-eased) body.json floor operation x y z radius gx gy gz stem"
                .into(),
        ),
    };
    let doc = body.to_json();
    let read = WideNurbsBody::from_json(&parse(&doc.to_string())?)?;
    let audit = read.validate_structure()?;
    read.validate_interface_orientation()?;
    assert_eq!(doc, read.to_json());
    println!(
        "simple vertices {:?}",
        solidcraft_trivariate::section_patches::certify_vertex_spans(&read)?
    );
    let step = read.export_step_wide()?;
    let unchanged = source
        .parents
        .iter()
        .zip(&read.parents)
        .filter(|(a, b)| a == b)
        .count();
    println!(
        "parents {} unchanged {unchanged} spans {} interfaces {} comparison_cells {}",
        audit.parents,
        audit.spans,
        read.interfaces.len(),
        audit.compared_interface_cells
    );
    std::fs::write(format!("{stem}.body.json"), doc.to_string())?;
    std::fs::write(format!("{stem}.step"), step)?;
    Ok(())
}
