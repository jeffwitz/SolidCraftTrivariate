//! Offline check for a derived atlas with unchanged integration domains.
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn read(path: &str) -> Result<NurbsBody, &'static str> {
    let v = parse(&std::fs::read_to_string(path).expect("read atlas")).expect("parse atlas");
    let b = NurbsBody::from_json(v.field("body").expect("missing body"))?;
    println!("{:?}", b.validate_structure()?);
    b.validate_interface_orientation()?;
    Ok(b)
}
fn main() {
    let paths = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(paths.len(), 2);
    let before = read(&paths[0])
        .and_then(|b| b.certified_spans(200_000))
        .expect("invalid source");
    let after = match read(&paths[1]).and_then(|b| b.certified_spans(200_000)) {
        Ok(spans) => spans,
        Err(reason) => {
            eprintln!("{reason}");
            std::process::exit(2);
        }
    };
    if before.len() != after.len()
        || before.iter().zip(&after).any(|(a, b)| {
            a.source.parent_id != b.source.parent_id
                || a.source.domain != b.source.domain
                || a.bounds != b.bounds
                || a.class != b.class
        })
    {
        eprintln!("changed integration domains or map classes");
        std::process::exit(2);
    }
    println!(
        "{} certified cells with unchanged domains and classes",
        after.len()
    );
}
