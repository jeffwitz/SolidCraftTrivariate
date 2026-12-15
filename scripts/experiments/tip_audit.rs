//! Offline check for a derived atlas with unchanged integration domains.
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn read(path: &str) -> NurbsBody {
    let v = parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let b = NurbsBody::from_json(v.field("body").unwrap()).unwrap();
    println!("{:?}", b.validate_structure().unwrap());
    b.validate_interface_orientation().unwrap();
    b
}
fn main() {
    let paths = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(paths.len(), 2);
    let before = read(&paths[0]).certified_spans(200_000).unwrap();
    let after = read(&paths[1]).certified_spans(200_000).unwrap();
    assert_eq!(before.len(), after.len());
    for (a, b) in before.iter().zip(&after) {
        assert_eq!(a.source.parent_id, b.source.parent_id);
        assert_eq!(a.source.domain, b.source.domain);
        assert_eq!(a.bounds, b.bounds);
        assert_eq!(a.class, b.class);
    }
    println!(
        "{} certified cells with unchanged domains and classes",
        after.len()
    );
}
