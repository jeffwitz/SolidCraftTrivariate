#[allow(dead_code)]
#[path = "../tests/references/curved_rim_cases.rs"]
mod cases;
#[path = "../tests/references/multiblock_volume.rs"]
mod volume;
use solidcraft_trivariate::{json, interchange};
fn main() {
    let entity = cases::circle_entity("outer-circle", [7,-3], [5,5]);
    let recipe=json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"outer-op","outer":{{"id":"outline","nurbs_entities":[{entity}]}},"operations":[],"height_mm":8}}"#)).unwrap();
    let source=interchange::build(&recipe).unwrap();
    std::fs::write("build/outer-source.json",source.to_string()).unwrap();
    for block in source.field("blocks").unwrap().items().unwrap() {
        let weights:Vec<i64>=block.field("controls").unwrap().items().unwrap().iter().map(|p|p.items().unwrap()[3].number().unwrap()).collect();
        println!("{} weights {:?} degree {}",block.field("id").unwrap(),weights,block.field("degrees").unwrap());
    }
    for q in [24,32,64,128] { println!("order{q} volume{}",volume::integrate(&source,q).0); }
    println!("analytic {}",std::f64::consts::PI*25.0*8.0);
}
