#[allow(dead_code)]
#[path = "../tests/references/curved_rim_cases.rs"]
mod cases;
use solidcraft_trivariate::{json, interchange};
fn main() {
    let entity = cases::ph_loop_entity("ph-curve", [20, 12], 2);
    let recipe = json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"ph-stock","outer":{{"id":"outline","vertices":[[0,0],[40,0],[40,40],[0,40]],"entity_ids":["a","b","c","d"]}},"operations":[{{"id":"ph-bore","operation_id":"ph-cut","operation":"remove","z_interval_mm":[0,12],"nurbs_entities":[{entity}]}}],"height_mm":12}}"#)).unwrap();
    let source = interchange::build(&recipe).unwrap();
    std::fs::write("build/ph-source.json", source.to_string()).unwrap();
    for block in source.field("blocks").unwrap().items().unwrap() {
        if block.field("degrees").unwrap().items().unwrap()[0].number::<usize>().unwrap() > 1 {
            let maximum = block.field("controls").unwrap().items().unwrap().iter()
                .flat_map(|point| point.items().unwrap().iter()).map(|value| value.number::<i64>().unwrap().unsigned_abs()).max().unwrap();
            println!("{} {} max={maximum}", block.field("id").unwrap(), block.field("degrees").unwrap());
        }
    }
}
