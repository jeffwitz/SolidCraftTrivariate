//! Native single-edge probe. Inputs must be a matched native revision and
//! SolidCraft body_topology snapshot. Never writes to either input.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::{parse, Json},
    section_patches::{CornerTarget, NativeFeature, PickResolver},
};
use std::collections::BTreeMap;
fn trial(
    base: &NativeFeature,
    p: &PickResolver,
    faces: [usize; 2],
    ends: [[f64; 3]; 2],
    op: EdgeOperation,
) -> Result<&'static str, &'static str> {
    if p.transverse_opening(base, faces).is_some() {
        return Err("transverse_opening_requires_whole_contour");
    }
    if p.is_planar_partition_seam(base.body(), faces) {
        return Err("planar_seam");
    }
    let mut f = base.clone();
    let status = if let Some(key) = p.passage_pick(base.body(), faces, ends)? {
        f.passage_round(key, op)?;
        "passage"
    } else if let Ok(pick) = p.resolve(faces) {
        let CornerTarget::Corner {
            contour,
            first,
            second,
        } = pick.target
        else {
            return Err("existing_corner");
        };
        f.stock_junction(&contour, vec![first, second], None, op)?;
        "corner"
    } else {
        let pick = p.resolve_cap(faces)?;
        let ids = if p.contour_entities(&pick.contour).len() > 1 {
            vec![pick.entity]
        } else {
            vec![]
        };
        f.continue_cap(&pick.contour, pick.upper, op, ids)?;
        "cap"
    };
    f.body().validate_structure()?;
    f.body().validate_interface_orientation()?;
    if f.body() == base.body() {
        return Err("unchanged");
    }
    f.body()
        .export_step_split_edges()
        .map_err(|_| "presentation_failed")?;
    Ok(status)
}
fn input(i: usize) -> Json {
    parse(&std::fs::read_to_string(std::env::args().nth(i).unwrap()).unwrap()).unwrap()
}
fn main() {
    let f = NativeFeature::from_json(&input(1)).unwrap();
    let p = f.pick_resolver().unwrap();
    let t = input(2);
    assert_eq!(
        t.field("faces").unwrap().items().unwrap().len(),
        f.body().split_edge_face_regions().unwrap().len()
    );
    let m = RationalMeasure {
        numerator: std::env::args().nth(3).unwrap().parse().unwrap(),
        denominator: std::env::args().nth(4).unwrap().parse().unwrap(),
    };
    let mut cache = BTreeMap::new();
    println!("edge,face_a,face_b,length_mm,fillet,chamfer");
    for e in t.field("edges").unwrap().items().unwrap() {
        let id = e.field("index").unwrap().number::<usize>().unwrap();
        let faces: [usize; 2] = e
            .field("name")
            .unwrap()
            .text()
            .unwrap()
            .split('|')
            .map(|s| s.rsplit(':').next().unwrap().parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let ends = ["start", "end"].map(|k| {
            std::array::from_fn(|i| e.field(k).unwrap().items().unwrap()[i].number().unwrap())
        });
        let answers = [
            EdgeOperation::Fillet { radius_mm: m },
            EdgeOperation::Chamfer {
                setback_first_mm: m,
                setback_second_mm: m,
            },
        ]
        .into_iter()
        .enumerate()
        .map(|(i, op)| {
            let key = if let Ok(c) = p.resolve_cap(faces) {
                format!("{i}:{}:{}:{}", c.contour, c.upper, c.entity)
            } else {
                format!("{i}:{id}")
            };
            cache
                .entry(key)
                .or_insert_with(|| match trial(&f, &p, faces, ends, op) {
                    Ok(k) => format!("ok-{k}"),
                    Err(e) => e.to_string(),
                })
                .clone()
        })
        .collect::<Vec<_>>();
        println!(
            "{id},{},{},{},{},{}",
            faces[0],
            faces[1],
            e.field("length").unwrap().number::<f64>().unwrap(),
            answers[0],
            answers[1]
        );
    }
}
