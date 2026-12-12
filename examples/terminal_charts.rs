use solidcraft_trivariate::{exact, tolerance};
#[allow(dead_code)]
#[path = "../src/section_patches/jacobian3.rs"]
mod jacobian3;
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn main() {
    for p in std::env::args().skip(1) {
        let j = parse(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let b = NurbsBody::from_json(&j).unwrap();
        eprintln!("{p}: {:?}", b.validate_structure().unwrap());
        b.validate_interface_orientation().unwrap();
        for v in &b.parents {
            assert_eq!(v.shape, v.degrees.map(|x| x + 1));
            let n = v.shape[1];
            let collapsed = (1..n).all(|j| v.controls[n * 2 + 1] == v.controls[(n + j) * 2 + 1]);
            let rails = if collapsed {
                vec![[Some(true), None, Some(true)]]
            } else {
                vec![]
            };
            assert_eq!(
                jacobian3::verdict(v.degrees, &v.controls, &rails),
                jacobian3::Verdict::Certified,
                "{}",
                v.id
            );
        }
        std::fs::write(format!("{p}.step"), b.export_step_split_edges().unwrap()).unwrap();
    }
}
