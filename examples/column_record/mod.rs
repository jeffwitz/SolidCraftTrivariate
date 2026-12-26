use solidcraft_trivariate::section_patches::columns::Contact;
pub fn text(contacts: Vec<Contact>) -> String {
    let mut placements = String::new();
    for c in contacts {
        let [[x, y], [u, v]] = c.original_line;
        let [a, b] = c.original_parameter;
        let [px, py] = c.position;
        placements.push_str(&format!("contact {:?} {:?} line {x} {y} {u} {v} root {a} {b} point {px} {py} arc_t {} bound_mm2 {} local_mm2 {} split_plane {}\n",c.line,c.arc,c.arc_parameter,c.bound_mm2,c.local_mm2,c.split_plane));
    }
    placements
}
