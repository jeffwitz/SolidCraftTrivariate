use solidcraft_trivariate::section_patches::columns::{contact_record, Contact};

pub fn text(contacts: Vec<Contact>) -> String {
    contact_record(&contacts)
}
