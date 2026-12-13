//! Keep host callbacks independent of the size of the command schemas.
use std::{env, fs, path::PathBuf};

fn main() {
    println!("cargo:rerun-if-changed=plugin.json");
    let manifest: serde_json::Value = serde_json::from_str(include_str!("plugin.json")).unwrap();
    let ui = &manifest["runtime"]["ui"];
    assert!(ui.is_object());
    let path = PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("workspace.json");
    fs::write(path, ui.to_string()).unwrap();
}
