//! Emit static UI data from the reviewed manifest. Listener fuel is fixed
//! and must not depend on parsing localized text at runtime.
use serde_json::Value;
use std::{env, fs, path::PathBuf};

fn text(v: &Value) -> &str {
    v.as_str().expect("manifest text")
}

fn array(v: &Value) -> &[Value] {
    v.as_array().expect("manifest array")
}

fn names(v: &Value) -> Vec<&str> {
    array(v).iter().map(text).collect()
}

fn fields(panel: &Value) -> Vec<(&str, &str)> {
    array(&panel["layout"]["nodes"][0]["widget"]["form"]["fields"])
        .iter()
        .map(|field| (text(&field["key"]), text(&field["label"])))
        .collect::<Vec<_>>()
}

fn main() {
    println!("cargo:rerun-if-changed=plugin.json");
    let manifest: Value = serde_json::from_str(include_str!("plugin.json")).unwrap();
    let ui = &manifest["runtime"]["ui"];
    let panel = &ui["panels"][0];
    let history = &ui["panels"][1];
    let volumes = &ui["panels"][2];
    let nodes = &history["layout"]["nodes"];
    let ws = &ui["workspaces"][0];
    let mut ribbon = String::new();
    for tab in array(&ws["ribbon"]) {
        ribbon.push_str(&format!("({:?}, &[", text(&tab["name"])));
        for group in array(&tab["groups"]) {
            ribbon.push_str(&format!(
                "({:?}, &{:?}),",
                text(&group["name"]),
                names(&group["entries"])
            ));
        }
        ribbon.push_str("]),");
    }
    let source = format!(
        "const PANEL:&str={:?}; const ID:&str={:?}; const NAME:&str={:?}; const ICON:&str={:?};
         const FIELDS:&[(&str,&str)]=&{:?}; const BUILTINS:&[&str]=&{:?};
         const VOLUME_PANEL:&str={:?}; const VOLUME_FIELDS:&[(&str,&str)]=&{:?};
         const TABS:&[(&str,&[(&str,&[&str])])]=&[{ribbon}];",
        text(&panel["title"]),
        text(&ws["id"]),
        text(&ws["name"]),
        text(&ws["icon"]),
        fields(panel),
        names(&ws["builtin_panels"]),
        text(&volumes["title"]),
        fields(volumes)
    );
    let source = format!(
        "{source}
        const HISTORY:&str={:?}; const BUTTONS:&[(&str, &str)]=&{:?};
        const COLUMNS:&[(&str, &str)]=&{:?};",
        text(&history["title"]),
        array(&nodes[1]["widget"]["toolbar"])
            .iter()
            .map(|b| (text(&b["entry"]), text(&b["label"])))
            .collect::<Vec<_>>(),
        array(&nodes[2]["widget"]["table"]["columns"])
            .iter()
            .map(|c| (text(&c["key"]), text(&c["label"])))
            .collect::<Vec<_>>()
    );
    let path = PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("workspace.rs");
    fs::write(path, source).unwrap();
}
