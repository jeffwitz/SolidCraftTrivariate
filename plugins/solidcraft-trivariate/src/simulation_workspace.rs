//! SolidCraft draws the declared workspace and opens its standard command forms.
use super::{Plugin, PluginError};
use crate::craft::plugin::ui::{
    ButtonSpec, Column, Declarations, DesignKind, DockZone, Field, FieldKind, FormSpec, Layout,
    Node, PanelSpec, RibbonGroup, RibbonTab, SelectionMode, TableSpec, UiEvent, Widget,
    WorkspaceSpec,
};

include!(concat!(env!("OUT_DIR"), "/workspace.rs"));

fn strings(items: &[&str]) -> Vec<String> {
    items.iter().map(|s| s.to_string()).collect()
}

fn history() -> PanelSpec {
    let buttons = BUTTONS
        .iter()
        .map(|&(entry, label)| ButtonSpec {
            entry: entry.into(),
            label: label.into(),
            icon: None,
        })
        .collect();
    let columns = COLUMNS
        .iter()
        .map(|&(key, label)| Column {
            key: key.into(),
            label: label.into(),
            unit: None,
        })
        .collect();
    let table = TableSpec {
        bind: "/operations".into(),
        row_id: "id".into(),
        columns,
        select: SelectionMode::Single,
        on_select: None,
        on_edit: Some("tree-open".into()),
    };
    PanelSpec {
        id: "historique".into(),
        title: HISTORY.into(),
        zones: vec![DockZone::Left],
        layout: Layout {
            root: 0,
            nodes: vec![
                Node {
                    widget: Widget::Group(vec![1, 2]),
                },
                Node {
                    widget: Widget::Toolbar(buttons),
                },
                Node {
                    widget: Widget::Table(table),
                },
            ],
        },
    }
}

pub(crate) fn english() -> bool {
    HISTORY == "History"
}

fn text_panel(id: &str, title: &str, fields: &[(&str, &str)]) -> PanelSpec {
    PanelSpec {
        id: id.into(),
        title: title.into(),
        zones: vec![DockZone::Right],
        layout: Layout {
            root: 0,
            nodes: vec![Node {
                widget: Widget::Form(FormSpec {
                    bind: format!("/{id}"),
                    fields: fields
                        .iter()
                        .map(|&(key, label)| Field {
                            key: key.into(),
                            label: label.into(),
                            kind: FieldKind::Text,
                            choices: vec![],
                            on_change: None,
                        })
                        .collect(),
                }),
            }],
        },
    }
}

impl crate::exports::craft::plugin::ui_provider::Guest for Plugin {
    fn describe() -> Declarations {
        Declarations {
            ui_version: 1,
            panels: vec![
                text_panel("etude", PANEL, FIELDS),
                history(),
                text_panel("volumes", VOLUME_PANEL, VOLUME_FIELDS),
            ],
            workspaces: vec![WorkspaceSpec {
                id: ID.into(),
                name: NAME.into(),
                icon: ICON.into(),
                applies_to: vec![DesignKind::Part],
                ribbon: TABS
                    .iter()
                    .map(|&(name, groups)| RibbonTab {
                        name: name.into(),
                        groups: groups
                            .iter()
                            .map(|&(name, entries)| RibbonGroup {
                                name: name.into(),
                                entries: strings(entries),
                            })
                            .collect(),
                    })
                    .collect(),
                panels: vec![(DockZone::Right, vec!["etude".into()])],
                builtin_panels: strings(BUILTINS),
                on_enter: None,
                on_exit: None,
            }],
        }
    }
    fn on_event(_: UiEvent) -> Result<(), PluginError> {
        Ok(())
    }
    fn on_enter(_: String) -> Result<(), PluginError> {
        Ok(())
    }
    fn on_exit(_: String) -> Result<(), PluginError> {
        Ok(())
    }
}

fn row(panel: &str, key: &str, value: String) -> crate::craft::plugin::types::Datum {
    use crate::craft::plugin::types::{Datum, Value};
    Datum {
        path: format!("/{panel}/{key}"),
        value: Value::Text(value),
    }
}

/// A host change invalidates both the volume preview and the older
/// calculation. A listener may clear data but must never launch a build.
pub(crate) fn clear_study() -> Result<(), PluginError> {
    for (panel, fields) in [("volumes", VOLUME_FIELDS), ("etude", FIELDS)] {
        let empty: Vec<_> = fields
            .iter()
            .map(|(k, _)| row(panel, k, String::new()))
            .collect();
        crate::craft::plugin::ui::set_data(panel, &empty)?;
    }
    Ok(())
}

pub(crate) fn update_study<const N: usize>(
    entries: [(&str, String); N],
) -> Result<(), PluginError> {
    show("etude", "volumes", entries)
}

fn show<const N: usize>(
    id: &str,
    inactive: &str,
    entries: [(&str, String); N],
) -> Result<(), PluginError> {
    use crate::craft::plugin::ui;
    let data = entries.map(|(key, value)| row(id, key, value));
    ui::set_data(id, &data)?;
    ui::show_panel(inactive, false)?;
    ui::show_panel(id, true)
}

/// The host's completion toast does not convey whether the candidate exists.
/// Keep the companion summary separate from any elastic study.
pub(crate) fn show_geometry(result: &serde_json::Value) -> Result<(), PluginError> {
    show("volumes", "etude", geometry_summary(result))
}

fn geometry_summary(result: &serde_json::Value) -> [(&'static str, String); 6] {
    let en = english();
    let label = |fr: &'static str, english: &'static str| if en { english } else { fr };
    let (volumes, source, map, files, check) = if let Some(count) = result["parents"].as_u64() {
        let source = match result["finish_route"].as_str() {
            Some("edge_layers") => label("Copie de calcul", "Analysis copy"),
            Some("compact") => label("Natif compact", "Compact native"),
            _ => label("Natif", "Native"),
        };
        let map = match result["map_regularity"].as_str() {
            Some("strict") => label("Régulier", "Regular"),
            Some("simple_contact_rails") => label(
                "Ligne tangente · contrainte indéfinie",
                "Tangent rail · undefined stress",
            ),
            Some("isolated_simple_vertices") => label("Sommets singuliers", "Singular vertices"),
            _ => label("Selon le constructeur", "Per constructor"),
        };
        (
            count.to_string(),
            source,
            map,
            if result["compression"] == "gzip" {
                "STEP + JSON (.gz)"
            } else {
                "STEP + JSON"
            },
            label("À faire dans FieldCraft", "Check in FieldCraft"),
        )
    } else {
        (
            label("Aucun", "None").to_owned(),
            label("Hôte seul", "Host only"),
            label("Indisponible", "Unavailable"),
            label("Historique seul", "History only"),
            match result["reason"].as_str() {
                Some(s) if s.starts_with("unsupported") => {
                    label("Opération non gérée", "Unsupported operation")
                }
                Some(s) if s.starts_with("edge layers:") => {
                    label("Raccord non validé", "Unverified finish")
                }
                Some(s) => s,
                None => label("Pas de candidat", "No candidate"),
            },
        )
    };
    // This concerns the source profile alone. Never present it as a
    // tolerance on the displacement of two almost tangent profiles.
    let bound = match (
        result["parents"].as_u64(),
        result["profile_bound_mm"].as_str(),
    ) {
        (None, _) => "—".to_owned(),
        (Some(_), Some(b)) => format!("≤ {b} mm"),
        (Some(_), None) => label("Non déclarée", "None declared").to_owned(),
    };
    let (source, files) = if result["construction"] == "column_transition" {
        let n = result["displaced_contacts"].as_u64().unwrap_or_default();
        let topic = label(
            "Transition expérimentale · points déplacés",
            "Experimental transition · moved points",
        );
        let archive = if result["compression"] == "gzip" {
            " (.gz)"
        } else {
            ""
        };
        let radius = result["sketch_contacts"]
            .as_array()
            .is_some_and(|records| records.iter().any(|r| r["radius_bound_mm"].is_string()));
        let detail = if radius {
            // The kernel admits this only with stationary profile endpoints.
            label(
                "Transition expérimentale · rayon ajusté",
                "Experimental transition · adjusted radius",
            )
            .to_owned()
        } else {
            format!("{topic} · {n}")
        };
        (detail, format!("transition.* + TSV + TXT{archive}"))
    } else if let Some(n) = result["displaced_contacts"].as_u64().filter(|n| *n > 0) {
        let topic = label("Contacts déplacés", "Moved contacts");
        let archive = if result["compression"] == "gzip" {
            " (.gz)"
        } else {
            ""
        };
        (format!("{topic} · {n}"), format!("review.* + TXT{archive}"))
    } else {
        (source.to_owned(), files.to_owned())
    };
    let mut source = source;
    if let Some(items) = result["sketch_contacts"]
        .as_array()
        .filter(|v| !v.is_empty())
    {
        let count = items.iter().filter(|c| c["exact"] == true).count();
        let kind = label("esquisse · tangences exactes", "sketch · exact tangencies");
        source.push_str(&format!(" · {kind} {count}/{}", items.len()));
    }
    [
        ("volumes", volumes),
        ("source", source),
        ("map", map.to_owned()),
        ("bound", bound),
        ("files", files),
        ("check", check.to_owned()),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn report_radius_changes_independently_of_endpoint_movements() {
        let profile = geometry_summary(&json!({
            "construction":"column_transition","displaced_contacts":0,
            "parents":1,"profile_bound_mm":"1/30000",
            "sketch_contacts":[{"exact":false,"radius_bound_mm":"1/80000"}]
        }));
        assert!(profile[1].1.contains(if english() {
            "adjusted radius"
        } else {
            "rayon ajusté"
        }));
        assert!(profile[1].1.contains("0/1"));
        assert!(profile[3].1.contains("1/30000"));
        assert!(profile[5].1.contains("FieldCraft"));
    }

    #[test]
    fn companion_summary_cannot_imply_a_solve() {
        let volume_keys = VOLUME_FIELDS
            .iter()
            .map(|(key, _)| *key)
            .collect::<Vec<_>>();
        let study_keys = FIELDS.iter().map(|(key, _)| *key).collect::<Vec<_>>();
        assert_eq!(study_keys, ["etat", "moteur", "energie", "rx", "ry", "rz"]);
        assert!(volume_keys.iter().all(|key| !study_keys.contains(key)));
        let mut state = 0xa215_f130_u32;
        for i in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let n = 1 + state % 5000;
            let zipped = i % 2 == 0;
            let singular = i % 3 == 0;
            let rows = geometry_summary(&json!({
                "parents": n,
                "finish_route": "edge_layers",
                "map_regularity": if singular {"isolated_simple_vertices"} else {"strict"},
                "compression": if zipped {"gzip"} else {"none"},
                "profile_bound_mm": if zipped {Some("1/20000")}else{None},
                "analysis_admitted":false, "host_verified":false,
            }));
            assert_eq!(rows.each_ref().map(|r| r.0).as_slice(), volume_keys);
            assert_eq!(rows[0].1, n.to_string());
            assert_eq!(
                rows[1].1,
                if english() {
                    "Analysis copy"
                } else {
                    "Copie de calcul"
                }
            );
            assert_eq!(rows[2].1.to_lowercase().contains("singul"), singular);
            assert_eq!(rows[3].1.contains("1/20000 mm"), zipped);
            assert_eq!(rows[4].1.contains(".gz"), zipped);
            assert!(rows[5].1.contains("FieldCraft"));
        }
        let review =
            geometry_summary(&json!({"parents":1,"displaced_contacts":2,"compression":"gzip"}));
        assert!(review[1].1.contains("2"));
        assert!(!review[3].1.contains("mm"));
        assert!(review[4].1.contains("review.") && review[4].1.contains(".gz"));
        assert!(review[5].1.contains("FieldCraft"));
        let missing = geometry_summary(&json!({"reason":"unsupported design geometry"}));
        assert_eq!(missing[0].1, if english() { "None" } else { "Aucun" });
        assert_eq!(
            missing[1].1,
            if english() { "Host only" } else { "Hôte seul" }
        );
        assert!(!missing[4].1.contains("STEP"));
        assert!(!missing[5].1.is_empty());
    }
}
