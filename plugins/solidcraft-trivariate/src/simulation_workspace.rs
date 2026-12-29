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

impl crate::exports::craft::plugin::ui_provider::Guest for Plugin {
    fn describe() -> Declarations {
        Declarations {
            ui_version: 1,
            panels: vec![
                PanelSpec {
                    id: "etude".into(),
                    title: PANEL.into(),
                    zones: vec![DockZone::Right],
                    layout: Layout {
                        root: 0,
                        nodes: vec![Node {
                            widget: Widget::Form(FormSpec {
                                bind: "/etude".into(),
                                fields: FIELDS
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
                },
                history(),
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

fn row(key: &str, value: String) -> crate::craft::plugin::types::Datum {
    use crate::craft::plugin::types::{Datum, Value};
    Datum {
        path: format!("/etude/{key}"),
        value: Value::Text(value),
    }
}

/// A host change invalidates both the volume preview and the older
/// calculation. A listener may clear data but must never launch a build.
pub(crate) fn clear_study() -> Result<(), PluginError> {
    let empty: Vec<_> = FIELDS.iter().map(|(k, _)| row(k, String::new())).collect();
    crate::craft::plugin::ui::set_data("etude", &empty)
}

pub(crate) fn update_study<const N: usize>(
    entries: [(&str, String); N],
) -> Result<(), PluginError> {
    use crate::craft::plugin::ui;
    let data = entries.map(|(key, value)| row(key, value));
    ui::set_data("etude", &data)?;
    ui::show_panel("etude", true)
}

/// The host's completion toast does not convey whether the candidate exists.
/// Keep these three fields separate from the embedded solver's results.
pub(crate) fn show_geometry(result: &serde_json::Value) -> Result<(), PluginError> {
    let en = english();
    let label = |fr: &'static str, english: &'static str| if en { english } else { fr };
    let (source, map, check) = if let Some(count) = result["parents"].as_u64() {
        let source = match result["finish_route"].as_str() {
            Some("edge_layers") => label("copie de calcul", "analysis copy"),
            Some("compact") => label("natifs compacts", "compact native"),
            _ => label("natifs", "native"),
        };
        let map = match result["map_regularity"].as_str() {
            Some("strict") => label("Régulier", "Regular"),
            Some("isolated_simple_vertices") => label("Sommets singuliers", "Singular vertices"),
            _ => label("Selon le constructeur", "Per constructor"),
        };
        let suffix = if result["compression"] == "gzip" { " · .gz" } else { "" };
        (
            format!("{count} · {source}{suffix}"),
            map,
            label("À faire dans FieldCraft", "Check in FieldCraft"),
        )
    } else {
        (
            label("Hôte seul", "Host only").to_owned(),
            label("Indisponible", "Unavailable"),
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
    update_study([
        ("volumes", source),
        ("map", map.to_owned()),
        ("check", check.to_owned()),
    ])
}
