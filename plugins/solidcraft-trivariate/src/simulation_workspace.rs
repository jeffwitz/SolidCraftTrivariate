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
