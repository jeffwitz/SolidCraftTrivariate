//! SolidCraft draws the declared workspace and opens its standard command forms.
use super::{Plugin, PluginError};
use crate::craft::plugin::ui::{
    Declarations, DesignKind, DockZone, Field, FieldKind, FormSpec, Layout, Node, PanelSpec,
    RibbonGroup, RibbonTab, UiEvent, Widget, WorkspaceSpec,
};

impl crate::exports::craft::plugin::ui_provider::Guest for Plugin {
    fn describe() -> Declarations {
        // Read the same declarative source that the host displays for installation.
        let manifest: serde_json::Value =
            serde_json::from_str(include_str!("../plugin.json")).expect("packaged manifest");
        let ws = &manifest["runtime"]["ui"]["workspaces"][0];
        let text = |v: &serde_json::Value| v.as_str().expect("manifest text").to_owned();
        let strings = |v: &serde_json::Value| {
            v.as_array()
                .expect("manifest array")
                .iter()
                .map(text)
                .collect()
        };
        Declarations {
            ui_version: 1,
            panels: vec![PanelSpec {
                id: "etude".into(),
                title: text(&manifest["runtime"]["ui"]["panels"][0]["title"]),
                zones: vec![DockZone::Right],
                layout: Layout {
                    root: 0,
                    nodes: vec![Node {
                        widget: Widget::Form(
                            FormSpec {
                                bind: "/etude".into(),
                                fields: manifest["runtime"]["ui"]["panels"][0]["layout"]["nodes"]
                                    [0]["widget"]["form"]["fields"]
                                    .as_array()
                                    .unwrap()
                                    .iter()
                                    .map(|f| Field {
                                        key: text(&f["key"]),
                                        label: text(&f["label"]),
                                        kind: FieldKind::Text,
                                        choices: vec![],
                                        on_change: None,
                                    })
                                    .collect(),
                            },
                        ),
                    }],
                },
            }],
            workspaces: vec![WorkspaceSpec {
                id: text(&ws["id"]),
                name: text(&ws["name"]),
                icon: text(&ws["icon"]),
                applies_to: vec![DesignKind::Part],
                ribbon: ws["ribbon"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|tab| RibbonTab {
                        name: text(&tab["name"]),
                        groups: tab["groups"]
                            .as_array()
                            .unwrap()
                            .iter()
                            .map(|g| RibbonGroup {
                                name: text(&g["name"]),
                                entries: strings(&g["entries"]),
                            })
                            .collect(),
                    })
                    .collect(),
                panels: vec![(DockZone::Right, vec!["etude".into()])],
                builtin_panels: strings(&ws["builtin_panels"]),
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
