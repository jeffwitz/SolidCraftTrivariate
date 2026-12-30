//! Single-purpose desktop handoff. No path or command is supplied by the user.
wit_bindgen::generate!({ path: "../wit", world: "timeline-handoff" });
use craft::plugin::{commands, files, types::PluginError};
use exports::craft::plugin::entry::Guest;
struct Handoff;
impl Guest for Handoff {
    fn execute(entry: String, params: String) -> Result<String, PluginError> {
        if entry != "snapshot-timeline" {
            return Err(PluginError::Unsupported(entry));
        }
        let preview = commands::run("plugin.preview", "{}")?;
        if serde_json::from_str::<serde_json::Value>(&preview)
            .ok()
            .is_none_or(|v| v["preview"] != false)
        {
            return Ok("null".into());
        }
        let history = commands::run("timeline.export_script", "{}")?;
        let data: serde_json::Value =
            serde_json::from_str(&history).map_err(|e| PluginError::Unsupported(e.to_string()))?;
        if data["omitted"]
            .as_array()
            .is_none_or(|v| v.iter().any(|x| x != "the Home view"))
            || data["script"]["commands"]
                .as_array()
                .is_none_or(Vec::is_empty)
        {
            return Err(PluginError::Unsupported(
                "The part needs a complete constructive history".into(),
            ));
        }
        let options: serde_json::Value =
            serde_json::from_str(&params).map_err(|e| PluginError::Unsupported(e.to_string()))?;
        let file = match options.get("new_study") {
            None | Some(serde_json::Value::Bool(false)) => "timeline.json",
            Some(serde_json::Value::Bool(true)) => "new.timeline.json",
            _ => {
                return Err(PluginError::Unsupported(
                    "Choose an existing or new study".to_string(),
                ));
            }
        };
        files::write_file("companion", file, history.as_bytes())?;
        Ok(r#"{"queued":true}"#.into())
    }
}
export!(Handoff);
