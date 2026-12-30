//! SolidCraft caps one file at 1 MiB. Keep plain exports when they fit.
//! Give strict and displaced review bundles distinct paths. Compress the
//! entire group together. Always finish with the unmodified source marker.
use super::{GRANT, PluginError, Value, files};
use flate2::{Compression, write::GzEncoder};
use std::io::Write;

const HOST_FILE_BYTES: usize = 1 << 20;
const NAMES: [(&str, &str); 3] = [
    ("body", "placed.body.json"),
    ("step", "placed.step"),
    ("timeline", "placed.timeline.json"),
];

const MOVED: [(&str, &str); 4] = [
    ("body", "review.body.json"),
    ("step", "review.step"),
    ("contacts", "review.contacts.txt"),
    ("timeline", "review.timeline.json"),
];

const TRANSITION: [(&str, &str); 5] = [
    ("body", "transition.body.json"),
    ("step", "transition.step"),
    ("changes", "transition.changes.tsv"),
    ("vertices", "transition.vertices.txt"),
    ("timeline", "transition.timeline.json"),
];

pub(super) struct Bundle {
    pub reply: Value,
    parts: Vec<Vec<u8>>,
    names: &'static [(&'static str, &'static str)],
    packed: bool,
}

fn gzip(bytes: &[u8]) -> Result<Vec<u8>, String> {
    let mut out = GzEncoder::new(Vec::new(), Compression::fast());
    out.write_all(bytes).map_err(|e| e.to_string())?;
    out.finish().map_err(|e| e.to_string())
}

impl Bundle {
    pub fn prepare(
        reply: Value,
        body: String,
        step: String,
        timeline: &str,
    ) -> Result<Self, String> {
        Self::encode(reply, &NAMES, [body.as_str(), step.as_str(), timeline])
    }

    pub fn with_contacts(
        reply: Value,
        body: &str,
        step: &str,
        contacts: &str,
        timeline: &str,
    ) -> Result<Self, String> {
        if contacts.is_empty()
            || Some(contacts.lines().count() as u64) != reply["displaced_contacts"].as_u64()
        {
            return Err("missing or inconsistent intersection evidence".into());
        }
        Self::encode(reply, &MOVED, [body, step, contacts, timeline])
    }

    pub fn with_transition(
        reply: Value,
        body: &str,
        step: &str,
        changes: &str,
        vertices: &str,
        timeline: &str,
    ) -> Result<Self, String> {
        if reply["construction"] != "column_transition"
            || reply["displaced_contacts"]
                .as_u64()
                .and_then(|n| n.checked_add(1))
                != Some(changes.lines().count() as u64)
            || vertices.is_empty()
            || !reply["singular_span_vertices"].is_array()
        {
            return Err("incomplete transition record".into());
        }
        Self::encode(
            reply,
            &TRANSITION,
            [body, step, changes, vertices, timeline],
        )
    }

    fn encode<const N: usize>(
        mut reply: Value,
        names: &'static [(&'static str, &'static str); N],
        raw: [&str; N],
    ) -> Result<Self, String> {
        let mut parts: Vec<_> = raw.iter().map(|text| text.as_bytes().to_vec()).collect();
        let packed = parts.iter().any(|b| b.len() > HOST_FILE_BYTES);
        for (&(key, name), data) in names.iter().zip(&mut parts) {
            if packed {
                *data = gzip(data)?;
                if data.len() > HOST_FILE_BYTES {
                    return Err(format!(
                        "Compressed {name} exceeds the SolidCraft file limit. Open the saved design directly in FieldCraft."
                    ));
                }
            }
            reply[key] = Value::String(if packed {
                format!("{name}.gz")
            } else {
                name.to_owned()
            });
        }
        Ok(Self {
            reply,
            parts,
            names,
            packed,
        })
    }

    pub fn publish(mut self) -> Result<Value, PluginError> {
        // Prepare every payload before starting the first write. The
        // source, which consumers must check, is always the last write.
        for (&(key, _), bytes) in self.names.iter().zip(self.parts) {
            let path = self.reply[key]
                .as_str()
                .ok_or_else(|| super::invalid("output", "missing export name"))?;
            files::write_file(GRANT, path, &bytes)?;
        }
        if self.packed {
            self.reply["compression"] = Value::String("gzip".into());
        }
        Ok(self.reply)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    #[test]
    fn source_and_both_outputs_round_trip_in_one_representation() {
        for j in 0..50usize {
            let bytes = if j < 25 {
                HOST_FILE_BYTES - j
            } else {
                HOST_FILE_BYTES + 1 + j
            };
            let text = "0123abcd".repeat(bytes.div_ceil(8))[..bytes].to_owned();
            let raw = if j % 2 == 0 {
                [&text[..], "STEP", "input"]
            } else {
                ["data", &text[..], "input"]
            };
            let b = Bundle::prepare(serde_json::json!({}), raw[0].into(), raw[1].into(), raw[2])
                .unwrap();
            assert_eq!(b.packed, bytes > HOST_FILE_BYTES);
            for (((key, name), data), src) in NAMES.into_iter().zip(b.parts).zip(raw) {
                if b.packed {
                    assert_eq!(b.reply[key], format!("{name}.gz"));
                    let mut dst = Vec::new();
                    flate2::read::GzDecoder::new(&data[..])
                        .read_to_end(&mut dst)
                        .unwrap();
                    assert_eq!(dst, src.as_bytes());
                } else {
                    assert_eq!(b.reply[key], name);
                    assert_eq!(data, src.as_bytes());
                }
            }
        }
    }

    #[test]
    fn review_keeps_all_witnesses_before_the_original_source() {
        let marker = "{\"steps\":1}";
        for count in 1..=50 {
            let repeated = if count % 2 == 0 {
                HOST_FILE_BYTES / count + 1
            } else {
                count
            };
            let contact = format!("{}\n", "x".repeat(repeated)).repeat(count);
            let meta = serde_json::json!({"displaced_contacts":count});
            let b = Bundle::with_contacts(meta.clone(), "net", "step", &contact, marker).unwrap();
            assert_eq!(b.packed, count % 2 == 0);
            assert_eq!(b.names, MOVED);
            assert_eq!(b.names.last(), Some(&("timeline", "review.timeline.json")));
            let original = ["net", "step", &contact, marker];
            for ((&(key, name), part), raw) in b.names.iter().zip(b.parts).zip(original) {
                let mut bytes = Vec::new();
                if b.packed {
                    assert_eq!(b.reply[key], format!("{name}.gz"));
                    flate2::read::GzDecoder::new(part.as_slice())
                        .read_to_end(&mut bytes)
                        .unwrap();
                } else {
                    assert_eq!(b.reply[key], name);
                    bytes = part;
                }
                assert_eq!(bytes, raw.as_bytes());
            }
            assert!(
                Bundle::with_contacts(meta, "net", "step", &(contact + "extra\n"), marker).is_err()
            );
        }
        let empty = serde_json::json!({"displaced_contacts":0});
        assert!(Bundle::with_contacts(empty, "net", "step", "", marker).is_err());
    }

    #[test]
    fn refuses_oversized_compressed_output_before_publishing() {
        let mut seed = 0xa11ce773_u32;
        let text = (0..HOST_FILE_BYTES * 2)
            .map(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                (32 + ((seed >> 24) % 94) as u8) as char
            })
            .collect();
        let err = Bundle::prepare(serde_json::json!({}), String::new(), text, "history");
        assert!(matches!(err,Err(m) if m.contains("file limit")));
    }
}
