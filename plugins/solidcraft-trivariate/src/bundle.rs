//! SolidCraft caps one file at 1 MiB. Keep plain exports when they fit.
//! Otherwise encode all three with standard gzip and distinct names, so
//! a previous uncompressed body can never acquire a new source marker.
use super::{GRANT, PluginError, Value, files};
use flate2::{Compression, write::GzEncoder};
use std::io::Write;

const HOST_FILE_BYTES: usize = 1 << 20;
const NAMES: [(&str, &str); 3] = [
    ("body", "placed.body.json"),
    ("step", "placed.step"),
    ("timeline", "placed.timeline.json"),
];

pub(super) struct Bundle {
    pub reply: Value,
    parts: [Vec<u8>; 3],
    packed: bool,
}

fn gzip(bytes: &[u8]) -> Result<Vec<u8>, String> {
    let mut out = GzEncoder::new(Vec::new(), Compression::fast());
    out.write_all(bytes).map_err(|e| e.to_string())?;
    out.finish().map_err(|e| e.to_string())
}

impl Bundle {
    pub fn prepare(
        mut reply: Value,
        body: String,
        step: String,
        timeline: &str,
    ) -> Result<Self, String> {
        let mut parts = [
            body.into_bytes(),
            step.into_bytes(),
            timeline.as_bytes().to_vec(),
        ];
        let packed = parts.iter().any(|b| b.len() > HOST_FILE_BYTES);
        for ((key, name), data) in NAMES.into_iter().zip(&mut parts) {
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
            packed,
        })
    }

    pub fn publish(mut self) -> Result<Value, PluginError> {
        // Prepare every payload before starting the first write. The
        // source, which consumers must check, is always the last write.
        for ((key, _), bytes) in NAMES.into_iter().zip(self.parts) {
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
