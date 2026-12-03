//! Exact boundary refinement for tightly enclosed rational profiles.
use super::{
    curved_ring_section_internal, normalize_row, split_half_scaled, FaceProfileExtrusion,
    SectionPatch,
};

/// A span whose control polygon reaches the enclosure can leave too few
/// vertices near a tight turn for a positive annular chart. Bisect its
/// stored homogeneous polynomial exactly. Use one gauge for the whole loop
/// so radial interfaces incident on original endpoints still coincide.
pub(super) fn refined_section(
    r: &FaceProfileExtrusion,
    ids: Option<&[String]>,
) -> Result<(Vec<SectionPatch>, Vec<SectionPatch>), &'static str> {
    let degree = r
        .spans
        .iter()
        .map(|s| s.len() - 1)
        .max()
        .ok_or("empty_profile_span")?;
    if !(1..=5).contains(&degree) {
        return Err("profile_degree_must_be_one_to_five");
    }
    let gauge = 1_i128 << degree;
    let mut rows = Vec::new();
    let mut names = Vec::new();
    for (i, span) in r.spans.iter().enumerate() {
        let row = normalize_row(span)?;
        let near = span.iter().any(|h| {
            (0..2).any(|k| {
                let v = h[k] / h[2];
                v <= r.bounds[k][0] || v >= r.bounds[k][1]
            })
        });
        if near {
            let (left, right) = split_half_scaled(&row, gauge)?;
            rows.extend([left, right]);
        } else {
            let lifted = row
                .into_iter()
                .map(|h| {
                    let [x, y, w] = h.map(|c| {
                        i64::try_from(i128::from(c) * gauge).map_err(|_| "profile_split_overflow")
                    });
                    Ok([x?, y?, w?])
                })
                .collect::<Result<Vec<_>, &'static str>>()?;
            rows.push(lifted);
        }
        if let Some(ids) = ids {
            names.push(ids[i].clone());
            if near {
                names.push(ids[i].clone());
            }
        }
    }
    let floats = rows
        .iter()
        .map(|span| span.iter().map(|h| h.map(|x| x as f64)).collect())
        .collect::<Vec<_>>();
    curved_ring_section_internal(
        &floats,
        ids.map(|_| names.as_slice()),
        r.tolerance,
        Some(&rows),
    )
}
