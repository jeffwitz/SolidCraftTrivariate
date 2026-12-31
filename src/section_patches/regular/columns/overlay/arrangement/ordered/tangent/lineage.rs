//! Carry the selected material operands through the construction.
//! A helper circle and a cylinder can move independently when the CAD
//! solver evaluates a sketch. Only the original features can identify
//! the B-rep surfaces. The host checks their actual geometry separately.
use super::*;

/// One line and the complete material circle used for a verified guide.
/// The endpoints and radius refer to the final supports of the analysis
/// copy in the original frame. These are not names of exposed CAD faces.
#[derive(Clone, Debug)]
pub struct GuideSupport {
    pub line: String,
    pub guide: String,
    pub line_operation: String,
    pub disk_operation: String,
    pub disk_entities: BTreeSet<String>,
    pub segment_mm: [[Q; 2]; 2],
    pub center_mm: [Q; 2],
    pub radius_mm2: Q,
    /// Existing local squared allowance. This grants no additional motion.
    pub limit_mm2: Q,
}

/// Positions refer to the prepared loops. Column assembly may split
/// final faces or rotate circle clocks, but it never reorders this input.
pub(super) struct Origin {
    pub(super) line: (usize, usize),
    pub(super) disk: usize,
}

impl guide::Guides {
    fn local(&self, pair: &GuideContact) -> Result<Q> {
        let endpoints = self
            .endpoints
            .values()
            .filter(|t| t.line == pair.line && t.guide == pair.guide)
            .map(|t| t.local2.clone());
        let interior = self
            .interior
            .iter()
            .filter(|t| t.line == pair.line && t.guide == pair.guide)
            .map(|t| t.local2.clone());
        let mut lengths = endpoints.chain(interior);
        let size = lengths.next().ok_or("missing tangent source length")?;
        if lengths.next().is_some() {
            return Err("ambiguous tangent source length".into());
        }
        Ok(size)
    }

    pub(super) fn supports(
        &self,
        verified: &[GuideContact],
        loops: &[Loop],
        ids: &[usize],
        features: &[Feature],
        frame: &Frame,
    ) -> Result<Vec<GuideSupport>> {
        let to_mm = |p: P| std::array::from_fn(|i| &frame.origin[i] + &p[i] * &frame.unit);
        verified
            .iter()
            .map(|pair| {
                let origins = self
                    .origins
                    .get(&(pair.line.clone(), pair.guide.clone()))
                    .ok_or("missing tangent support ownership")?;
                let [origin] = origins.as_slice() else {
                    return Err("ambiguous tangent support ownership".into());
                };
                let (i, k) = origin.line;
                let source = &loops[i].spans[k];
                if source.entity_id != pair.line || source.controls.len() != 2 {
                    return Err("lost tangent line source".into());
                }
                let disk = &loops[origin.disk];
                let (center, r2) = contact::disk(disk).ok_or("lost tangent disk support")?;
                let size = self.local(pair)?.min(r2.clone());
                Ok(GuideSupport {
                    line: pair.line.clone(),
                    guide: pair.guide.clone(),
                    line_operation: features[ids[i]].id.clone(),
                    disk_operation: features[ids[origin.disk]].id.clone(),
                    disk_entities: disk.spans.iter().map(|s| s.entity_id.clone()).collect(),
                    segment_mm: ends(source).map(to_mm),
                    center_mm: to_mm(center),
                    radius_mm2: r2 * frame.unit.pow(2),
                    limit_mm2: size * (relative() * &frame.unit).pow(2),
                })
            })
            .collect()
    }
}
