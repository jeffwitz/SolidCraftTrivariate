//! Deterministic bounded selection from the compact cap editor's tested bands.
//!
//! This is an opt-in library wrapper. It does not change `edit_cap`, history,
//! plugin behavior, or persistence. Candidates are exact normalized
//! parameters, not geometric tolerances.

use super::{edit_cap_compact, CompactCapEdit, NativeCapSelection};
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::nurbs_body::NurbsBody;

const CANDIDATE_BANDS: [(i64, i64); 4] = [(1, 16), (1, 8), (1, 4), (3, 8)];

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompactBandAttempt {
    pub band: Q,
    /// `None` records the selected candidate; otherwise this is the exact
    /// refusal returned by the existing compact editor.
    pub refusal: Option<&'static str>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AutoCompactCapEdit {
    pub edit: CompactCapEdit,
    pub selected_band: Q,
    /// Failed smaller candidates followed by the selected candidate.
    pub attempts: Vec<CompactBandAttempt>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompactBandSelectionError {
    /// For an exhausted search this is generic; the per-band reasons remain
    /// available in `attempts`. A non-candidate refusal keeps its original
    /// code and stops the search immediately.
    pub reason: &'static str,
    pub attempts: Vec<CompactBandAttempt>,
}

/// Try the finite normalized-band policy in ascending order and return the
/// smallest candidate whose existing exact edit and certificates pass.
/// Every narrower candidate is attempted, so no success/failure monotonicity
/// assumption is made. The search performs at most four compact edits.
pub fn edit_cap_compact_auto(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> std::result::Result<AutoCompactCapEdit, CompactBandSelectionError> {
    let mut attempts = Vec::new();
    for (numerator, denominator) in CANDIDATE_BANDS {
        let band = Q::new(numerator.into(), denominator.into());
        match edit_cap_compact(body, selection, operation, &band) {
            Ok(edit) => {
                attempts.push(CompactBandAttempt {
                    band: band.clone(),
                    refusal: None,
                });
                return Ok(AutoCompactCapEdit {
                    edit,
                    selected_band: band,
                    attempts,
                });
            }
            Err(reason) => {
                attempts.push(CompactBandAttempt {
                    band,
                    refusal: Some(reason),
                });
                if !is_band_candidate_refusal(reason) {
                    return Err(CompactBandSelectionError { reason, attempts });
                }
            }
        }
    }
    Err(CompactBandSelectionError {
        reason: "native_cap_compact_band_candidates_exhausted",
        attempts,
    })
}

fn is_band_candidate_refusal(reason: &str) -> bool {
    match reason {
        // These happen while inserting the candidate's two band knots.
        "native_cap_band_not_storable" | "native_cap_band_refinement" => true,
        // Degree elevation and final storage operate on the band-refined net.
        "native_cap_elevation" | "native_cap_exceeds_native_integers" => true,
        // `spans::compose` validates the candidate-specific constructed parent;
        // `certify_parent` extracts and certifies that same candidate net.
        "native_cap_invalid_parent" | "native_cap_cell_extraction" => true,
        // The exact Jacobian verdict belongs to this candidate's map.
        "native_cap_cell_folds" | "native_cap_cell_inconclusive" => true,
        _ => false,
    }
}
