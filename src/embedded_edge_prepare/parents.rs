use super::{
    planner::{Fold, Planned},
    prism::{add, Cell},
    *,
};
use crate::{
    bracket::BracketBlock,
    exact::{bezier::Q, projective::rational_tensor_equal},
    nurbs_body::{EmbeddedDesignEdge, FoldSegment},
    nurbs_tensor_assembly::{C0Tensor, Placement},
    nurbs_volume::NurbsVolume,
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
};
use std::collections::{BTreeMap, BTreeSet};

fn follows(first: &Fold, second: &Fold) -> bool {
    (0..3).all(|i| {
        add(&first.outer[i], &first.delta) == second.outer[i]
            && add(&first.inner[i], &first.delta) == second.inner[i]
    })
}

fn runs<'a>(folds: Vec<&'a Fold>) -> Result<Vec<Vec<&'a Fold>>> {
    let mut remaining = folds;
    let mut result = Vec::new();
    while !remaining.is_empty() {
        let start = remaining
            .iter()
            .position(|f| !remaining.iter().any(|g| follows(g, f)))
            .ok_or_else(|| PreparationError::Assembly("cyclic axial fold chain".into()))?;
        let mut run = vec![remaining.remove(start)];
        loop {
            let next = remaining
                .iter()
                .enumerate()
                .filter(|(_, f)| follows(run.last().unwrap(), f))
                .map(|(i, _)| i)
                .collect::<Vec<_>>();
            if next.len() > 1 {
                return Err(PreparationError::Assembly(
                    "branched axial fold chain".into(),
                ));
            }
            let Some(&next) = next.first() else { break };
            run.push(remaining.remove(next));
        }
        result.push(run);
    }
    Ok(result)
}

fn block(fold: &Fold, u: usize) -> Result<BracketBlock> {
    Cell {
        id: format!("{}:construction:{u}", fold.cells[u]),
        quad: [
            fold.inner[u].clone(),
            fold.inner[u + 1].clone(),
            fold.outer[u + 1].clone(),
            fold.outer[u].clone(),
        ],
        delta: fold.delta.clone(),
        owners: fold.owners.clone(),
        original: false,
    }
    .block()
}

fn parent(run: &[&Fold]) -> Result<NurbsVolume> {
    let id = format!("embedded:{}", run.iter().map(|f| f.target).min().unwrap());
    let blocks = run
        .iter()
        .flat_map(|fold| (0..2).map(move |u| block(fold, u)))
        .collect::<Result<Vec<_>>>()?;
    let places = blocks
        .iter()
        .enumerate()
        .map(|(i, source)| Placement {
            source,
            cell: [i % 2, 0, i / 2],
            axes: [0, 1, 2],
            flips: [false; 3],
        })
        .collect();
    let tensor = C0Tensor::assemble([1; 3], [2, 1, run.len()], places)
        .map_err(|e| PreparationError::Assembly(e.into()))?;
    let parent = tensor
        .into_parent(id)
        .map_err(|e| PreparationError::ArithmeticOverflow(e.into()))?;
    for view in parent
        .extract_bezier()
        .map_err(|e| PreparationError::Assembly(format!("{e:?}")))?
    {
        let u = view.domain[0][0].numerator() as usize;
        let w = view.domain[2][0].numerator() as usize;
        let source = &blocks[2 * w + u];
        let exact = |block: &BracketBlock| {
            block
                .controls
                .iter()
                .map(|p| p.map(|n| Q::from_integer(n.into())))
                .collect::<Vec<_>>()
        };
        if !rational_tensor_equal(
            view.block.degrees,
            &exact(&view.block),
            source.degrees,
            &exact(source),
        )
        .map_err(|e| PreparationError::Assembly(e.into()))?
        {
            return Err(PreparationError::Assembly(
                "assembled parent differs from construction cells".into(),
            ));
        }
    }
    Ok(parent)
}

pub(crate) fn assemble(
    source: &NurbsBody,
    planned: &Planned,
) -> Result<(Vec<NurbsVolume>, Vec<EmbeddedDesignEdge>)> {
    let folded = planned
        .folds
        .iter()
        .flat_map(|f| f.cells.iter().cloned())
        .collect::<BTreeSet<_>>();
    let by_id = source
        .parents
        .iter()
        .map(|p| (p.id.as_str(), p))
        .collect::<BTreeMap<_, _>>();
    let mut parents = source
        .parents
        .iter()
        .filter(|p| Cell::from_parent(p).is_err())
        .cloned()
        .collect::<Vec<_>>();
    for cell in planned.cells.iter().filter(|c| !folded.contains(&c.id)) {
        parents.push(if cell.original {
            by_id[cell.id.as_str()].clone()
        } else {
            NurbsVolume::from_bezier(&cell.block()?)
                .map_err(|e| PreparationError::Assembly(format!("{e:?}")))?
        });
    }
    let mut groups = BTreeMap::<_, Vec<&Fold>>::new();
    for fold in &planned.folds {
        let target = &planned.targets[fold.target];
        groups
            .entry((target.pair.clone(), target.piece))
            .or_default()
            .push(fold);
    }
    let mut edges = Vec::new();
    for ((pair, piece), folds) in groups {
        let mut segments = Vec::new();
        for run in runs(folds)? {
            let parent = parent(&run)?;
            if by_id.contains_key(parent.id.as_str()) {
                return Err(PreparationError::Assembly(
                    "fold parent identity collides with a source parent".into(),
                ));
            }
            let source_blocks = run
                .iter()
                .flat_map(|f| f.owners.clone())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            segments.push(FoldSegment {
                parent_id: parent.id.clone(),
                crease_axis: 0,
                crease: Ratio::one(),
                outer_axis: 1,
                outer_upper: true,
                axial_axis: 2,
                source_blocks,
            });
            parents.push(parent);
        }
        edges.push(EmbeddedDesignEdge {
            adjacent_design_faces: pair,
            piece_index: piece,
            segments,
        });
    }
    parents.sort_by(|a, b| a.id.cmp(&b.id));
    if parents.windows(2).any(|p| p[0].id == p[1].id) {
        return Err(PreparationError::Assembly(
            "prepared parent identity collision".into(),
        ));
    }
    Ok((parents, edges))
}

pub(crate) fn certify(body: &NurbsBody) -> Result<()> {
    for parent in &body.parents {
        for cell in parent
            .extract_bezier()
            .map_err(|e| PreparationError::Certificate(format!("{e:?}")))?
        {
            let proof = certify_spatial(
                cell.block.degrees,
                &cell.block.controls,
                CertificateBudget::default(),
            );
            if proof.status != CertificateStatus::Valid {
                return Err(PreparationError::Certificate(format!(
                    "{}: {:?}: {:?}",
                    cell.block.id, proof.status, proof.reason
                )));
            }
        }
    }
    Ok(())
}
