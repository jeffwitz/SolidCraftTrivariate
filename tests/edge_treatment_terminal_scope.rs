//! The swept-area volume proof requires a true translation prism. A valid
//! trilinear solid with varying extrusion is a scope refusal, not a fold.

use solidcraft_trivariate::{
    bracket::BracketBlock,
    edge_ops::{
        local_edge_span::{
            cap_edge::{construct_affine_cap_edge, CapEdgeRefusal},
            selection::BlockEdgeSpan,
        },
        EdgeOperation, RationalMeasure,
    },
    incidence::BlockSide,
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
};

fn source(varying_extrusion: bool, cycle: usize, scale: i64) -> BracketBlock {
    let mut controls = Vec::new();
    for u in 0..=1 {
        for v in 0..=1 {
            for w in 0..=1 {
                let raw = [
                    4 * u,
                    4 * v,
                    (10 + if varying_extrusion { 4 * u } else { 0 }) * w,
                ];
                let shift = [7, -11, 13];
                let mut control = [0; 4];
                for axis in 0..3 {
                    control[axis] = scale * raw[(axis + cycle) % 3] + shift[axis];
                }
                control[3] = 1;
                controls.push(control);
            }
        }
    }
    BracketBlock {
        id: "scope-source".into(),
        degrees: [1, 1, 1],
        controls,
    }
}

fn side(block: &BracketBlock, axis: usize, upper: bool) -> BlockSide {
    BlockSide {
        block: block.id.clone(),
        axis,
        upper,
    }
}

fn construct(block: &BracketBlock, scale: i64) -> Result<(), CapEdgeRefusal> {
    let faces = (0..3)
        .flat_map(|axis| {
            [false, true].map(move |upper| {
                (
                    side(block, axis, upper),
                    format!("face-{axis}-{}", u8::from(upper)),
                )
            })
        })
        .collect::<Vec<_>>();
    let span = BlockEdgeSpan {
        block: block.id.clone(),
        parameter_axis: 2,
        fixed_sides: [side(block, 0, false), side(block, 1, false)],
        increasing_follows_chain: true,
    };
    let setback = RationalMeasure {
        numerator: i128::from(scale),
        denominator: 1,
    };
    construct_affine_cap_edge(
        block,
        &faces,
        &span,
        &EdgeOperation::Chamfer {
            setback_first_mm: setback,
            setback_second_mm: setback,
        },
        "scope-treatment",
    )
    .map(|_| ())
}

#[test]
fn refuses_valid_variable_extrusion_whose_volume_requires_section_moments() {
    // X=(4u,4v,(10+4u)w) has det DX=16(10+4u)>0. A unit
    // chamfer removes integral_{x+y<1} (10+x) dxdy = 5+1/6,
    // whereas edge_length * section_area would report only 5.
    for cycle in 0..3 {
        for scale in [1, 3] {
            let block = source(true, cycle, scale);
            let before = block.clone();
            let certificate =
                certify_spatial(block.degrees, &block.controls, CertificateBudget::default());
            assert_eq!(
                certificate.status,
                CertificateStatus::Valid,
                "the counterexample is a regular solid: {certificate:?}"
            );
            assert_eq!(
                construct(&block, scale),
                Err(CapEdgeRefusal::UnsupportedAffineBlock)
            );
            assert_eq!(block, before);
        }
    }
}

#[test]
fn admits_the_constant_extrusion_comparison_under_the_same_transforms() {
    for cycle in 0..3 {
        for scale in [1, 3] {
            let block = source(false, cycle, scale);
            assert_eq!(construct(&block, scale), Ok(()));
        }
    }
}
