# Three-engine elasticity of the sharp regular pocket

**Capability reception on b298b381.** The input is the persisted off-center
nine-parent history in `tests/regressions/pocket_source_domain/regular.json`.
Both optional adapters consume the same native Q2 preparation as Rust. No
modified CAD document or STEP geometry is used. The four partial interfaces
become complete sides in the derived 34-cell analysis view, which has 63
interior interfaces and 78 exterior sides. The rational space has 441 scalar
coefficients, 1,323 vector coefficients and 1,002 free displacement DOFs.
Twenty-four bottom sides are fixed; ten upper sides carry the specified
traction. The bottom of the pocket is free.

| Solver | q8 strain energy (N·mm) | q16 strain energy (N·mm) | q16 relative residual |
|---|---:|---:|---:|
| Rust | 0.06078149906676831 | 0.06078137204413399 | 7.29e−11 |
| G+Smo | 0.06078149906674488 | 0.06078137204400811 | 3.94e−13 |
| MFEM | 0.06078149906679286 | 0.06078137204402537 | 7.35e−13 |

At q16 the relative differences against Rust, integrated in the energy norm,
are 1.96e−11 for G+Smo and 1.95e−11 for MFEM. In displacement L² they are
4.22e−12 and 4.01e−12. Comparing the Rust field at 102 interior points
with stresses evaluated directly by MFEM gives a relative Euclidean norm
of 5.43e−10 in six-component Mandel stress. The q8 to q16 energy change is about 2.09e−6 relative
for each solver. This measures sensitivity to quadrature on one fixed space.
The two external adapters reproduced all rational weights up to patchwise scale.
The common q16 applied force is (19.2686998651, −33.0320569116, 132.1282276466) N.

The 8 × 7 × 13 mm stock contains a circular pocket of radius 1386/2525 mm
and depth 1287/100 mm. Analytically the volume equals
728 − π (1386/2525)² (1287/100) mm³, and the loaded area equals
56 − π (1386/2525)² = 55.05342818607 mm². The relative q16 reaction
differences from minus this area times the traction are 5.52e−12 (Rust),
2.22e−13 (G+Smo) and 4.78e−13 (MFEM). The q16 volume is 715.81762075474 mm³.
All solutions used E = 74,500 MPa and ν = 0.27. The identified cap at z=13
carries the traction (0.35, −0.6, 2.4) MPa. The homologous VTUs evaluate the
displacement and stress in each cell, with separate stress traces at interfaces.

[Download the solutions, inputs and ParaView fields](regular-pocket-fields.zip).
The archive contains both quadrature results and audits. The q16 VTUs include
three solutions and the two tensor differences from Rust. This reception covers
the nine-parent sharp pocket in this history.

## Reproduction

Build the optional engines as documented in the
[G+Smo](../../capabilities/gismo-elasticity-job.md) and
[MFEM](../../capabilities/mfem-native-q2.md) contracts. Put
`solidcraft-trivariate`, `prepare_q2_body`, and `gismo_elasticity` on PATH
and set `MFEM_SOLVE` to the built MFEM `solve_nurbs` executable.

From the repository root, with an empty output directory:

```bash
export OPENBLAS_NUM_THREADS=1
input=tests/regressions/pocket_source_domain
out="$HOME/solidcraft-artifacts/regular-pocket-reproduction"
mkdir -p "$out"
for q in 8 16; do
    jq --argjson q "$q" '.order=$q' "$input/mechanical_job.json" > "$out/job-q$q.json"
    for engine in rust gismo mfem; do
        python3 scripts/solve_native.py --model "$input/regular.json" \
            --job "$out/job-q$q.json" --engine "$engine" --mfem "$MFEM_SOLVE" \
            --output "$out/$engine-q$q"
    done
done
python3 docs/reviews/regular-pocket-three-engines/fields.py "$out"
```
