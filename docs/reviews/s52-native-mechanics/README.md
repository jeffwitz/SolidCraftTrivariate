# Native CAD mechanics smoke test

The native design starts with a 12 × 16 × 5 mm extrusion. A second operation drills a through bore of radius 2 mm. The resulting history has four persistent volumes. The exterior end faces carry a vector traction of (0.35, −0.6, 2.4) MPa. The start faces are fully clamped. The homogeneous material has E = 74,500 MPa and ν = 0.27. Both assemblers evaluated the same rational Q2 C0 space with 72 scalar coefficients at eight Gauss points per direction.

| Data set | Rust energy (N·mm) | G+Smo energy (N·mm) |
| --- | ---: | ---: |
| Extrusion before the cut | 0.04335418852532482 | 0.04335418852536651 |
| Drilled extrusion | 0.042189686141194 | 0.04218968614104262 |
| Double E | 0.021094843070597 | 0.02109484307052131 |
| Double traction | 0.168758744564776 | 0.16875874456417048 |
| Changed Poisson ratio | 0.04316961908811993 | 0.04316961908812102 |

For the cut, the relative Euclidean difference of the independently solved displacement coefficients is 6.58e-10 after remapping cell-local coefficients into global Rust numbering. The relative difference in strain energy is 3.59e-12. The two material and load rescalings also obey the independent linear-elastic energy laws. The applied resultant is the vector traction times the analytical end area of 192 − 4π mm².

The generic G+Smo binary was built from 5f6ca2e6. Rust computed these values from a development build of the new solve-job route. The checked-in implementation additionally factors the shared external preparation into a library function. A further native chamfer is reproducible with the example stage `chamfer`. Its exact degrees exceed two, so this geometry is outside this common space.

Generate the model and run the native solver from the checkout:

```sh
cargo run --profile iter --example native_mechanics_witness -- results/native-cut cut
cargo run --profile iter --bin solidcraft-trivariate -- solve-job results/native-cut/feature.json docs/reviews/s52-native-mechanics/job.json results/native-cut/rust.json
```

The example writes the native definition, revision, body, Q2 analysis body, XML and topology maps. The common solve driver resolves the same mechanical job on this analysis body for the optional external engines. The shared field exporter samples the independent coefficients in the same rational bases for ParaView, including pointwise differences.
