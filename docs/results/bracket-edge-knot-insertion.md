# Bracket edge treatment by axial knot insertion

## Scope

This qualification transfers the fixed-partition annulus construction to the
matched bracket fixture. It covers one straight outside top rail with a
tangent-chain selection, at a 7 mm chamfer size. The source has 36 logical
trivariate volumes, including quadratic section maps. The operation preserves
those volume identities and inserts a local break in the axial spline support
of affected volumes. The affected spans are serialized as Bézier audit cells.

This is the parametric cap treatment path in `edge_treatment_complex.rs`. It
does not call the affine HEX8 cell replacement path. That path remains used for
other selected creases and has a narrower input contract.

## Construction

The cap map is split into an unchanged interior span and a treatment span. The
new profile controls encode either the chamfer section or the quadratic fillet
section. A shared homogeneous scale is used for each complete net. Neighboring
traces are compared after construction, and the resulting closed Bézier spans
pass the existing spatial certificate and shell incidence audit. The plugin
records the selected tangent-chain flag in native operand history so that undo,
redo, save, and replay use the same operation.

The reference annulus uses inserted axial knots at the treatment support limits
and moves the corresponding control rows while preserving sector identities.
The bracket applies the same locality principle to its axial product charts.
The local profile is constrained in millimetres by the selected chamfer setback
or fillet radius.

## Reproduction and checks

Starting revision: `da222dd`.

```sh
cargo test --locked --offline --test edge_tangent_chain
solidcraft-cli plugin test build/solidcraft-plugin-demo/solidcraft-trivariate-0.5.0.zip --require-cases --json
```

The Rust test checks the source and output span counts, native replay equality
of STEP data, and the serialized tangent-chain option. The real SolidCraft
fixture selects one segment of the outside rail and checks the resulting
solid's volume. A paired fixture with tangent following disabled expects an
atomic refusal and preserves the source volume. The complete plugin suite also
checks the 7 mm top-rail chamfer and fillet, the curved lower return, undo and
redo, and reopening a modified document.

## Interpretation

The expected 36 logical parents become 46 Bézier audit spans because ten
parents acquire one local axial break. This is a span-count increase within the
existing parent volume identities. It is not a claim that the geometric span
count or IGA degrees of freedom are unchanged. The current bracket cap
constructor supports its declared extruded cap family; arbitrary non-product
NURBS edge fans still need a separate parametric construction and qualification.
