# Claim: locate station construction work on perforated plates

Prospective diagnostic, not an interactive latency guarantee. Production
baseline `fdc88db1`. Test driver `tests/station_sweep_cost.rs`. Development
control: grid(55,2,1); independent of the two holdouts. No general-sweeps
or shell campaign draw or re-score. T3 can be running concurrently.

## Single draw and estimand

Use the first 16 hex digits of this protocol commit as unsigned seed S.
Use `references/stations::grid(S,3,2)` and `grid(S+1 mod 2^64,4,3)` in
that order once per build. Same source grid contains seeded rectangular
and/or rational round holes. Identity frame. Straight lengths 22,24,26 mm
separated by two tangent arcs towards material -X and then -Y, radii 40,
50 mm and half tangents 1/2, 2/3. One release run then one opt-level 0
iteration run (not a default Cargo debug profile). No retries, substitutions,
timing cutoffs or cherry picking. Record failures. Build time, parsing,
serialization, export, independent mass check and the replays below are
outside construction. No speedup estimand or population inference.

Measure Linux calling-thread CPU ns (`/proc/thread-self/schedstat`, single
threaded constructor), also disclose wall ns for L1 and lift. A: regular
section. B: sweep from the resulting section. On the constructed body time
two **separate replays** C: full structural validation; D: exact comparisons
of all links including the two parent lookups. D is nested work in C, C is
nested work in B, but these are replays, not additive time samples or a
subtraction-based decomposition. Primary hypothesis: the comparison replay
exceeds half of A+B **in all four observations**. Otherwise fail it. Show
all raw rows including parents/spans/controls/compared cells and condition
status. If construction, reference checks, or count agreement fail, the
cost hypothesis is not established. Do not equate any time with an outside
observation without its exact recipe and environment.

## Independent check

Area A0 from subtracting analytic holes from stock and first moments Mx,My
from their centres. Independent path-length integral for the source domain:
`72*A0 + 2 atan(1/2)*(40*A0+Mx) + 2 atan(2/3)*(50*A0+My)`. Compare to
12-point tensor Gauss integration of the stored release map with the existing
reference `oracle::close` and positive quadrature determinants. Demand
identical serialized bodies in the other build. This numerical falsifier
is not an additional map certificate.

```bash
# At the freeze, exactly once; omit STATION_COST_FREEZE for development.
export STATION_COST_FREEZE=$(git rev-parse HEAD) STATION_COST_OUTPUT=$(mktemp -d)
export CARGO_INCREMENTAL=0 CARGO_PROFILE_ITER_OPT_LEVEL=0 CARGO_PROFILE_ITER_CODEGEN_UNITS=32
for mode in release unoptimized; do
  export STATION_COST_MODE=$mode
  if [ "$mode" = release ]; then p=release; else p=iter; fi
  cargo test --offline --locked --profile "$p" --test station_sweep_cost -- --exact station_sweep_cost --ignored --nocapture
done
```
