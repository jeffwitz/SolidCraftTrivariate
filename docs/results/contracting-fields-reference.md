# Additional local FEM reference check

After the M primary FEM series, during the IGA sequence and before
the M3 repeat, the fixed comparator and cubic check disagree on local
stress beyond 5%. The primary results and all misses remain unchanged.
For M, add two cubic STEP solves using the same 10 mm bulk and 4.5 mm
opening caps with Netgen size requests of 2.5 then 2.0 mm at all 204
physical probes. No change to the probes or load. Compare their work
and local fields relative to the finer cubic run. Apply the same 1%
work and displacement and 5% stress sensitivity screens separately.
Report final-grid IGA differences against that finer reference as
a diagnostic only. This extra check covers the original width only.
