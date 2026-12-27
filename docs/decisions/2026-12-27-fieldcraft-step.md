# Optional static method in the FieldCraft fork

27 December 2026. The owner authorized the isolated solver integration
after review of the [two stages](../plans/2026-12-27-fieldcraft-native-solver.md).

Keep mechanics in this repository. Only the FieldCraft fork adds a
method to a linear static step. Absence and explicit mesh both select
the established FEM path and serialize as absence. Grid carries optional
cell size and degree. IGA carries optional spacing and uniform or loaded
step grading. Store lengths in the model's length system. Use the same
route after reopening, through Solve and in scripts. Refuse unknown
methods, unavailable inputs and unsupported conditions. Never replace
a failed method with another.

This extension does not alter a native solid, a SolidCraft document or
a trivariate job format. Save the model separately when using this fork.
Stock FieldCraft may reject new fields. Result persistence, changes to
the installed desktop, and a submission upstream remain separate decisions.
