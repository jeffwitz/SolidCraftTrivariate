# Stop: native wall pairs alone miss the projected ends

[Full test](../results/fitted-wall-thb.md). Both the unrefined physical
first-jet basis and the nested, truncated wall-pair extension miss the
service energy and profile gates. Rank, monotone work, order sensitivity and
native trace tests pass. The physical pilot covers both primary peaks, yet
new coefficients are restricted to swept pairs with an exposed v side.
At a projected turn, the neighboring material can instead have two internal
v sides. More levels of this hierarchy cannot change its zero extension
there. This does not isolate the cause of the global stiffness error.

Keep the immersed control for this load. Do not select cells by known probe
IDs or tune curvature thresholds. Option for a new independent study: close
the marked material region across the projected ends before truncation,
transmit first jets across adjacent strips as well as layers, and test that
basis support covers a material-side offset band without crossing voids.
Require a nonpolynomial turn oracle and check actual representable strains
before repeating a frozen service comparison. Owner choice: pursue that
multi-strip construction or stop at the current immersed solver.
