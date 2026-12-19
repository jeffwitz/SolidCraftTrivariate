# B peak ranking remains wrong on the sketch crossing

[Paired trial](../results/sketch-offset-crossing.md). Both the cut quadratic
and its two-band cubic enrichment overpredict the right-hand maximum on B.
The latter passes the amplitude but not the location gate. Both independent
FEM levels identify the left end. No change to the protocol or thresholds.
The right FEM local maximum is close to an authored join where the compact
enrichment and its gradient vanish. The bulk is still active there.

Options: keep immersed THB for this benchmark; separately test a smooth
physical field that crosses such a join on an independent geometry with
an analytic reference, then freeze a new comparison. If a fully fitted
solution is required, the additive trial cannot replace construction and
coverage checks for the intersection and remaining material transitions.
Owner: choose whether to pursue a cross-join hybrid trial or prioritize
fully fitted transitions. No production change is proposed.
