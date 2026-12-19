"""Run from the depth subdirectory after depth.py and the transverse runs."""

import sys
import forms
import couple
import solve
from depth import stage
from material_intervals import inputs


if __name__ == "__main__":
    s = stage(inputs()[0])
    q = int(sys.argv[1])
    forms.build(q, s)
    couple.build(q, s)
    solve.solve(q, s)
