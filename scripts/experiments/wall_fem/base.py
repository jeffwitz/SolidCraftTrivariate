from model import Model
from elasticity import assemble, solve
import sys

m = Model()
for q in map(int, sys.argv[1:]):
    assemble(m, q)
    for name in ["raw", "lift"]:
        solve(m, q, name)
