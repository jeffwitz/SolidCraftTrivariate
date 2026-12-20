"""Full c / s solves with identical body, support, quadrature and SPD backend."""

from pathlib import Path
import sys
from axial_solve import run
from cubic import Cubic

if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), Path(sys.argv[3]), Cubic, ("c", "s"))
