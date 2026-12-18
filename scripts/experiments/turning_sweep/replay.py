"""Private diagnostic export. Validate in a temporary directory before publishing."""

from fractions import Fraction
from pathlib import Path
import sys
import tempfile

from certify import check
from fan import emit


def run(source, output, h=Fraction(1, 32)):
    if not __debug__:
        raise RuntimeError("Assertions required")
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        trial = Path(tmp) / "candidate.data"
        emit(source, trial, h)
        check(source, trial, h)
        trial.replace(output)


if __name__ == "__main__":
    folder, destination = map(Path, sys.argv[1:3])
    h = Fraction(sys.argv[3]) if len(sys.argv) == 4 else Fraction(1, 32)
    destination.mkdir(parents=True, exist_ok=False)
    for suffix in ("", "plain"):
        run(folder / f"bridge{suffix}.final.data", destination / f"fan{suffix}.data", h)
