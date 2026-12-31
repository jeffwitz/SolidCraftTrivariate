"""Two exports whose homogeneous weights used to exceed the i128 grid."""

from pathlib import Path
import sys

from replay import transform
from guided import compare, read


if __name__ == "__main__":
    for angle in (17, 121):
        drawing = Path(__file__).parent / "guided" / f"link2rational_{angle}.json"
        for frame in ((0,), (90, 8, 41, 2), (-90, -15, 23, 3)):
            print(angle, frame, flush=True)
            compare(sys.argv[1], transform(read(drawing), *frame), 4, False)
