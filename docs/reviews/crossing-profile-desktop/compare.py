"""Audit preserved opening and volume independently with FreeCAD/OCCT.

Run in a Python environment with FreeCAD and Part available. INPUT.step is
the original pocketed solid displayed in SolidCraft. The STEP is read as-is.
"""
import FreeCAD
import Part
import argparse
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--candidate-a", type=Path, help="the displayed native STEP after case A")
    parser.add_argument("--candidate-b", type=Path, help="the displayed native STEP after case B")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    source = Part.read(str(args.source))
    source_volume = 331.28227036647536  # Independent SMLib on the saved input.
    rows = []
    for case, half_width in (("A", 3/5), ("B", 1/2)):
        width = 2*half_width
        cutter = Part.makeBox(4, width, .75, FreeCAD.Vector(0, 4-half_width, 3.5))
        result = source.cut(cutter)
        assert len(result.Solids) == 1 and result.isValid() and result.isClosed()
        # A horizontal disk segment swept for the last half mm (above floor).
        overlap = .5 * (half_width * math.sqrt(1-half_width**2) + math.asin(half_width))
        expected = source_volume - (4*width*.75-overlap)
        # Compare actual material over the whole opening, including its fillet.
        guard = Part.makeBox(10,10,2,FreeCAD.Vector(-1,-1,4.5))
        old_band = source.common(guard)
        new_band = result.common(guard)
        lost = old_band.cut(new_band)
        added = new_band.cut(old_band)
        assert old_band.Solids and new_band.Solids
        assert not lost.Solids and not added.Solids
        result.exportStep(str(args.output/f"{case}-occt.step"))
        rows.append(dict(case=case, half_width_mm=half_width,
                         analytic_remaining_mm3=expected, analytic_removed_mm3=source_volume-expected,
                         guard_from_z_mm=4.5, guard_symmetric_difference_solids=[len(lost.Solids),len(added.Solids)],
                         solid_count=len(result.Solids), valid=result.isValid(), closed=result.isClosed()))
        candidate_file = args.candidate_a if case == "A" else args.candidate_b
        if candidate_file:
            candidate = Part.read(str(candidate_file))
            assert candidate.isValid() and candidate.isClosed() and len(candidate.Solids) == 1
            candidate_band = candidate.common(guard)
            assert candidate_band.Solids
            assert not old_band.cut(candidate_band).Solids
            assert not candidate_band.cut(old_band).Solids
            extra = candidate.cut(result)
            missing = result.cut(candidate)
            rows[-1]["candidate"] = {
                "file": candidate_file.name, "solids": len(candidate.Solids),
                "valid": candidate.isValid(), "closed": candidate.isClosed(),
                "extra_components": len(extra.Solids), "missing_components": len(missing.Solids),
                "extra_material_mm3": sum(s.Volume for s in extra.Solids),
                "missing_material_mm3": sum(s.Volume for s in missing.Solids),
            }
    (args.output/"occt.json").write_text(json.dumps(rows,indent=2))


if __name__ == "__main__":
    main()
