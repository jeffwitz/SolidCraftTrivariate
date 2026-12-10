"""Sample two Q2 solutions on the same material points without interpatch smoothing."""
import argparse
import json
import subprocess
from math import hypot
import xml.etree.ElementTree as ET
from pathlib import Path


def add_derived_arrays(path, job):
    """Use physical tensor components in row-major order, without stress averaging."""
    doc = ET.parse(path)
    young = job["material"]["young_mpa"]
    nu = job["material"]["poisson"]
    for piece in doc.findall(".//Piece"):
        data = piece.find("PointData")
        def unpack(parent, name, size):
            values = list(map(float, parent.find(f"DataArray[@Name='{name}']").text.split()))
            return [values[i:i+size] for i in range(0, len(values), size)]
        def add(name, size, rows):
            node = ET.SubElement(data, "DataArray", type="Float64", Name=name,
                                 NumberOfComponents=str(size), format="ascii")
            node.text = "\n".join(" ".join(map(str, row)) for row in rows)
        u = unpack(data, "displacement_mm", 3)
        x = unpack(piece.find("Points"), "position_mm", 3)
        add("displacement_norm_mm", 1, ([hypot(*row)] for row in u))
        add("deformed_position_mm", 3, ([a+b for a,b in zip(pt,du)] for pt,du in zip(x,u)))
        def strains():
            for stress in unpack(data, "stress_mpa", 9):
                trace = sum(stress[::4])
                yield [((1+nu)*v - (nu*trace if k%4==0 else 0))/young
                       for k,v in enumerate(stress)]
        add("strain", 9, strains())
    doc.write(path, encoding="utf-8", xml_declaration=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("rust_result", "external_result", "manifest", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--cli", default="solidcraft-trivariate")
    parser.add_argument("--subdivisions", type=int, default=4)
    args = parser.parse_args()
    rust, external, manifest = (json.loads(p.read_text()) for p in
                               (args.rust_result, args.external_result, args.manifest))
    external_blocks = external["patch_displacements_mm"]
    cells = manifest["cells"]
    if len(cells) != len(external_blocks):
        raise ValueError("patch count mismatch")
    indexed = {cell["id"]: (cell, u) for cell, u in zip(cells, external_blocks)}
    if len(indexed) != len(cells) or set(indexed) != {b["id"] for b in rust["analysis_blocks"]}:
        raise ValueError("patch identity mismatch")
    values, difference, blocks = [], [], []
    for block in rust["analysis_blocks"]:
        cell, displacements = indexed[block["id"]]
        controls = block["controls"]
        if len(controls) != 27 or len(displacements) != 27 or len(cell["controls_homogeneous"]) != 27:
            raise ValueError("expected rational Q2 lattice")
        # A patch-wide homogeneous scale preserves geometry and basis weights.
        a, b = controls[0][3], cell["controls_homogeneous"][0][3]
        if any(x*b != y*a for p,q in zip(controls,cell["controls_homogeneous"]) for x,y in zip(p,q)):
            raise ValueError("incompatible control lattices")
        offset = len(values)//3
        blocks.append(dict(block, dofs=list(range(offset, offset+27))))
        for dof, u in zip(block["dofs"], displacements):
            if len(u) != 3:
                raise ValueError("expected three displacement components")
            values.extend(u)
            difference.extend(u[k]-rust["displacement_mm_xyz"][3*dof+k] for k in range(3))
    args.output.mkdir(parents=True, exist_ok=False)
    def export(name, result):
        subprocess.run([args.cli, "export-field-vtu", result, str(args.subdivisions),
                        args.output / (name+".vtu")], check=True)
        add_derived_arrays(args.output / (name+".vtu"), rust["job"])
    export("rust", args.rust_result)
    for name, coeffs in (("external",values), ("external-minus-rust",difference)):
        result = dict(schema=rust["schema"], analysis_blocks=blocks, scalar_dofs=len(coeffs)//3,
                      displacement_mm_xyz=coeffs, job=rust["job"])
        path = args.output / (name+".json")
        path.write_text(json.dumps(result))
        export(name, path)


if __name__ == "__main__":
    main()
