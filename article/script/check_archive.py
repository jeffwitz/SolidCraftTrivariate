"""Check manuscript transcription against frozen records, not another simulation."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import check_output

from verify_dois import entries

PAPER = Path(__file__).resolve().parents[1]
RESULTS = PAPER.parent / "docs/results"


def data(path):
    return json.loads((RESULTS / path).read_text())


def check_rows(text, label, rows):
    block = text.split("\\label{tab:" + label + "}", 1)[1].split("\\end{tabular", 1)[0]
    actual = [
        [v.strip() for v in line.split("&")[1:]]
        for line in re.findall(r"^([^\n]*&[^\n]*?)\\\\", block, re.M)
    ][1:]
    if actual != rows:
        raise ValueError(f"Table {label}: {actual} differs from archive: {rows}")
    print(f"{label}: {len(actual)} rows match")


def check_scores():
    first = data("recipe-field/metrics.json")
    last = data("recipe-turn-thb/metrics.json")
    report = data("recipe-cross-web/report.json")["after"]
    with gzip.open(RESULTS / "recipe-cross-web/after.jsonl.gz") as stream:
        digest = sha256(stream.read()).hexdigest()
    if not (digest == report["sha256"] == first["mesh"] == last["mesh"]):
        raise ValueError("Different geometry in pressure studies")
    text = (PAPER / "mechanics.tex").read_text()
    all_scores = first["reference"] | first["fitted"] | last["fitted"]
    uniform = first["hierarchy"]["uniform_free"] + [last["hierarchy"]["uniform_free"]]
    jumps = []
    for i, name in enumerate(["L0q6", "L1q4", "L2q6", "Tq6"]):
        s = all_scores[name]
        jumps.append(
            [
                f"{s['spans']:,}",
                f"{s['traction']['rms_mpa']:.5f}",
                f"{s['traction']['max_mpa']:.3f}",
                f"{s['free']:,}",
                f"{uniform[i]:,}",
            ]
        )
    check_rows(text, "jump", jumps)
    energies = []
    for name in ["P5", "P4", "q8", "host", "L0q6", "L1q4", "L2q6", "Tq4", "Tq6"]:
        s = all_scores[name]
        digits = 4 if name in first["reference"] else 5
        error = "---" if name == "P5" else f"{100 * s['energy_error']:.{digits}f}"
        energies.append([f"{s['free']:,}", f"{s['energy']:.6f}", error])
    # Historical timing scopes differ. Do not mix them into this comparison.
    checked = re.sub(
        r"&\s*(?:[0-9]+\.[0-9]+|---)\\\\",
        r"\\\\",
        text.split(r"\label{tab:energy}")[1].split(r"\end{tabular")[0],
    )
    check_rows(r"\label{tab:energy}" + checked, "energy", energies)
    rows = []
    for group in [all_scores, last["reserved"]]:
        for plane in range(2):
            for offset in range(2):
                rows.append(
                    [
                        f"{100 * group[k]['vm'][plane][offset]:.5f}"
                        for k in ["P4", "q8", "host", "L2q6", "Tq6"]
                    ]
                )
    check_rows(text, "norms", rows)


def check_travel():
    report = data("recipe-dirichlet/metrics.json")
    text = (PAPER / "travel.tex").read_text()
    immersed = data("native-offset-thb/metrics.json")["solves"]
    ref = report["ref"]
    rows = []
    for tag in ["Uref", "bulkYq9", "offsetYq9", "U4", "U6"]:
        if tag == "Uref":
            record = ref
        elif tag in immersed:
            record = immersed[tag]
        else:
            record = data(f"recipe-dirichlet/{tag}.json")
        reaction = record["reaction"]
        if isinstance(reaction, list):
            reaction = reaction[2]
        scores = report["profiles"][tag]["vm"]
        rows.append(
            [
                f"{record['free']:,}",
                f"{-reaction:,.3f}",
                "---"
                if tag == "Uref"
                else f"{100 * abs(reaction / ref['reaction'] - 1):.4f}",
                *[
                    "---" if tag == "Uref" else f"{100 * v:.4f}"
                    for pair in scores
                    for v in pair
                ],
            ]
        )
    check_rows(text, "travel", rows)
    partial = data("recipe-dirichlet/local.json")
    for name in ["U4", "U6", "P4", "local"]:
        d = data(f"recipe-dirichlet/{name}.json")
        if name != "P4" and (any(d["force"]) or d["target_mm"] != ref["d"]):
            raise ValueError(f"not a matched displacement test: {name}")
    if not 0 < partial["trace"]["selected"]["area"] < partial["area"]:
        raise ValueError("not a partial selection")


def check_sweeps():
    text = (PAPER / "sweeps.tex").read_text()
    run = data("cubic-axial/scores.json")
    rows = []
    for key in ("A0", "A1", "Ac", "As"):
        fields = [f"{run['P']['whole'][key]['free']:,}"]
        for group in ("band-layers", "band-adjacent"):
            for load in "PU":
                v = run[load]["fresh"][group]["results"][key]["N1"]["tensor"]
                fields.append(f"{100 * v:.3f}")
        rows.append(fields)
    check_rows(text, "axial", rows)
    for kind, group, variants, digits in [
        ("mixed-bezier", "straight", "HWMR", 3),
        ("transverse-mantle", "band-adjacent", ["As", "Ae"], 3),
    ]:
        scores = data(f"{kind}/scores.json")
        for load in "P" if kind == "mixed-bezier" else "PU":
            for k in variants:
                if kind == "mixed-bezier":
                    s = scores[load]["groups"][group]["graded"]["relative_to_fine"][k]
                else:
                    s = scores[load]["reserve"][group]["results"][k]["N1"]
                expected = f"{100 * s['tensor']:.{digits}f}"
                if expected not in text:
                    raise ValueError(f"{kind}/{load}/{k}: expected {expected}")
    rows = []
    for name in ("cylinder", "plate", "pocket"):
        for stage in ("primary", "reserve"):
            case = data(f"sweep-oracles/{name}-{stage}.json")
            if not (
                case["passed"]
                and case["energy_change"] <= 1.0e-4
                and all(all(case[q]["gates"].values()) for q in ["8", "12"])
            ):
                raise ValueError(f"Unqualified sweep {name}-{stage}")
            r = case["12"]
            if name == "cylinder":
                v, exp = f"{r['tensor_error']:.2e}".split("e")
                metric = rf"${v}\times10^{{{int(exp)}}}$ tensor"
            elif name == "plate":
                metric = rf"{100 * r['tensor_error']:.5f}\% tensor"
            else:
                metric = f"{r['reaction_force_n'][2]:.6f} N"
            rows.append(
                [
                    str(r["analysis_cells"]),
                    f"{r['free_dofs']:,}",
                    f"{r['cubic_c0_free']:,}",
                    f"{r['strain_energy_n_mm']:.8f}",
                    metric,
                ]
            )
    check_rows(text, "sweep", rows)
    archive = RESULTS / "sweep-oracles"
    with (archive / "SHA256SUMS").open() as manifest:
        for row in manifest:
            expected, path = row.split()
            if sha256((archive / path).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Changed data: {path}")


def check_links():
    sources = "\n".join(p.read_text() for p in PAPER.glob("*.tex"))
    names = re.findall(r"\\plate\{([^}]+)\}", sources)
    if sorted(names) != sorted(p.stem for p in (PAPER / "Figure").glob("*.pdf")):
        raise ValueError("Missing or unreferenced figure")
    urls = check_output(["pdfinfo", "-url", PAPER / "article.pdf"], text=True)
    links = set(re.findall(r"https://doi.org/(\S+)", urls))
    expected = {entry["doi"] for entry in entries().values()}
    if links != expected:
        raise ValueError(f"Check PDF DOI targets: {links ^ expected}")
    for path in re.findall(r"/blob/[a-f0-9]{40}/(\S+)", urls):
        if not (PAPER.parent / path).is_file():
            raise ValueError(f"Missing archive target: {path}")
    print(f"{len(names)} figure sources, {len(links)} distinct DOI targets in PDF")


if __name__ == "__main__":
    check_scores()
    check_travel()
    check_sweeps()
    check_links()
