"""Recreate compact results from the unrounded JSON records. Retain all failed gates."""

from pathlib import Path
import json


def read(name):
    return json.loads(Path(name + ".json").read_text())


def values(d, idx):
    return max(d[k][idx] for k in ("tensor", "vm", "tangent"))


def global_errors(d):
    return max(d["energy_pct"], d["displacement_pct"], d.get("shelf_pct", 0))


def main():
    out = {}
    traces = read("transfer-traces")
    for case, ref in [
        ("step", "vary-p3-ref-0.025"),
        ("boss", "transfer-boss-ref-0.025"),
        ("end", "transfer-end-ref-0.7"),
    ]:
        fem = read(ref)
        stable = values(fem, 1) < 1 and global_errors(fem) < 0.5
        if case == "end":
            stable &= all(read(f"end-fem-{h}")["outside"] == 0 for h in (1, 0.7, 0.5))
        records = {}
        for mesh in ("8-6", "12-6", "12-9"):
            name = f"transfer-{case}-{mesh}"
            cfg = read(name)
            trace = traces[f"{case}-{cfg['local']}"]
            assert cfg["free"] == trace["rank"] and trace["coeff_max"] < 1e-8
            assert cfg["residual"] < 1e-8 and max(map(abs, cfg["balance"])) < 1e-6
            assert max(map(abs, cfg["moment"])) < 1e-5
            assert (
                abs(
                    cfg["volume"]
                    / dict(
                        step=858.584073464102,
                        boss=5098.601017720521,
                        end=990.584073464102,
                    )[case]
                    - 1
                )
                < 1e-7
            )
            d = read(name + ".report")
            rail = read(name + ".limits")
            assert rail["stations"] == 50
            local = max(values(d, 1), rail["versus_fem_contact_pct"])
            raw = values(d, 0) <= 2 and local <= 5 and global_errors(d) <= 0.5
            result = ("pass" if raw else "fail") if stable else "indeterminate"
            print(
                case,
                mesh,
                cfg["free"],
                round(values(d, 0), 4),
                round(local, 4),
                round(global_errors(d), 4),
                result,
            )
            records[mesh] = dict(
                solve=cfg, trace=trace, limits=rail, report=d, raw_pass=raw, result=result
            )
        a, b, c = [r["solve"] for r in records.values()]
        assert a["source"] == b["source"] == c["source"]
        assert b["field"]["2"]["L2_pct"] < a["field"]["2"]["L2_pct"]
        out[case] = dict(fem_change=fem, stable=stable, levels=records)
    out["supplement"] = read("graded-report")
    Path("transfer-summary.json").write_text(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
