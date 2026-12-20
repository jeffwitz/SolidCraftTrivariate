"""J2c readback regression: C4 cell 53 ends on the core, not on the top."""

from subprocess import check_output

from stock_round import EXE, cases, readback


def main():
    _, dims, ids = next(cases())

    def run(k):
        return check_output([EXE, *[str(x * k) for x in dims], *ids])

    a = run(1)
    cells = a.splitlines()[1:]
    assert cells[38].startswith(b"0 0 2 3 ") and cells[53].startswith(b"1 0 0 5 ")
    assert readback(a, dims, run(2).splitlines())["pairs"] > 0


if __name__ == "__main__":
    main()
