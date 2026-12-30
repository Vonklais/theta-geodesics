"""Recompute the signed reduced length and state for selected or all long arcs and returns."""

import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import gmpy2 as g

from quad import position

ARCHIVE = Path(__file__).resolve().parents[1] / "direct/arcs.zip"
SAMPLE = {"closed-0001", "closed-0035", "long-0001", "long-0032",
          "long-0216", "long-0424", "long-0460"}


def selected(full):
    with ZipFile(ARCHIVE) as archive, archive.open("arcs.csv") as data:
        rows = csv.DictReader(io.TextIOWrapper(data, encoding="utf-8", newline=""))
        for r in rows:
            if r["id"] in SAMPLE or (full and r["id"].startswith(("closed-", "long-"))):
                yield r


def check(row):
    def vector(prefix, cast):
        return tuple(cast(row[prefix + str(i)]) for i in (1, 2, 3))

    def dist(a, b):
        return g.sqrt(sum((p-q)**2 for p, q in zip(a, b)))

    # Decode the round-trip strings as binary64 before raising precision.
    axes, x, v = (vector(key, float) for key in ("a", "x", "v"))
    args = axes, x, v, float(row["s"])
    coarse = position(*args, bits=128, reduced=False)
    variation = position(*args, bits=200)
    fine = position(*args, bits=256)
    with g.context(g.get_context(), precision=256):
        a = axes[-1]
        errors = (dist(fine.X, vector("ref_X", g.mpfr)) / a,
                  dist(fine.V, vector("ref_V", g.mpfr)),
                  abs(fine.m - g.mpfr(row["ref_m"])) / a,
                  dist(coarse.X, fine.X) / a,
                  dist(coarse.V, fine.V),
                  abs(variation.m - fine.m) / a)
        if not all(g.is_finite(e) and e < g.mpfr("1e-18") for e in errors):
            raise ArithmeticError(f"{row['id']} failed: {errors}")
        return tuple(map(float, errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="check 56 returns and all 800 long arcs")
    args = parser.parse_args()
    errors = {}
    print("arc  Ex  Ev  Em  delta_X  delta_V  delta_m", flush=True)
    for r in selected(args.all):
        err = check(r)
        errors[r["id"]] = err
        if not args.all or len(errors) % 100 == 0:
            print(r["id"], *(f"{v:.2e}" for v in err), flush=True)
    expected = ({f"{group}-{j:04d}" for group, n in (("closed", 56), ("long", 800))
                 for j in range(1, n+1)} if args.all else SAMPLE)
    if errors.keys() != expected:
        raise ValueError("unexpected set of arc identifiers")
    print(f"max ({len(errors)} arcs)", *(f"{max(col):.2e}" for col in zip(*errors.values())))


if __name__ == "__main__":
    main()
