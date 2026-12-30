"""Rebuild shapes.zip from the original seeds and the special-start input file."""

import argparse
import csv
import io
import random
import sys
import zipfile
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from gmpy2 import mpfr, sqrt

from check import HERE, INPUTS, OUTPUTS, read

ARTICLE = HERE.parents[1] / "article"
sys.path.insert(0, str(ARTICLE / "checks"))
from ref import Ref, setprec
from run_near import make
from taylor import step_series


def jobs():
    # Keep the row order of biaxial.csv and the automatic block of flat.csv.
    for kind in ("obl", "pro"):
        for power in range(2, 15, 3):
            for family in (1, 2):
                for j in range(20):
                    yield kind, power, family, j
    for power in range(1, 7):
        for family in (1, 2):
            for j in range(33):
                yield "flat", power, family, j
    for row in read(ARTICLE / "data" / "special.csv"):
        if row["kind"] != "umbilic":  # Already in arcs.zip
            yield row


def special(args):
    """Apply the Taylor recurrence in MPFR to the rounded special starts."""
    setprec(110)
    d = [mpfr(a)**2 for a in args[:3]]
    x, v, rest = list(map(mpfr, args[3:6])), list(map(mpfr, args[6:9])), mpfr(args[9])
    norm = sqrt(sum(t*t / q for t, q in zip(x, d)))
    x = [t/norm for t in x]
    normal = [t/q for t, q in zip(x, d)]
    projection = sum(t*q for t, q in zip(v, normal)) / sum(q*q for q in normal)
    v = [t - projection*q for t, q in zip(v, normal)]
    speed = sqrt(sum(t*t for t in v))
    v = [t/speed for t in v]

    def evaluate(coeffs, h):
        y = mpfr(0)
        for t in reversed(coeffs):
            y = y*h + t
        return y

    m, dm = mpfr(0), mpfr(1)
    order = 43
    while rest > 0:
        X, V, M, U = step_series(d, x, v, [(m, dm)], order)
        top = max(max(abs(q[-1]), abs(q[-2])) for q in X + V + M + U)
        h = min(rest, (mpfr("1e-33") / top)**(mpfr(1)/order) if top else 1)
        x = [evaluate(q, h) for q in X]
        v = [evaluate(q, h) for q in V]
        m, dm = evaluate(M[0], h), evaluate(U[0], h)
        rest -= h
    return x + v + [m]


def solve(job):
    if isinstance(job, dict):
        args = [float(job[k]) for k in INPUTS]
        return [[job["kind"], *args, *map(str, special(args))]]

    # run_biaxial.py and run_flat.py use the same generator and three lengths.
    # Retain the velocity too, which was omitted from the original flat CSV.
    setprec(240)
    kind, power, family, _ = job
    rng = random.Random(zlib.crc32((" ".join(map(str, job))).encode()))
    eps = 10.0**(-power)
    axes = {"pro": (1., 1. + eps, 2.), "obl": (1., 2. - eps, 2.),
            "flat": (eps, 1., 2.)}[kind]
    d = [mpfr(a)**2 for a in axes]
    dc = (d[0] - d[1] if family == 1 else d[2] - d[1]) * mpfr(0.05 + 0.9 * rng.random())
    x, v = make(d, dc, rng)
    line = Ref(d, x, v, bits=240, dc=dc)
    rows = []
    for rel in (0.1, 1., 10.):
        s = rel * axes[2]
        X, V, m = line.position(s, True)
        rows.append([kind, *axes, *map(float, x + v), s,
                     *(format(t, ".35g") for t in [*X, *V, m])])
    return rows


def batches(workers):
    if workers == 1:
        yield from map(solve, jobs())
    else:
        with ProcessPoolExecutor(workers) as pool:
            yield from pool.map(solve, jobs(), chunksize=4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new ZIP file, e.g. build/shapes.zip")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new file to preserve existing results.")
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["id", *INPUTS, *("ref_" + k for k in OUTPUTS)])
    count = 0
    for batch in batches(args.workers):
        for kind, *values in batch:
            count += 1
            writer.writerow([f"{kind}-{count:04}", *values])
            if count % 300 == 0:
                print(f"Computed {count} arcs", flush=True)
    with zipfile.ZipFile(args.output, "x") as archive:
        archive.writestr(zipfile.ZipInfo("shapes.csv"), buffer.getvalue().encode("ascii"),
                         compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    print(f"Wrote {count} arcs to {args.output}")
