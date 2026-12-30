"""Verify the double-double Taylor integrator against the archived Cartesian states."""
import argparse
import math
import subprocess
from pathlib import Path
from statistics import median

from direct.check import HERE, INPUTS, errors, load, load_shapes


def extrapolate(executable, groups):
    print("Bulirsch-Stoer, tol=1e-15. All returned results enter the statistics.")
    for mode, name in (("--bs", "closed"), ("--project", "closed"), ("--bs", "main"), ("--bs", "near")):
        rows = groups[name]
        requests = "".join(" ".join(r[k] for k in INPUTS) + "\n" for r in rows)
        run = subprocess.run([executable.resolve(), mode], input=requests, text=True,
                             stdout=subprocess.PIPE, check=True)
        measured = []
        for r, line in zip(rows, run.stdout.splitlines(), strict=True):
            state = list(map(float, line.split()))
            if len(state) != 7 or not all(map(math.isfinite, state)) or state[-1] <= 0:
                raise ValueError(f"{r['id']} invalid extrapolation result")
            measured.append(errors(r, state[:6])[:2])
        x, v = zip(*measured)
        print(f"{mode:10} {name:7} {sum(e <= 1e-8 for e in x)}/{len(rows)} "
              f"median Ex {median(x):.3g}, max Ex {max(x):.3g}, median Ev {median(v):.3g}")
        if not (median(x) < 1e-8 and median(v) < 1e-8):
            raise ValueError("large median error in extrapolation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--all", action="store_true", help="all 6,288 short and intermediate arcs including meridians")
    parser.add_argument("--bs", action="store_true", help="also replay the Table 3 extrapolation runs")
    args = parser.parse_args()
    groups = {**load(), **load_shapes(HERE / "shapes.zip")}
    for name in ("main", "near", "umb", "extra", "meridian", "pole"):
        rows = groups[name]
        if not args.all and name not in ("extra", "meridian", "pole"):
            # Include both sides of D2, plus every recorded wrong sign of m.
            rows = [r for i, r in enumerate(rows)
                    if i % 197 == 0 or float(r["m"]) * float(r["ref_m"]) < 0]
        requests = "".join(" ".join(r[k] for k in INPUTS) + "\n" for r in rows)
        run = subprocess.run([args.executable.resolve()], input=requests, text=True,
                             stdout=subprocess.PIPE, check=True)
        measured = []
        for r, line in zip(rows, run.stdout.splitlines(), strict=True):
            state = list(map(float, line.split()))
            if len(state) != 9 or not state[8] > 0:
                raise ValueError(f"{r['id']} invalid Taylor result")
            e = errors(r, state[:7])
            # The public API returns binary64. For large Jacobi fields
            # (|m| > 10^6 on some arcs) even half an ulp can exceed 1e-12*a3.
            rounding = math.ulp(float(r["ref_m"])) / float(r["a3"])
            if not (e[0] < 1e-12 and e[1] < 1e-12 and e[2] < 1e-12 + rounding):
                raise ValueError(f"{r['id']} Taylor errors {e}")
            measured.append(e)
            if r["id"] == "extra-3":
                print(f"extra-3   m = {state[6]:.15g}")
        print(f"{name:6} {len(rows):4} max Ex, Ev, Em", *(f"{max(col):.3g}" for col in zip(*measured)))
    if args.bs:
        extrapolate(args.executable, groups)


if __name__ == "__main__":
    main()
