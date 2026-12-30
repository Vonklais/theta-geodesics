"""Rebuild Sec. 6.3 and optionally run the C++ inverse solver on the saved inputs."""

import argparse
import csv
import math
import subprocess
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "article/data/inverse.csv"
XY = "x1 x2 x3 y1 y2 y3".split()
AXES = "a1 a2 a3".split()
THRESHOLD = 1e-12

# Three significant digits, as printed in the paper. Values in the report
# below are calculated from the data, then compared with these targets.
TABLE4 = {
    ("Es", "ours"):     (1.22e-16, 1.00e-15, 112434, 0),
    ("Es", "karney"):   (1.81e-16, 8.10e-15, 53923, 0),
    ("Edir", "ours"):   (2.15e-16, 7.39e-12, 6363, 6),
    ("Edir", "karney"): (2.15e-16, 6.87e-13, 497449, 0),
    ("Em", "ours"):     (1.20e-16, 3.83e-10, 4153, 2),
}
TABLE5 = {
    "random":    (6.77e-17, 1.56e-16, 5.29e-16, 1.50e-15, 0, 0),
    "close":     (1.83e-17, 9.46e-17, 1.80e-16, 5.45e-14, 0, 0),
    "antipodal": (1.26e-16, 2.66e-16, 7.97e-16, 1.86e-15, 0, 0),
    "planes":    (6.73e-17, 1.62e-16, 5.29e-16, 9.52e-7, 0, 19),
    "umbilic":   (7.86e-17, 5.75e-16, 7.11e-16, 2.48e-12, 0, 1),
    "plane2":    (6.39e-17, 4.25e-16, 4.79e-16, 4.48e-3, 0, 74),
    "middle":    (2.18e-17, 1.52e-16, 2.23e-16, 4.16e-14, 0, 0),
    "all":       (5.28e-17, 2.00e-16, 7.97e-16, 4.48e-3, 0, 94),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def report(label, actual, expected):
    values = [f"{v:.2e}" if isinstance(v, float) else str(v) for v in actual]
    print(label, *values)
    require(tuple(map(float, values)) == expected, f"{label} differs from {expected}")


def above(values):
    return sum(v > THRESHOLD for v in values)


def cayley():
    print("Table 4: metric method n median max pair above")
    groups = defaultdict(list)
    for row in read(HERE / "cayley.csv"):
        groups[row["metric"], row["method"]].append(row)
    require(groups.keys() == TABLE4.keys(), "missing or unknown Cayley series")
    for key, expected in TABLE4.items():
        rows = groups[key]
        n = 499999 if key[0] == "Edir" else 500000
        ranks = sorted({1, (n + 1) // 2, n // 2 + 1, *range(n - 9, n + 1)})
        require([int(r["rank"]) for r in rows] == ranks and
                all(int(r["n"]) == n for r in rows), f"invalid ranks for {key}")
        values = [float(r["error"]) for r in rows]
        require(all(math.isfinite(v) and v >= 0 for v in values)
                and values == sorted(values) and values[-10] <= THRESHOLD,
                f"invalid or incomplete upper tail for {key}")
        report(f"{key[0]} {key[1]} {n}", (median(values[1:-10]), values[-1],
               int(rows[-1]["pair"]), above(values)), expected)


def error(value, ref, a3):
    # Decode the binary64 result exactly before subtracting the reference.
    # Rounding both arguments to double first erases sub-ulp differences.
    return float(abs(Decimal(float(value)) - Decimal(ref)) / Decimal(float(a3)))


def tangent_error(tangent, ref, prefix):
    differences = [Decimal(component) - Decimal(ref[f"{prefix}{i}"])
                   for i, component in enumerate(tangent, 1)]
    return math.hypot(*differences)


def seven_sets():
    inputs, results = read(INPUTS), read(HERE / "pairs.csv")
    require(len(inputs) == len(results) == 7700, "expected 7700 input and result rows")
    groups = defaultdict(list)
    for i, (x, r) in enumerate(zip(inputs, results), 1):
        group = groups[x["set"]]
        require(r["set"] == x["set"] and int(r["pair"]) == len(group) + 1 and
                float(r["s_ref"]) == float(x["length"]), f"input mismatch at row {i}")
        group.append(r)
        r.update({k: x[k] for k in AXES + XY})
    groups["all"] = results
    print("Table 5: set n median(ours Karney) max(ours Karney) above(ours Karney)")
    for name, expected in TABLE5.items():
        data = groups[name]
        require(len(data) == (7700 if name == "all" else 1100), f"wrong count for {name}")
        errors = [[error(r[k], r["s_ref"], r["a3"]) for r in data]
                  for k in ("s", "s_karney")]
        require(all(math.isfinite(v) for col in errors for v in col), f"nonfinite {name}")
        report(f"{name} {len(data)}", [f(col) for f in (median, max, above) for col in errors],
               expected)
    em = [error(r["m"], r["m_ref"], r["a3"]) for r in results]
    report("Em all: median max", (median(em), max(em)), (7.50e-17, 4.65e-14))
    for key, expected in (("dir_error", (1.84e-8, 500)), ("dir_error_karney", (1.27e-7, 563))):
        values = [float(r[key]) for r in groups["close"]]
        report(f"{key} close: max above", (max(values), above(values)), expected)
    return results


def replay(driver, pairs):
    cases = read(HERE / "cayley_cases.csv")
    require(len(cases) == 9, "expected nine Cayley examples")
    for r in cases:
        r.update(set="Cayley", a1="0.7071067811865476", a2="1", a3="1.4142135623730951")
    data = pairs + cases
    lines = ["I " + " ".join(r[k] for k in AXES + XY) for r in data]
    run = subprocess.run([str(driver.resolve())], input="\n".join(lines) + "\n",
                         text=True, stdout=subprocess.PIPE, check=True)
    answers = run.stdout.splitlines()
    require(len(answers) == len(data), f"driver returned {len(answers)} of {len(data)} rows")
    errors = defaultdict(list)
    for r, line in zip(data, answers):
        name = r["set"]
        label = f"{name}/{r['pair']}"
        v = list(map(float, line.split()))
        require(len(v) == 11 and v[-1] == 1 and all(map(math.isfinite, v)),
                f"{label} driver failed: {line}")
        es, em = [error(v[j], r[k], r["a3"]) for j, k in enumerate(("s_ref", "m_ref"))]
        require(es <= THRESHOLD, f"{label} Es={es}")
        require(em <= (1e-9 if name == "Cayley" else THRESHOLD), f"{label} Em={em}")
        row = [es, em]
        if name != "Cayley":
            # Compare both tangent vectors along the direction of travel.
            edir = max(tangent_error(v[3:6], r, "vx"), tangent_error(v[6:9], r, "vy"))
            require(edir <= (1e-7 if name == "close" else 1e-10), f"{label} Edir={edir}")
            row.append(edir)
        errors[name].append(row)
    print("Live inverse: set n max Es, Em, Edir (Cayley: Es, Em only)")
    for name, rows in errors.items():
        print(name, len(rows), *(f"{max(col):.3e}" for col in zip(*rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", type=Path, help="path to compiled article driver")
    args = parser.parse_args()
    cayley()
    pairs = seven_sets()
    if args.driver:
        replay(args.driver, pairs)
