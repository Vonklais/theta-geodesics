"""Verify Section 6.2 from recorded samples and optionally run a compiled driver."""

import argparse
import csv
import io
import math
import subprocess
import zipfile
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median, quantiles

HERE = Path(__file__).resolve().parent
INPUTS = "a1 a2 a3 x1 x2 x3 v1 v2 v3 s".split()
OUTPUTS = "X1 X2 X3 V1 V2 V3 m".split()
SIZES = dict(closed=56, main=1600, long=800, near=4200, umb=160, extra=8)
SHAPE_SIZES = dict(obl=600, pro=600, flat=1188, revolution=240, meridian=160,
                   pole=160, plane=160, turning=160)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def errors(row, state):
    # Subtract before converting to binary64. Rounding both positions first
    # would alter the reported errors at the scale of one ulp.
    d = [float(Decimal.from_float(x) - Decimal(row["ref_" + k]))
         for k, x in zip(OUTPUTS, state)]
    a = float(row["a3"])
    ex, ev = math.hypot(*d[:3]) / a, math.hypot(*d[3:6])
    if len(d) == 6:  # The extrapolation comparator returns only X and V.
        return ex, ev
    return ex, ev, abs(d[6]) / a


def load_shapes(path):
    groups = defaultdict(list)
    with zipfile.ZipFile(path) as z, z.open("shapes.csv") as data:
        for r in csv.DictReader(io.TextIOWrapper(data, encoding="ascii", newline="")):
            groups[r["id"].split("-")[0]].append(r)
    require({k: len(v) for k, v in groups.items()} == SHAPE_SIZES, "Unexpected shape samples")
    return groups


def load():
    groups = defaultdict(list)
    with zipfile.ZipFile(HERE / "arcs.zip") as z, z.open("arcs.csv") as data:
        for r in csv.DictReader(io.TextIOWrapper(data, encoding="ascii", newline="")):
            state = [float(r[k]) for k in OUTPUTS]
            r["theta_Ex"], r["theta_Ev"], r["theta_Em"] = errors(r, state)
            groups[r["id"].split("-")[0]].append(r)
    require({k: len(v) for k, v in groups.items()} == SIZES, "Unexpected sample sizes")
    for key, rows in groups.items():
        require(len({r["id"] for r in rows}) == len(rows), f"Duplicate IDs in {key}")
    return groups


def check_row(expected, digits, **values):
    for name, value in values.items():
        got = float(format(value, f".{digits}g")) if isinstance(value, float) else value
        require(got == float(expected[name]), f"{name} = {got}, expected {expected}")


def column(rows, key):
    return [float(r[key]) for r in rows]


def table3(groups):
    print("Table 3                 k / n      median Ex      max Ex    median Ev")
    table = read(HERE / "table3.csv")
    require(len(table) == 12, "Incomplete Table 3")
    for t in table:
        rows, method = groups[t["set"]], t["method"]
        valid = [r for r in rows if r.get(method + "_status") != "iteration_limit"]
        missing = 109 if t["set"] == "long" and method == "karney" else 0
        require(len(valid) == len(rows) - missing, f"Unexpected missing answers in {t}")
        ex, ev = column(valid, method + "_Ex"), column(valid, method + "_Ev")
        k = sum(e <= 1e-8 for e in ex)
        check_row(t, 3, n=len(rows), k=k, median_Ex=median(ex), max_Ex=max(ex), median_Ev=median(ev))
        print(f"{t['set']:7} {method:10} {k:5} / {len(rows):4} "
              f" {median(ex):12.2e} {max(ex):11.2e} {median(ev):12.2e}")


def figures(groups):
    # Figure 5 pairs the two methods on the same returned arcs.
    paired = [r for r in groups["main"] + groups["long"] if r["karney_status"] == "ok"]
    fig5, fig6 = read(HERE / "figure5.csv"), read(HERE / "figure6.csv")
    require(len(fig5) == 24 and len(fig6) == 7, "Incomplete figure data")
    for t in fig5:
        lo, hi = float(t["log10_lo"]), float(t["log10_hi"])
        rows = [r for r in paired if 10**lo <= float(r["s"]) / float(r["a3"]) < 10**hi]
        q1, q2, q3 = quantiles(column(rows, t["method"] + "_Ex"), method="inclusive")
        offset = 0.05 if t["method"] == "theta" else -0.05
        check_row(t, 6, n=len(rows), marker=10**((lo + hi) / 2 + offset),
                  median_Ex=q2, down=q2 - q1, up=q3 - q2)
    print("Figure 5 verified on", len(paired), "paired arcs.")
    print("Figure 6   both   original Ex      dual Ex      auto Ex      auto Em")
    for t in fig6:
        rows = [r for r in groups["near"] if 10.0**-int(r["power"]) == float(t["delta_c"])]
        require(all(r["dual_status"] == "ok" for r in rows), "Unexpected dual series failure")
        both = [r for r in rows if r["original_status"] == r["dual_status"] == "ok"]
        a = median(column(both, "original_Ex"))
        b = median(column(both, "dual_Ex"))
        x = median(column(rows, "theta_Ex"))
        m = median(column(rows, "theta_Em"))
        check_row(t, 6, n_both=len(both), original_Ex=a, dual_Ex=b,
                  n_auto=len(rows), auto_Ex=x, auto_Em=m)
        print(f"{t['delta_c']:8} {len(both):6} {a:13.3g} {b:12.3g} {x:12.3g} {m:12.3g}")


def additional(groups):
    wins = sum(r["theta_Ex"] < float(r["karney_Ex"]) for r in groups["main"])
    require(wins == 1022, f"Unexpected paired comparison count {wins}")
    for key, mid, high in (("main", 4.21e-16, 1.90e-12), ("long", 2.82e-10, 8.81e-5)):
        em = column(groups[key], "theta_Em")
        check_row(dict(median=mid, maximum=high), 3, median=median(em), maximum=max(em))
        print(f"{key} Em median {median(em):.2e}, maximum {max(em):.2e}")
    near, umb, extra = groups["near"], groups["umb"], groups["extra"]
    signs = sum(float(r["m"]) * float(r["ref_m"]) < 0 for r in near)
    check_row(dict(signs=4, maximum=1.41), 3, signs=signs, maximum=max(column(near, "theta_Em")))
    # The 160 umbilic position comparisons use the exact start of Section 4.
    elliptic = [math.hypot(*(float(Decimal.from_float(float(r[k])) - Decimal(r["elliptic_" + k]))
                             for k in OUTPUTS[:3])) / float(r["a3"]) for r in umb]
    check_row(dict(maximum=1.27e-13, median=0.0421), 3,
              maximum=max(elliptic), median=median(column(umb, "theta_Em")))
    example = next(r for r in extra if r["id"] == "extra-3")
    check_row(dict(m=-6.28e38, Ex=8.89e-15), 3, m=float(example["m"]), Ex=example["theta_Ex"])
    check_row(dict(m=0.484336), 6, m=float(example["ref_m"]))
    require(max(column(extra, "theta_Ex")) < 4.9e-14, "Extra umbilic position error")
    print(f"Near D2, {signs} wrong signs of m. At extra-3, m = {float(example['m']):.3g}, "
          f"reference {float(example['ref_m']):.6g}.")

    data = HERE.parents[1] / "article" / "data"
    biaxial = read(data / "biaxial.csv")
    check_row(dict(Em=2.67e-7), 3, Em=max(column(biaxial, "m_error")))
    shrinking = [r for r in biaxial if ("+" in r["kind"]) == (r["family"] == "1")]
    flat = [r for r in read(data / "flat.csv") if r["series"] == "auto"]
    special = read(data / "special.csv")
    samples = [(biaxial, 1200, 4.88e-15), (shrinking, 600, 4.32e-15), (flat, 1188, 8.50e-15)]
    for kinds, n, high in [(("revolution",), 240, 4.70e-15),
                           (("meridian", "pole"), 320, 1.52e-15),
                           (("plane", "turning"), 320, 2.09e-15)]:
        samples.append(([r for r in special if r["kind"] in kinds], n, high))
    for rows, n, high in samples:
        check_row(dict(n=n, maximum=high), 3, n=len(rows), maximum=max(column(rows, "Ex")))
    print("Nearly equal axes, flattened ellipsoids and special starts verified.")


def replay(groups, driver):
    print("Live C++ results. Em is diagnostic near D2, at umbilics and on spheroid meridians.")
    for key, rows in groups.items():
        for force in ([0, 1, 2] if key == "near" else [0]):
            requests = "".join("D " + " ".join(r[k] for k in INPUTS) + f" {force}\n" for r in rows)
            run = subprocess.run([str(driver.resolve())], input=requests, text=True,
                                 stdout=subprocess.PIPE, check=True)
            lines = run.stdout.splitlines()
            require(len(lines) == len(rows), f"Unexpected row count for {key}")
            passed = []
            powers = set()
            for r, line in zip(rows, lines):
                result = line.split()
                require(len(result) >= 10, f"Incomplete driver output for {r['id']}")
                if force:
                    require(int(result[9]) == force - 1, f"Wrong series at {r['id']}")
                if result[8] == "0" and force == 1:
                    continue  # Original series can fail the phase tolerance here.
                require(result[8] == "1", f"Residual tolerance failed at {r['id']}, force {force}")
                # The limiting theta formula for m can be singular even when
                # X,V are accurate. MSVC may print NaN as "-nan(ind)".
                state = [float(t.partition("(")[0]) for t in result[:7]]
                ex, ev, em = errors(r, state)
                require(ex <= 1e-8 and ev <= 1e-8, f"{r['id']} Ex={ex} Ev={ev}")
                if key not in ("near", "umb", "extra", "meridian", "pole"):
                    limit = {"long": 1e-3, "pro": 1e-5, "obl": 1e-5}.get(key, 1e-8)
                    require(em <= limit, f"{r['id']} Em={em}")
                passed.append((ex, ev, em))
                if key == "near":
                    powers.add(r["power"])
            if key == "near":
                require(powers == {r["power"] for r in rows}, f"Missing delta_c level for {key}")
            x, v, m = zip(*passed)
            finite = [e for e in m if math.isfinite(e)]
            missing = len(m) - len(finite)
            warning = f", {missing} nonfinite m" if missing else ""
            print(f"{key:10} force {force}  {len(x):4}/{len(rows):4}  max Ex {max(x):.3g}  "
                  f"max Ev {max(v):.3g}  max finite Em {max(finite, default=math.nan):.3g}{warning}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", type=Path, help="path to the compiled article driver")
    parser.add_argument("--shapes", type=Path, default=HERE / "shapes.zip",
                        help="additional reference samples from prepare_shapes.py")
    args = parser.parse_args()
    samples = load()
    table3(samples)
    figures(samples)
    additional(samples)
    if args.driver:
        replay({**samples, **load_shapes(args.shapes)}, args.driver)
