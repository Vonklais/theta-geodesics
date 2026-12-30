"""Replay the GeographicLib 2.8 columns of Tables 3 and 5."""
import argparse
import csv
import io
import math
import subprocess
import sys
import zipfile
from collections import defaultdict
from decimal import Decimal as D, localcontext
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from direct.check import load, read, require
from inverse.check import TABLE5, INPUTS, error


def unit(v):
    length = sum(t*t for t in v).sqrt()
    return tuple(t/length for t in v)


def cartesian(axes, angles):
    # The paper's (X1,X2,X3) correspond to GeographicLib's (Z,Y,X).
    a, b, c = axes
    sb, cb = unit(angles[:2])
    so, co = unit(angles[2:4])
    sa, ca = unit(angles[4:])
    k = (b*b - a*a)/(c*c - a*a)
    u, v = (k + (1-k)*so**2).sqrt(), (1-k*sb**2).sqrt()
    x = (a*sb*u, b*cb*so, c*co*v)
    north = unit((a*cb*u, -b*sb*so, -c*co*k*cb*sb/v))
    east = unit((a*sb*(1-k)*so*co/u, b*cb*co, -c*so*v))
    return x + tuple(ca*n + sa*e for n, e in zip(north, east))


def to_angles(axes, point):
    # Radial projection and stable distances from the middle squared axis.
    a, b, c = axes
    al, be = b*b-a*a, c*c-b*b
    u = unit(tuple(x/t for x, t in zip(point, axes)))
    x, y, z = (t*t for t in u)
    q, r = be*(x+y)-al*(y+z), al*be*y
    h = (q*q + 4*r).sqrt()
    if q >= 0:
        d2 = (h+q)/2
        d1 = r/d2 if d2 else D(0)
    else:
        d1 = (h-q)/2
        d2 = r/d1
    return (((al+be)*x/(al+d2)).sqrt().copy_sign(u[0]), (d1/al).sqrt(),
            (d2/be).sqrt().copy_sign(u[1]), ((al+be)*z/(be+d1)).sqrt().copy_sign(u[2]))


def run(exe, requests):
    process = subprocess.run([exe], input="\n".join(requests)+"\n", text=True,
                             stdout=subprocess.PIPE, check=True)
    return process.stdout.splitlines()


def direct(exe, strict):
    groups = load()
    with zipfile.ZipFile(HERE / "angular.zip") as archive, archive.open("angular.csv") as f:
        reader = csv.reader(io.TextIOWrapper(f, encoding="ascii"))
        require(next(reader) == "id X1 X2 X3 V1 V2 V3".split(), "invalid reference header")
        refs = {r[0]: tuple(map(D, r[1:])) for r in reader}
    require(len(refs) == 6656, "incomplete angular reference archive")
    keys = "a1 a2 a3 geo_sin_beta geo_cos_beta geo_sin_omega geo_cos_omega geo_sin_alpha geo_cos_alpha s".split()
    print("Table 3    k/n   missing   median Ex   max Ex   median Ev")
    for t in read(HERE.parent / "direct/table3.csv"):
        if t["method"] != "karney":
            continue
        name = t["set"]
        rows = groups[name]
        requests = ["D " + " ".join(r[k] for k in keys) for r in rows]
        ex, ev = [], []
        for r, line in zip(rows, run(exe, requests), strict=True):
            if line == "iteration_limit":
                require(name == "long", f"unexpected convergence failure at {r['id']}")
                continue
            ans = list(map(float, line.split()))
            require(len(ans) == 6 and all(map(math.isfinite, ans)), f"invalid result at {r['id']}")
            axes = tuple(D(float(r[k])) for k in keys[:3])
            state = cartesian(axes, tuple(map(D, ans)))
            diff = [u-v for u, v in zip(state, refs[r["id"]], strict=True)]
            ex.append(math.hypot(*diff[:3])/float(axes[2]))
            ev.append(math.hypot(*diff[3:]))
        k = sum(e <= 1e-8 for e in ex)
        require(ex and median(ex) < 1e-8 and median(ev) < 1e-8, f"invalid {name} median")
        metrics = median(ex), max(ex), median(ev)
        print(f"{name:9} {k}/{len(rows)}  {len(rows)-len(ex):4}", *(f"{v:.2e}" for v in metrics))
        if strict:
            expected = tuple(float(t[field]) for field in ("median_Ex", "max_Ex", "median_Ev"))
            require(k == int(t["k"]) and len(ex) == k and
                    tuple(float(f"{v:.3g}") for v in metrics) == expected, f"Table 3 differs in {name}")


def inverse(exe, strict):
    rows = read(INPUTS)
    refs = read(HERE.parent / "inverse/pairs.csv")
    keys = "a1 a2 a3 x1 x2 x3 y1 y2 y3".split()
    requests = []
    for row in rows:
        data = tuple(D(float(row[k])) for k in keys)
        a = data[:3]
        args = a + to_angles(a, data[3:6]) + to_angles(a, data[6:9])
        requests.append("I " + " ".join(repr(float(t)) for t in args))
    groups = defaultdict(list)
    for row, ref, line in zip(rows, refs, run(exe, requests), strict=True):
        ans = list(map(float, line.split()))
        require(len(ans) == 5 and all(map(math.isfinite, ans)), "invalid inverse response")
        name = row["set"]
        require(name == ref["set"] and int(ref["pair"]) == len(groups[name])+1, "wrong case order")
        es = error(ans[0], ref["s_ref"], row["a3"])
        groups[name].append(es)
        groups["all"].append(es)
    print("Table 5      n    median Es   max Es  above 1e-12")
    for name, (_, mid, _, high, _, count) in TABLE5.items():
        es = groups[name]
        require(len(es) == (7700 if name == "all" else 1100) and median(es) < 1e-12,
                f"invalid {name} sample")
        exceeded = sum(e > 1e-12 for e in es)
        print(f"{name:10} {len(es)}  {median(es):.2e}  {max(es):.2e}  {exceeded}")
        if strict:
            require((float(f"{median(es):.3g}"), float(f"{max(es):.3g}"), exceeded)
                    == (mid, high, count), f"Table 5 differs in {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--strict", action="store_true", help="require the published three-digit results")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 55
        direct(args.executable.resolve(), args.strict)
        inverse(args.executable.resolve(), args.strict)
