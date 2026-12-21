"""Recompute the statistics in section 9 from the recorded errors and timings."""

import csv
import math
from collections import defaultdict
from decimal import Decimal
from difflib import unified_diff
from io import StringIO
from pathlib import Path
from statistics import median
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent


def read(name):
    with ZipFile(ROOT / "data.zip") as data:
        return list(csv.DictReader(StringIO(data.read(name).decode("ascii"))))


def select(rows, **fields):
    return [r for r in rows if all(r[k] == str(v) for k, v in fields.items())]


def accuracy(rows, count, prefix=""):
    assert len(rows) == count
    x = [float(r[prefix + "Ex"]) for r in rows]
    v = [float(r[prefix + "Ev"]) for r in rows]
    return median(x), max(x), median(v)


def rounded(*values):
    return " ".join(f"{x:.3g}" for x in values)


def closed():
    rows = read("closed/errors.csv")
    dp = read("closed/dp.csv")
    near = select(rows, grid="near")

    yield "Table 1   bits method median_Ex max_Ex median_Ev"
    for m in ("DP14", "DPproj14"):
        full = select(dp, solver=m, half="0.0")
        yield f"53 {m} " + rounded(*accuracy(full, 56))
    for bits in (53, 143):
        for m in "KT":
            full = select(near, bits=bits, method=m, half="0.0")
            yield f"{bits} {m} " + rounded(*accuracy(full, 56))

    def pairs(records):
        return {(r["case"], r["n"], r["half"]): (float(r["Ex"]), float(r["Ev"]))
                for r in records}

    direct = pairs(select(near, bits=53, method="T"))
    karney = pairs(select(near, bits=53, method="K"))
    assert direct.keys() == karney.keys() and len(direct) == 112
    assert direct == pairs(select(near, bits=53, method="H"))
    for m in ("DP14", "DPproj14"):
        other = pairs(select(dp, solver=m))
        assert other.keys() == direct.keys()
        wins = sum(direct[k][0] < x and direct[k][1] < v for k, (x, v) in other.items())
        last = select(dp, solver=m, n=100, half="0.0")
        yield f"T smaller on both vs {m} {wins}/112   {m} median_Ex at n=100 " + rounded(accuracy(last, 8)[0])
    wins = sum(direct[k][0] < x for k, (x, _) in karney.items() if k[2] == "0.0")
    yield f"T smaller Ex at full returns vs K {wins}/56"
    yield "Half-turn median_Ex K T " + rounded(*(median(v[0] for k, v in d.items() if k[2] == "1.0")
                                                 for d in (karney, direct)))
    interior = select(rows, grid="interior", bits=53)
    k, t = [pairs(select(interior, method=m)) for m in "KT"]
    assert k.keys() == t.keys() and len(k) == 64
    wins = sum(t[i][0] < k[i][0] for i in k)
    yield f"Interior T smaller Ex {wins}/64   median_Ex K T " + rounded(
        median(x for x, _ in k.values()), median(x for x, _ in t.values()))

    far = select(read("closed/targets.csv"), case="E3_2_1", grid="far", n=10**18)
    a, b = [float(r["s"]) for r in far]
    assert a == b and Decimal(far[0]["s"]) != Decimal(far[1]["s"])
    yield f"Spacing at 10^18 periods {math.ulp(a):g}"


def open_arcs():
    errors = read("open_errors.csv")
    old = select(errors, sample="old")
    main = [r for r in old if int(r["index"]) < 8]
    yield "Table 2   bits method median_Ex max_Ex median_Ev"
    for bits in (53, 143):
        rows = select(main, bits=bits)
        for m in "KTH":
            yield f"{bits} {m} " + rounded(*accuracy(rows, 1600, m + "_"))
        assert all(r["changed_H_T"] == "0" for r in rows if int(r["index"]) >= 5)

    for bits in (53, 143):
        wins = [r for r in select(main, bits=bits) if float(r["T_Ex"]) < float(r["K_Ex"])]
        both = sum(float(r["T_Ev"]) < float(r["K_Ev"]) for r in wins)
        yield f"{bits} bits T smaller vs K (Ex, both) {len(wins)}/1600 {both}/1600"

    controls = read("old/controls.csv")
    yield "Table 3   method median_Ex max_Ex"
    for m in "PQA":
        yield m + " " + rounded(*accuracy(select(controls, method=m), 1600)[:2])
    for m in "TH":
        yield m + " " + rounded(*accuracy(select(main, bits=53), 1600, m + "_")[:2])
    yield "G max_Ex " + rounded(accuracy(select(controls, method="G"), 1600)[1])

    fresh = select(errors, sample="fresh", bits=53)
    yield "Fresh median_Ex K T H " + rounded(*(accuracy(fresh, 2560, m + "_")[0] for m in "KTH"))
    shapes = defaultdict(list)
    for r in fresh:
        shapes[r["line"][:3]].append(r)
    yield "Fresh shapes with smaller K median_Ex than T " + " ".join(
        name for name, group in sorted(shapes.items())
        if accuracy(group, 160, "K_")[0] < accuracy(group, 160, "T_")[0])

    for bits in (53, 143):
        long = [r for r in select(old, bits=bits) if int(r["index"]) >= 8]
        assert len(long) == 800 and all(r["T_Ex"] for r in long)
        common = [r for r in long if r["K_Ex"]]
        yield f"{bits} bits long arcs {len(common)}/800 paired median_Ex K T, all T " + rounded(
            *(median(float(r[k]) for r in common) for k in ("K_Ex", "T_Ex")),
            median(float(r["T_Ex"]) for r in long))


def timing():
    # The per-query fields have already been divided by the repetition counts.
    rounds = defaultdict(dict)
    for r in read("times.csv"):
        key = int(r["bits"]), r["stage"], r["candidate"], r["method"], r["line"]
        assert r["round"] not in rounds[key]
        rounds[key][r["round"]] = float(r["setup"]), float(r["point"])
    lines = defaultdict(dict)
    for (bits, order, candidate, method, name), six in rounds.items():
        assert len(six) == 6
        grid = name.split("_")[-1] if name.endswith(("_near", "_interior")) else "open"
        lines[bits, order, candidate, method, grid][name] = tuple(map(median, zip(*six.values())))

    yield "Table 4   bits pair setup_K setup_candidate point_K point_candidate (us)"
    for bits in (53, 143):
        for m in "TH":
            k, t = [lines[bits, "regular", m, alg, "open"] for alg in ("K", m)]
            assert k.keys() == t.keys() and len(k) == 200
            setup_k, setup_t, point_k, point_t = [
                median(v[i] for v in group.values()) for i in (0, 1) for group in (k, t)]
            if bits == 53:
                yield f"53 {m} {setup_k:.2f} {setup_t:.2f} {point_k:.3f} {point_t:.3f}"
            else:
                yield f"143 {m} {setup_k:.0f} {setup_t:.0f} {point_k:.1f} {point_t:.1f}"

    for bits in (53, 143):
        for order in ("regular", "reverse"):
            k, t = [lines[bits, order, "T", alg, "open"] for alg in "KT"]
            assert k.keys() == t.keys() and len(k) == 200
            yield f"{bits} bits {order} T faster {sum(t[n][1] < k[n][1] for n in t)}/200"
    batch = [median(s + 8*q for s, q in lines[53, "regular", pair, m, "open"].values())
             for pair, m in ("TK", "TT", "HH")]
    yield "Setup + 8 queries K(T pair) T H (us) " + " ".join(f"{t:.2f}" for t in batch)
    for grid in ("open", "near", "interior"):
        k, t = [median(q for _, q in lines[53, "regular", "T", m, grid].values()) for m in "KT"]
        yield f"{grid} point_K point_T ratio {k:.3f} {t:.3f} {k/t:.2f}"


def stress():
    rows = read("stress/errors.csv")
    for bits in (53, 143):
        for power in range(2, 15, 2):
            group = [r for r in select(rows, bits=bits) if int(r["line"][-2:]) == power]
            assert len(group) == 24
            common = [r for r in group if all(r[m + "_Ex"] for m in "KTW")]
            ok = [sum(bool(r[m + "_Ex"]) for r in group) for m in "KTW"]
            med = [median(float(r[m + "_Ex"]) for r in common) for m in "KTW"]
            yield bits, power, ok, len(common), med


def references():
    ref = {(r["name"], r["index"]): r for r in read("old/reference.csv")}
    assert len(ref) == 2400
    for name, n in (("refcheck", 2400), ("cartcheck", 200)):
        alt = read(f"old/{name}.csv")
        assert len(alt) == n
        delta = max(abs(Decimal(r[k]) - Decimal(ref[r["name"], r["index"]][k]))
                    for r in alt for k in ("x", "y", "z", "vx", "vy", "vz"))
        yield f"{name} max absolute component difference {delta:.3g}"


def report():
    yield from closed()
    yield from open_arcs()
    yield from timing()
    yield "Figure 5   bits power ok_K ok_T ok_W common median_Ex_K median_Ex_T median_Ex_W"
    for bits, power, ok, common, med in stress():
        yield " ".join(map(str, (bits, power, *ok, common, rounded(*med))))
    yield from references()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that the sample checks are enabled.")
    actual = list(report())
    print("\n".join(actual))
    expected = (ROOT / "results.txt").read_text(encoding="ascii").splitlines()
    if actual != expected:
        raise SystemExit("\n".join(unified_diff(expected, actual, "results.txt", "computed", lineterm="")))
