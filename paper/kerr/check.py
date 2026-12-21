"""Reproduce Table 5 from the two sweeps and check the eccentric cases."""
from collections import defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP, localcontext
import math
from pathlib import Path
from statistics import median

import mpmath as mp

METHODS = ("compact", "686", "0a3", "094", "111", "afd")


def rows(stem):
    path = Path(__file__).resolve().parent / "data" / (stem + ".csv")
    with path.open(encoding="ascii", newline="") as f:
        yield from csv.DictReader(f)


def measurements(stem):
    values = {}
    for row in rows(stem):
        key = row["method"], row["id"], int(row["j"])
        if key in values:
            raise ValueError(f"{stem} repeats {key}")
        values[key] = tuple(float(row[k]) for k in ("t", "r", "theta", "phi"))
    return values


def errors(values, reference, methods):
    scores = defaultdict(dict)
    for (m, name, j), (t, r, a, p) in values.items():
        key = name, j
        time, R, A, P = reference[key]
        if t != time:
            raise ValueError(f"Different time for {m} at {key}")
        # Preserve the measured binary64 inputs. Half-angles avoid subtracting
        # two nearly equal direction cosines.
        r, a, p = map(mp.mpf, (r, a, p))
        half = mp.sin((a-A)/2)**2 + mp.sin(a)*mp.sin(A)*mp.sin((p-P)/2)**2
        d = mp.sqrt((r-R)**2 + 4*r*R*half) / R
        sample = float(d), float(abs(r/R-1)), float(abs(p-P))
        if not all(map(math.isfinite, sample)):
            raise ValueError(f"Nonfinite error for {m} at {key}")
        scores[m][key] = sample
    assert set(scores) == set(methods)
    assert all(field.keys() == reference.keys() for field in scores.values())
    return scores


def timings(orbits):
    times = defaultdict(dict)
    for row in rows("times"):
        m, metric = row["method"], row["metric"]
        key = m, row["id"], metric
        trial = row["pass"], int(row["round"])
        n = int(row["repeats"])
        one = 24 if m in ("compact", "686", "0a3") else 2
        assert n == {"hot": 384, "one": one, "all": 2}[metric]
        assert trial not in times[key] and int(row["elapsed_ns"]) > 0
        # Some totals land exactly halfway between two printed tenths.
        times[key][trial] = Decimal(row["elapsed_ns"]) / n / 1000
    expected = {(side, k) for side in ("forward", "reverse") for k in range(12)}
    assert len(times) == len(METHODS)*len(orbits)*3
    assert all(t.keys() == expected for t in times.values())
    return {k: median(t.values()) for k, t in times.items()}


def table(reference, orbits):
    values = measurements("forward")
    assert values == measurements("reverse")
    for a, b in (("686", "0a3"), ("094", "111")):
        assert all(values[a, *key] == values[b, *key] for key in reference)

    scores = errors(values, reference, METHODS)
    times = timings(orbits)
    hot = {}
    result = []
    print("Table 5        median E   hot (us)   one (us)   all (us)")
    for m in METHODS:
        d = median(x[0] for x in scores[m].values())
        hot[m], one, total = [median(times[m, o, stage] for o in orbits)
                              for stage in ("hot", "one", "all")]
        result.append(f"{d:.2e} {hot[m]:.3f} {one:.1f} {total:.1f}")
        print(f"{m:12s}   {d:.2e}   {hot[m]:8.3f}   {one:8.1f}   {total:8.1f}")
    assert result == [
        "1.14e-14 1.752 38.0 267.5", "1.19e-12 27.357 25.1 3468.9",
        "1.19e-12 27.202 25.5 3484.9", "1.97e-13 8.643 491.0 1662.5",
        "1.97e-13 8.754 531.0 1701.0", "1.93e-13 10.307 604.3 2283.8",
    ]

    def by_orbit(m, o, field):
        return median(scores[m][o, j][field] for j in range(128))

    for m in METHODS[1:]:
        assert all(times["compact", o, "hot"] < times[m, o, "hot"] for o in orbits)
        assert all(by_orbit("compact", o, 0) < by_orbit(m, o, 0) for o in orbits)
    for m, count, ratio in (("686", 1528, "15.62"), ("094", 1488, "4.93")):
        wins = sum(scores["compact"][k][0] < scores[m][k][0] for k in reference)
        speed = f"{hot[m]/hot['compact']:.2f}"
        assert (wins, speed) == (count, ratio)
        print(f"compact vs {m}   smaller E at {wins}/1536 points, hot ratio {speed}")
    assert sum(by_orbit("094", o, 1) < by_orbit("compact", o, 1) for o in orbits) == 1
    for m, claim in (("compact", "6.91e-15"), ("686", "1.12e-12"), ("094", "1.67e-13")):
        angle = median(x[2] for x in scores[m].values())
        assert f"{angle:.2e}" == claim
        print(f"{m:12s}   median unwrapped azimuth error {angle:.2e} rad")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to retain verification checks")
    orbits = [r["id"] for r in rows("orbits")]
    test = {f"S{i}" for i in range(1, 6)}
    regular = set(orbits) - test
    assert len(orbits) == len(set(orbits)) == 17 and len(regular) == 12
    ref = {}
    for r in rows("reference"):
        key = r["id"], int(r["j"])
        assert key not in ref
        ref[key] = float(r["t"]), mp.mpf(r["r"]), mp.acos(mp.mpf(r["z"])), mp.mpf(r["phi"])
    assert ref.keys() == {(name, j) for name in orbits for j in range(128)}
    table({k: v for k, v in ref.items() if k[0] in regular}, regular)

    ecc = {k: v for k, v in ref.items() if k[0] in test}
    expected = {"compact": "2.27e-02", "compact1024": "3.03e-11", "afd": "4.91e-08"}
    scores = errors(measurements("ecc"), ecc, expected)
    for m, value in expected.items():
        key = max(ecc, key=lambda x: scores[m][x][0])
        peak = scores[m][key][0]
        assert f"{peak:.2e}" == value
        print(f"{m:12s}   maximum E on S1-S5 {peak:.2e} at {key[0]}, j={key[1]}")


if __name__ == "__main__":
    with mp.workdps(65), localcontext(rounding=ROUND_HALF_UP):
        main()
