"""Recover Table 6 from the experiment's line medians and inverse histograms."""
import csv
import io
import math
import zipfile
from collections import defaultdict
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
DIRECT = {
    "prepare": (10.27, 24.90),
    "first1": (11.95, 29.37, 8.02),
    "first100": (12.17, 29.10, 907.2),
    "next": (1.42, 3.51),
}
INVERSE = {
    ("cayley", "angles"): (500000, 9.1, 184.3),
    ("cayley", "cartesian"): (498720, 8.9, 178.9),
    ("hard", "angles"): (7606, 8.1, 258.8),
    ("hard", "cartesian"): (7606, 9.9, 351.6),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rank(hist, n):
    for t, count in sorted(hist.items()):
        n -= count
        if n <= 0:
            return t
    raise ValueError("Missing timing rank")


def direct():
    groups = defaultdict(dict)
    with (HERE / "lines.csv").open(newline="", encoding="ascii") as f:
        for row in csv.DictReader(f):
            d = groups[row["stage"], row["method"]]
            t = float(row["us"])
            require(math.isfinite(t) and t > 0 and int(row["id"]) not in d, row)
            d[int(row["id"])] = t
    require(len(groups) == 10, "Unexpected direct timing groups")
    for stage, expected in DIRECT.items():
        result = []
        for method in ("ours", "karney", "GBS")[:len(expected)]:
            data = groups[stage, method]
            require(set(data) == set(range(1, 201)), (stage, method))
            result.append(round(median(data.values()), 2))
        require(tuple(result) == expected, (stage, result))
        print(f"{stage:20}    200", *result)


def inverse():
    groups = defaultdict(dict)
    with zipfile.ZipFile(HERE / "inverse.zip") as archive, archive.open("histogram.csv") as f:
        for row in csv.DictReader(io.TextIOWrapper(f, encoding="ascii", newline="")):
            d = groups[row["set"], row["input"], row["method"]]
            t, count = float(row["us"]), int(row["count"])
            require(math.isfinite(t) and t >= 0 and t not in d and count > 0, row)
            d[t] = count
    require(len(groups) == 8, "Unexpected inverse timing groups")
    for key, (n, ours, karney) in INVERSE.items():
        result = []
        for method in ("ours", "karney"):
            hist = groups[key + (method,)]
            require(sum(hist.values()) == n, (key, method))
            mid = (rank(hist, (n+1)//2) + rank(hist, n//2+1)) / 2
            result.append(round(mid, 1))
        require(result == [ours, karney], (key, result))
        print(f"{' '.join(key):20} {n:6}", *result)
    p95 = [rank(groups["cayley", "angles", method], 475000) for method in ("ours", "karney")]
    require(p95 == [24.6, 882.0], p95)
    print("Cayley, given angles, 95th percentiles (us)", *p95)


if __name__ == "__main__":
    print("Table 6 (microseconds)    n  ours  Karney  Bulirsch-Stoer")
    direct()
    inverse()
