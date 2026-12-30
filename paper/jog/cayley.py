"""Run the authors' side of Table 4 from Karney's original Geod3Test-v1.txt.

Usage: python paper/jog/cayley.py DRIVER Geod3Test-v1.txt
Requires gmpy2. For the archived summary and a small replay see inverse/check.py.
"""
import argparse
import hashlib
import math
import statistics
import subprocess
from functools import lru_cache
from itertools import islice
from pathlib import Path

import gmpy2 as g

SHA256 = "edc59c2d473d90c11b6376d53776f6f9a43b4cf041fb3e80a7bf229cd7c579d8"
R = g.mpfr


def sincos(degrees):
    # The tabulation uses exact quadrants, including at the coordinate seams.
    d = R(degrees)
    if d % 90 == 0:
        return ((0, 1), (1, 0), (0, -1), (-1, 0))[int(d / 90) % 4]
    return g.sin_cos(d * (g.const_pi() / 180))


def unit(v):
    r = g.sqrt(sum(x * x for x in v))
    return tuple(x / r for x in v)


@lru_cache(maxsize=66000)
def frame(b, o):
    # Reverse the Cartesian axis order used by GeographicLib. Keep the two
    # basis vectors in high precision when forming reference tangents.
    a, c = 1 / g.sqrt(2), g.sqrt(2)
    k, p = R(1) / 3, R(2) / 3
    sb, cb = sincos(b)
    so, co = sincos(o)
    z, t = g.sqrt(k + p * so**2), g.sqrt(p + k * cb**2)
    x = (a * sb * z, cb * so, c * co * t)
    if cb == 0 and so == 0:
        return x, (-a*g.sqrt(p)*sb, 0, c*g.sqrt(k)*co), (0, -co*sb, 0), True
    north = unit((a*cb*z, -sb*so, -c*co*k*cb*sb/t))
    east = unit((a*sb*p*so*co/z, cb*co, -c*so*t))
    return x, north, east, False


def tangent(b, o, sa, ca):
    _, north, east, umbilic = frame(b, o)
    if umbilic:
        sa, ca = 2*sa*ca, (ca-sa)*(ca+sa)
    return tuple(ca*n + sa*e for n, e in zip(north, east))


def direction_error(got, v, w):
    # Compare both tangents with the same branch.
    def distance(x, y):
        return g.sqrt(sum((a-b)**2 for a, b in zip(x, y)))
    return float(max(distance(got[3:6], v), distance(got[6:9], w)))


def evaluate(driver, path):
    axes = (1 / g.sqrt(2), R(1), g.sqrt(2))
    errors = {"Es": [], "Edir": [], "Em": []}
    azimuth_branches = mirrors = 0
    with path.open(encoding="ascii") as f:
        lines = enumerate(f, 1)
        while block := list(islice(lines, 10000)):
            requests, data = [], []
            for i, line in block:
                b, o, az, u, p, az2, s, m = line.split()[:8]
                b, o, u, p = map(int, (b, o, u, p))
                args = axes + frame(b, o)[0] + frame(u, p)[0]
                requests.append("I " + " ".join(repr(float(t)) for t in args))
                data.append((i, b, o, az, u, p, az2, R(s), R(m)))
            out = subprocess.run([driver], input="\n".join(requests)+"\n",
                                 text=True, stdout=subprocess.PIPE, check=True)
            for record, line in zip(data, out.stdout.splitlines(), strict=True):
                i, b, o, az, u, p, az2, s, m = record
                got = list(map(float, line.split()))
                if len(got) != 11 or got[-1] != 1 or not all(map(math.isfinite, got)):
                    raise ValueError(f"pair {i} failed: {line}")
                errors["Es"].append((float(abs(R(got[0])-s)/axes[-1]), i))
                errors["Em"].append((float(abs(R(got[1])-m)/axes[-1]), i))
                if i == 3:  # Opposite umbilics, infinitely many shortest arcs.
                    continue
                sa, ca = sincos(az)
                sb, cb = sincos(az2)
                v, w = tangent(b, o, sa, ca), tangent(u, p, sb, cb)
                err = direction_error(got, v, w)
                if b == -u and ca*cb < 0:
                    azimuth_branches += 1
                    alt = direction_error(got, tangent(b, o, sa, -ca), tangent(u, p, sb, -cb))
                    err = min(err, alt)
                elif b == -u and abs(b) == 90 and ca*cb > 0 and m != 0:
                    mirrors += 1
                    def reflect(t):
                        return t[0], -t[1], t[2]
                    err = min(err, direction_error(got, reflect(v), reflect(w)))
                errors["Edir"].append((err, i))
    if (len(errors["Es"]), azimuth_branches, mirrors) != (500000, 1622, 176):
        raise ValueError("unexpected number of pairs or alternative branches")
    print("error   pairs    median     maximum    worst ID    >1e-12")
    for name, rows in errors.items():
        worst, idx = max(rows)
        med = statistics.median(x for x, _ in rows)
        count = sum(x > 1e-12 for x, _ in rows)
        print(f"{name:6} {len(rows):6}  {med:.3e}  {worst:.3e}  {idx:8}   {count}")
    if max(errors["Es"])[0] > 1e-12:
        raise ValueError("length error exceeds 1e-12")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.data.read_bytes()).hexdigest() != SHA256:
        parser.error("expected the original Geod3Test-v1.txt from Zenodo, including its line endings")
    with g.context(precision=180):
        evaluate(args.driver.resolve(), args.data)
