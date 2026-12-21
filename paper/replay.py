"""Run T and H on the archived inputs and check the returned Cartesian states."""

import argparse
import csv
import hashlib
import math
import subprocess
from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from pathlib import Path
from statistics import median
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
METHOD = {"1727": "T", "3775": "H"}


def requests(data, group):
    lines = iter(data.read(group + "/inputs.txt").decode("ascii").splitlines())
    text, axes = [], {}
    for header in lines:
        if not header:
            continue
        name, n, _, _, c, *_ = header.split()
        lengths = [next(lines) for _ in range(int(n))]
        if group == "closed" and not name.endswith(("_near", "_interior", "_far")):
            continue
        text.extend([header, *lengths])
        for i in range(len(lengths)):
            axes[name, i] = D(c)
    return "\n".join(text) + "\n", axes


def references(data, group):
    def read(name):
        return csv.DictReader(data.read(group + "/" + name).decode("ascii").splitlines())

    def state(row):
        return [D(row[k]) for k in ("x", "y", "z", "vx", "vy", "vz")]

    if group != "closed":
        return {(r["name"], int(r["index"])): state(r) for r in read("reference.csv")}
    ref = {(r["group"], int(r["index"])): state(r) for r in read("interior.csv")}
    index = Counter()
    for r in read("targets.csv"):
        key = r["group"]
        if r["grid"] in ("near", "far"):
            ref[key, index[key]] = state(r)
            index[key] += 1
    return ref


def machine(s, bits):
    # Recover the binary value before subtracting the high-precision reference.
    x = D(s)
    if bits == 53:
        return D(float(x))
    if not x:
        return x
    e = math.frexp(float(x))[1]
    if abs(x) < D(2) ** (e - 1):
        e -= 1
    step = D(2) ** (e - bits)
    return (x / step).to_integral_value() * step


def subset(group, name, i):
    if group == "closed":
        return name.rsplit("_", 1)[1]
    if group == "stress":
        return group
    return group if i < 8 else group + "-long"


def replay(data, exe, group, strict):
    text, axes = requests(data, group)
    ref = references(data, group)
    if ref.keys() != axes.keys():
        raise ValueError(f"{group}: inputs and reference keys differ")
    out = subprocess.run([exe], input=text, text=True, capture_output=True)
    if out.returncode:
        raise SystemExit(f"{exe} failed on {group}\n{out.stderr}")
    pending = {(method, name, i) for method in METHOD for name, i in axes}
    errors, missed = defaultdict(list), Counter()
    digest = hashlib.sha256()
    precision = None
    for row in csv.reader(out.stdout.splitlines()):
        tag, p, name, method, index, *values = row
        bits = int(p)
        if tag != "value" or bits not in (53, 143) or precision not in (None, bits):
            raise ValueError(f"unexpected record {row}")
        precision = bits
        i = int(index)
        pending.remove((method, name, i))
        key = subset(group, name, i), METHOD[method]
        if len(values) == 1 and values[0].startswith("ERROR "):
            if group != "stress":
                raise ValueError(f"{name}[{i}] {values[0]}")
            missed[key] += 1
            row[-1] = "ERROR"
        else:
            if len(values) != 6:
                raise ValueError(f"{name}[{i}] expected six components")
            diff = [(machine(x, bits) - y)**2 for x, y in zip(values, ref[name, i])]
            ex = float(sum(diff[:3]).sqrt() / axes[name, i])
            ev = float(sum(diff[3:]).sqrt())
            if not math.isfinite(ex + ev):
                raise ValueError(f"{name}[{i}] nonfinite error")
            errors[key].append((ex, ev))
        digest.update((",".join(row) + "\n").encode("ascii"))
    if pending:
        raise ValueError(f"{len(pending)} answers missing")
    label = f"{group}{precision}"
    records = (ROOT / "baseline.sha256").read_text().splitlines()
    expected = {key: sha for sha, key in map(str.split, records)}
    match = digest.hexdigest() == expected[label]
    print(f"{label}  original output: {'match' if match else 'differs'}")
    for key in sorted(errors.keys() | missed.keys()):
        series, method = key
        pairs = errors[key]
        if not pairs:
            raise ValueError(f"{key} no successful queries")
        x, v = zip(*pairs)
        print(f"  {series:10} {method} {len(x):4} ok {missed[key]:2} failed  "
              f"median Ex {median(x):.3g}  max Ex {max(x):.3g}  median Ev {median(v):.3g}")
        # A portable check on regular arcs. Very long and near-singular arcs are diagnostics.
        if series in ("old", "fresh", "near", "interior"):
            if max(max(x), max(v)) > 2**(1-precision) * 2**18:
                raise ValueError(f"{key} regular-arc error exceeds regression tolerance")
    if strict and not match:
        raise ValueError(f"{label}: different output from the original MSVC build")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="path to replay53 or replay143")
    parser.add_argument("--strict", action="store_true", help="require the MSVC output fingerprint")
    args = parser.parse_args()
    with ZipFile(ROOT / "jacobi/data.zip") as data, localcontext() as ctx:
        ctx.prec = 119
        for group in ("old", "fresh", "closed", "stress"):
            replay(data, args.executable.resolve(strict=True), group, args.strict)


if __name__ == "__main__":
    main()
