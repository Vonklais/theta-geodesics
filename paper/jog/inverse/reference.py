"""Re-solve selected Table 5 problems at 170 bits without changing any input files."""
import argparse
import sys
from pathlib import Path

from gmpy2 import mpfr

from check import AXES, HERE, INPUTS, XY, read

sys.path.insert(0, str(HERE.parents[1] / "article/checks"))
from ref import setprec
from refinv import RefInv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="solve all 7,700 pairs")
    args = parser.parse_args()
    setprec(170)
    count = 0
    worst = mpfr(0)
    for x, r in zip(read(INPUTS), read(HERE / "pairs.csv"), strict=True):
        if not args.all and int(r["pair"]) not in (1, 456, 1100):
            continue
        axes = [mpfr(float(x[k])) for k in AXES]
        points = [mpfr(float(x[k])) for k in XY]
        sol = RefInv([a*a for a in axes], points[:3], points[3:], 170)
        es = abs(sol.s - mpfr(r["s_ref"])) / axes[-1]
        if x["set"] != r["set"] or not es < mpfr("1e-25"):
            raise ValueError(f"{x['set']} pair {r['pair']} disagrees with reference, Es={es}")
        worst = max(worst, es)
        count += 1
    if count != (7700 if args.all else 21):
        raise ValueError("unexpected number of pairs")
    print(f"170-bit stationary action, {count} pairs, maximum length discrepancy {float(worst):.3g}")


if __name__ == "__main__":
    main()
