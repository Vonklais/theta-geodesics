# -*- coding: utf-8 -*-
"""Figure 4, right part: S' along the three branches for two pairs of points, data/inverse_curve.json (mpmath)."""
import sys, math, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT/'checks'))
from mpmath import mp, mpf
from inv import Inv

D = (1., 4., 9.)
def point(a, b, signs): return [s*math.sqrt(D[i]*(D[i] - a)*(D[i] - b)/((D[i] - D[i-1])*(D[i] - D[i-2]))) for i, s in enumerate(signs)]
def grid(a, b, n):
    near = [2e-3*2000**(-i/24) for i in range(25)]
    return sorted([a + (b - a)*(i + 1)/(n + 1) for i in range(n)] + [a + 10*t for t in near] + [b - 10*t for t in near])
mp.dps = 20; x = point(3, 6, (-1, -1, -1)); out = {}
for k, y in (('y1', point(2.5, 7.6, (1, -1, 1))), ('y2', point(2.6, 8.4, (1, 1, -1)))):
    I = Inv(D, x, y); I.solve(); chi0 = float(I.thD); print(k, 'S = %.6f' % float(I.S), 'chi = %.6f' % float(I.th))
    out[k] = dict(chi0=chi0, root=float(I.th), same=bool(I.same), curve=[(t, float(I.evaluate(mpf(t))[1])/4) for t in grid(-chi0, math.pi - chi0, 258)])
json.dump(out, open(ROOT/'data'/'inverse_curve.json', 'w'))
