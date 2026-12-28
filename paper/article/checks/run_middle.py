# -*- coding: utf-8 -*-
"""Inverse problem when the first trial value of c is exactly or almost exactly D2.  Axes 1,2,3; x runs over 4096 points of the line
lambda1+lambda2=2 D2, y differs from x by the sign of X2 and, independently, by the signs of X1 and X3; both directions are solved.
The answer is checked by the direct problem and, for every 17th pair, by the 170-bit reference.   usage: run_middle.py   (writes data/middle.csv)"""
import csv, math
from concurrent.futures import ProcessPoolExecutor
from statistics import median
from gmpy2 import mpfr
from ref import setprec
from refinv import RefInv
from common import DATA, driver
AX = (1.0, 2.0, 3.0); N = 4096
def points():
    D = [a * a for a in AX]; al, be = D[1] - D[0], D[2] - D[1]
    for k in range(N):
        t = min(al, be) * (k + 0.5) / N; l1, l2 = D[1] - t, D[1] + t
        yield [math.sqrt(D[i] * abs((l1 - D[i]) * (l2 - D[i])) / (abs(D[(i + 1) % 3] - D[i]) * abs(D[(i + 2) % 3] - D[i]))) for i in range(3)]
def exact(job):
    x, y = job; setprec(170); I = RefInv([mpfr(a) ** 2 for a in AX], x, y, 170); return str(I.s), str(I.m)
def solve(pairs):
    line = lambda *v: ' '.join(repr(float(t)) for p in v for t in p)
    o = [l.split() for l in driver('I ' + line(AX, x, y) for x, y in pairs)]
    w = [l.split() for l in driver('D ' + line(AX, x) + ' ' + ' '.join(r[3:6] + r[:1]) + ' 0' if r[10] == '1' else 'D 1 2 3 1 0 0 0 1 0 0 0' for (x, y), r in zip(pairs, o))]
    return o, [math.dist([float(q) for q in p[:3]], y) / AX[2] if r[10] == '1' else math.inf for (x, y), r, p in zip(pairs, o, w)]
if __name__ == '__main__':
    P = [(x, s1, s3) for x in points() for s1 in (1, -1) for s3 in (1, -1)]; pairs = [(x, [s1 * x[0], -x[1], s3 * x[2]]) for x, s1, s3 in P]
    o, there = solve(pairs); q, back = solve([(y, x) for x, y in pairs]); n = len(pairs)
    print('pairs %d, without an answer %d and %d, miss above 1e-10: %d and %d, largest miss %.2e and %.2e of the largest semi-axis' % (n, sum(r[10] != '1' for r in o),
          sum(r[10] != '1' for r in q), sum(m > 1e-10 for m in there), sum(m > 1e-10 for m in back), max(there), max(back)))
    print('largest difference of the two lengths %.1e; evaluations of S\': mean %.2f, max %d' % (max(abs(float(a[0]) - float(b[0])) for a, b in zip(o, q)) / AX[2], sum(int(r[9]) for r in o) / n - 1, max(int(r[9]) for r in o) - 1))
    idx = list(range(0, n, 17))
    with ProcessPoolExecutor(10) as ex: R = dict(zip(idx, ex.map(exact, [pairs[i] for i in idx], chunksize=8)))
    setprec(170); err = {i: [float(abs(mpfr(float(o[i][k])) - mpfr(R[i][k]))) / AX[2] for k in (0, 1)] for i in idx}
    print('against the reference, %d pairs: length error median %.2e max %.2e; reduced length error median %.2e max %.2e' % (len(idx), *(f(e[k] for e in err.values()) for k in (0, 1) for f in (median, max))))
    with open(DATA / 'middle.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow('x1 x2 x3 sign1 sign3 length reduced_length c_minus_D2 miss miss_back evaluations length_error m_error'.split())
        for i, ((x, s1, s3), r, a, b) in enumerate(zip(P, o, there, back)):
            w.writerow([repr(t) for t in x] + [s1, s3] + r[:3] + ['%.2e' % a, '%.2e' % b, int(r[9]) - 1] + (['%.2e' % t for t in err[i]] if i in err else ['', '']))
