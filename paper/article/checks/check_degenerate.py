# -*- coding: utf-8 -*-
"""Inverse problem between special points: ends of the axes, umbilic points, points of the principal ellipses.  The length is compared
with a high-precision solution for points shifted by 1e-18; then the direct problem is solved with the direction found."""
import itertools, math
from statistics import median
from concurrent.futures import ProcessPoolExecutor
from gmpy2 import mpfr
from ref import setprec
from refinv import RefInv
from common import driver
SHAPES = [(1., 2., 3.), (1., 1.2, 1.5), (1., 1.99, 2.), (1., 1.01, 2.)]
def points(ax):
    D = [a * a for a in ax]; P = [[s * ax[i] if j == i else 0. for j in range(3)] for i in range(3) for s in (1, -1)]
    o = [math.sqrt(D[0] * (D[1] - D[0]) / (D[2] - D[0])), 0., math.sqrt(D[2] * (D[2] - D[1]) / (D[2] - D[0]))]
    P += [[s * o[0], 0., t * o[2]] for s in (1, -1) for t in (1, -1)]
    for i in range(3):
        for t in (0.4, 1.1, 2.3, -2.0): p = [0.] * 3; j, k = (i + 1) % 3, (i + 2) % 3; p[j] = ax[j] * math.cos(t); p[k] = ax[k] * math.sin(t); P.append(p)
    return P + [[0.3 * ax[0], 0.5 * ax[1], math.sqrt(1 - .34) * ax[2]]]
def work(job):
    ax, x, y = job; setprec(200); q = lambda p: [mpfr(t) if t else mpfr(10) ** -18 * mpfr(a) for t, a in zip(p, ax)]
    return float(RefInv([mpfr(a) ** 2 for a in ax], q(x), q(y), 200).s)
if __name__ == '__main__':
    jobs = [(ax, x, y) for ax in SHAPES for x, y in itertools.permutations(points(ax), 2)]
    out = [l.split() for l in driver('I ' + ' '.join(map(repr, list(a) + x + y)) for a, x, y in jobs)]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(work, jobs[::9], chunksize=10))
    e = [abs(float(t[0]) - r) / ax[2] for (ax, x, y), t, r in zip(jobs[::9], out[::9], R)]
    print('pairs %d, compared %d: length error median %.1e max %.1e, failed %d' % (len(jobs), len(e), median(e), max(e), sum(t[10] != '1' for t in out)))
    d = driver('D ' + ' '.join(map(repr, list(ax) + x)) + ' ' + ' '.join(t[3:6] + t[:1]) + ' 0' for (ax, x, y), t in zip(jobs, out))
    c = sorted(math.dist([float(q) for q in l.split()[:3]], y) / ax[2] for (ax, x, y), l in zip(jobs, d))
    print('return to y: median %.1e, 95%% %.1e, max %.1e' % (median(c), c[int(.95 * len(c))], c[-1]))
