# -*- coding: utf-8 -*-
"""Special initial data of the direct problem against Taylor integration: ellipsoids of revolution, their meridians, geodesics
that start at a pole, points of the coordinate planes, turning points, umbilic points.  usage: run_special.py   (writes data/special.csv)"""
import csv, random
from statistics import median
from concurrent.futures import ProcessPoolExecutor
from mpmath import mp, mpf
import mpmath as mpm
from taylor import integrate
from common import DATA, driver
mp.dps = 30
SHAPES = [(1., 2., 3.), (1., 1.4, 4.), (1., 1.05, 1.1), (1., 1.99, 2.)]
REVOLUTION = [(1., 1., 2.), (1., 2., 2.), (1., 1., 1.01), (3., 3.1, 3.1)]
def tangent(ax, x, w):
    D = [mpf(a) ** 2 for a in ax]; g = [a / d for a, d in zip(x, D)]; k = sum(a * b for a, b in zip(w, g)) / sum(a * a for a in g)
    w = [a - k * b for a, b in zip(w, g)]; n = mpm.sqrt(sum(a * a for a in w)); return [a / n for a in w]
def work(job):
    kind, ax, seed = job; rnd = random.Random(seed); D = [mpf(a) ** 2 for a in ax]
    u = [mpf(rnd.gauss(0, 1)) for _ in range(3)]; w = [mpf(rnd.gauss(0, 1)) for _ in range(3)]
    if kind == 'plane': u[rnd.randrange(3)] = mpf(0)
    n = mpm.sqrt(sum(t * t for t in u)); x = [a * t / n for a, t in zip(ax, u)]
    if kind == 'umbilic': x = [p * rnd.choice((-1, 1)) for p in (mpm.sqrt(D[0] * (D[1] - D[0]) / (D[2] - D[0])), mpf(0), mpm.sqrt(D[2] * (D[2] - D[1]) / (D[2] - D[0])))]
    if kind == 'turning':                      # the velocity along a curvature line: one of the coordinates starts at a turning point
        S = sum(D) - sum(t * t for t in x); P = D[0] * D[1] * D[2] * sum(t * t / (d * d) for t, d in zip(x, D))
        l = (S + rnd.choice((-1, 1)) * mpm.sqrt(S * S - 4 * P)) / 2; w = [t / (d - l) for t, d in zip(x, D)]
        if rnd.random() < .5: w = [-t for t in w]
    if kind == 'meridian': w = [mpf(0), mpf(0), mpf(1)] if ax[0] == ax[1] else [mpf(1), mpf(0), mpf(0)]
    if kind == 'pole': x = [mpf(0), mpf(0), mpf(ax[2])] if ax[0] == ax[1] else [mpf(ax[0]), mpf(0), mpf(0)]
    x = [float(t) for t in x]; v = [float(t) for t in tangent(ax, x, w)]
    X = [mpf(t) for t in x]; n = mpm.sqrt(sum(t * t / d for t, d in zip(X, D))); X = [t / n for t in X]
    s = ax[2] * 10 ** rnd.uniform(-1, 1); Y, V, m = integrate(D, X, tangent(ax, X, v), mpf(s)); return kind, ax, x, v, s, Y
if __name__ == '__main__':
    jobs = [('revolution', ax, i) for ax in REVOLUTION for i in range(60)] + [(k, ax, i) for k in ('meridian', 'pole') for ax in REVOLUTION for i in range(40)] + [(k, ax, i) for k in ('plane', 'turning', 'umbilic') for ax in SHAPES for i in range(40)]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(work, jobs, chunksize=6))
    out = driver('D ' + ' '.join(map(repr, list(ax) + x + v)) + ' %r 0' % s for kind, ax, x, v, s, Y in R); res = {}
    with open(DATA / 'special.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow('kind a1 a2 a3 x1 x2 x3 v1 v2 v3 s Ex ok'.split())
        for (kind, ax, x, v, s, Y), l in zip(R, out):
            t = l.split(); e = float(mpm.sqrt(sum((mpf(float(p)) - q) ** 2 for p, q in zip(t[:3], Y)))) / ax[2]
            w.writerow([kind] + [repr(q) for q in list(ax) + x + v] + [repr(s), repr(e), t[8]]); res.setdefault(kind, []).append((e, t[8]))
    for k, z in res.items(): print('%-10s arcs %d  Ex median %.2e max %.2e  failed %d' % (k, len(z), median(q[0] for q in z), max(q[0] for q in z), sum(q[1] != '1' for q in z)))
