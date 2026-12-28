# -*- coding: utf-8 -*-
"""Behaviour near c=D2: direct and dual series.  usage: run_near.py   (writes data/near.csv)"""
import random, csv, time, zlib
from statistics import median
import gmpy2
from gmpy2 import mpfr, sqrt
from ref import Ref, setprec
from common import DATA, driver
from concurrent.futures import ProcessPoolExecutor
BITS = 240
SHAPES = [('1', '2', '3'), ('1', '1.001', '1.003'), ('1', '1.01', '2'), ('1', '2', '8')]
def make(D, dc, rnd):
    """random point and direction of a geodesic with c = D2+dc, in high precision"""
    D1, D2, D3 = D; c = D2 + dc; f1 = dc < 0
    lo1, hi1 = D1, (c if f1 else D2); lo2, hi2 = (D2 if f1 else c), D3
    u = [mpfr(rnd.random()) for _ in range(2)]; pi = gmpy2.const_pi()
    l1 = lo1 + (hi1 - lo1) * gmpy2.sin(pi * u[0] / 2) ** 2; l2 = lo2 + (hi2 - lo2) * gmpy2.sin(pi * u[1] / 2) ** 2
    sx = [rnd.choice((-1, 1)) for _ in range(3)]; s1, s2 = rnd.choice((-1, 1)), rnd.choice((-1, 1))
    x = [sx[i] * sqrt(D[i] * (D[i] - l1) * (D[i] - l2) / ((D[i] - D[(i + 1) % 3]) * (D[i] - D[(i + 2) % 3]))) for i in range(3)]
    v = [mpfr(0)] * 3
    for l, a in ((l1, s1 * sqrt((c - l1) / (l2 - l1))), (l2, s2 * sqrt((l2 - c) / (l2 - l1)))):
        y = [x[i] / (D[i] - l) for i in range(3)]; n = sqrt(sum(t * t for t in y))
        v = [p + a * q / n for p, q in zip(v, y)]
    return x, v
def work(job):
    ax, side, pw, seed = job
    setprec(BITS); rnd = random.Random(seed)
    a = [mpfr(t) for t in ax]; D = [t * t for t in a]
    rng = (D[1] - D[0]) if side < 0 else (D[2] - D[1]); dc = side * rng * mpfr(10) ** (-pw)
    x, v = make(D, dc, rnd)
    L = Ref(D, x, v, bits=BITS, dc=dc); out = []
    for rel in (0.1, 1.0, 10.0):
        s = rel * float(a[2]); X, V, m = L.position(s, True); out.append((s, [str(t) for t in X], [str(t) for t in V], str(m)))
    return job, [str(t) for t in x], [str(t) for t in v], out, float(L.mu), float(L.mud)
if __name__ == '__main__':
    n = 25; t0 = time.time()
    jobs = [(ax, side, pw, hash((i, j, side, pw)) & 0xffffff) for i, ax in enumerate(SHAPES) for side in (-1, 1) for pw in range(2, 15, 2) for j in range(n)]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(work, jobs, chunksize=8))
    print('reference %.1f s' % (time.time() - t0)); setprec(BITS)
    res = {}
    for force in (1, 2):
        inp = []
        for (ax, side, pw, _), x, v, out, mu, mud in R:
            for s, X, V, m in out: inp.append('D ' + ' '.join(repr(float(t)) for t in list(ax) + x + v) + ' %r %d' % (s, force))
        o = driver(inp); k = 0
        for (ax, side, pw, _), x, v, out, mu, mud in R:
            for s, X, V, m in out:
                t = o[k].split(); k += 1
                e = float(sqrt(sum((mpfr(float(p)) - mpfr(q)) ** 2 for p, q in zip(t[:3], X)))) / float(ax[2])
                res.setdefault((pw, force), []).append((e, t[8] == '1', int(t[10]), int(t[7]), mu, mud, ax, side, s, abs(float(mpfr(float(t[6])) - mpfr(m))) / float(ax[2])))
    print(' pw |          direct: median  max  failed terms its |            dual: median  max  failed terms its | mu  mu_dual')
    for pw in range(2, 15, 2):
        r = []
        for force in (1, 2):
            z = res[pw, force]; ok = [q[0] for q in z if q[1]]
            r.append('%.2e %.1e %3d %4d %5.1f' % (median(ok), max(ok), sum(not q[1] for q in z), median(q[2] for q in z), sum(q[3] for q in z) / len(z)))
        z = res[pw, 1]; print('%3d | %s | %s | %.3f %.3f | reduced length, dual series: median error %.1e' % (pw, r[0], r[1], median(q[4] for q in z), median(q[5] for q in z), median(q[9] for q in res[pw, 2])))
    with open(DATA / 'near.csv', 'w', newline='') as f:
            w = csv.writer(f); w.writerow(['power', 'series', 'Ex', 'ok', 'terms', 'iterations', 'axes', 'side', 's', 'm_error'])
            for (pw, force), z in sorted(res.items()):
                for q in z: w.writerow([pw, 'direct' if force == 1 else 'dual', repr(q[0]), int(q[1]), q[2], q[3], '/'.join(q[6]), q[7], repr(q[8]), '%.3e' % q[9]])
    print('total %.1f s' % (time.time() - t0))
