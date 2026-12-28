# -*- coding: utf-8 -*-
"""Flat ellipsoids (a1,1,2), a1=10^-1,...,10^-6: the limit D1->0 in which the motion becomes a billiard inside an ellipse.
usage: run_flat.py   (writes data/flat.csv)"""
import csv, random, time, zlib
from statistics import median
from concurrent.futures import ProcessPoolExecutor
import gmpy2
from gmpy2 import mpfr, sqrt
from ref import Ref, setprec
from run_near import make
from common import DATA, driver
BITS = 240
def work(job):
    pw, fam, k = job; setprec(BITS); rnd = random.Random(zlib.crc32(('flat %d %d %d' % job).encode()))
    ax = (10.0 ** (-pw), 1.0, 2.0); D = [mpfr(t) ** 2 for t in ax]; u = mpfr(0.05 + 0.9 * rnd.random())
    dc = -(D[1] - D[0]) * u if fam == 1 else (D[2] - D[1]) * u
    x, v = make(D, dc, rnd); L = Ref(D, x, v, bits=BITS, dc=dc); out = []
    for rel in (0.1, 1.0, 10.0):
        s = rel * ax[2]; X, V, m = L.position(s, True); out.append((s, [str(t) for t in X], str(m)))
    return job, ax, [str(t) for t in x], [str(t) for t in v], out, float(L.mu), float(L.mud)
if __name__ == '__main__':
    jobs = [(pw, f, k) for pw in range(1, 7) for f in (1, 2) for k in range(33)]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(work, jobs, chunksize=8))
    setprec(BITS); res = {}
    with open(DATA / 'flat.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow('power family s series Ex m_error terms ok'.split())
        for force in (0, 1, 2):
            o = driver('D ' + ' '.join(repr(float(t)) for t in list(ax) + x + v) + ' %r %d' % (s, force) for job, ax, x, v, out, mu, mud in R for s, X, m in out); k = 0
            for job, ax, x, v, out, mu, mud in R:
                for s, X, m in out:
                    t = o[k].split(); k += 1; e = float(sqrt(sum((mpfr(float(p)) - mpfr(q)) ** 2 for p, q in zip(t[:3], X)))) / ax[2]
                    w.writerow([job[0], job[1], repr(s), ('auto', 'direct', 'dual')[force], repr(e), repr(abs(float(mpfr(float(t[6])) - mpfr(m))) / ax[2]), t[10], t[8]])
                    res.setdefault((job[0], force), []).append((e, t[8] == '1', int(t[10]), mu, mud))
    for pw in range(1, 7):
        print('a1=1e-%d ' % pw, ' | '.join('%s: median %.2e max %.1e no solution %d terms %d' % (('auto', 'direct', 'dual')[f], median(q[0] for q in res[pw, f]), max(q[0] for q in res[pw, f]), sum(not q[1] for q in res[pw, f]), median(q[2] for q in res[pw, f])) for f in (0, 1, 2)),
              '| smallest eigenvalue of Y %.3f, of its inverse %.3f' % (median(q[3] for q in res[pw, 1]), median(q[4] for q in res[pw, 1])))
    z = [q for pw in range(1, 7) for q in res[pw, 0]]; print('auto, %d arcs: median %.2e max %.1e' % (len(z), median(q[0] for q in z), max(q[0] for q in z)))
