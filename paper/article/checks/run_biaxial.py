# -*- coding: utf-8 -*-
"""Nearly biaxial ellipsoids (1,1+e,2) and (1,2-e,2); both families of c.  usage: run_biaxial.py   (writes data/biaxial.csv)"""
import random, time, zlib, csv
from statistics import median
import gmpy2
from gmpy2 import mpfr, sqrt
from ref import Ref, setprec
from run_near import make
from common import DATA, driver
from concurrent.futures import ProcessPoolExecutor
BITS = 240
def work(job):
    kind, pw, fam, seed = job
    setprec(BITS); rnd = random.Random(seed)
    e = 10.0 ** (-pw); ax = (1.0, 1.0 + e, 2.0) if kind == 'pro' else (1.0, 2.0 - e, 2.0)
    a = [mpfr(t) for t in ax]; D = [t * t for t in a]
    u = mpfr(0.05 + 0.9 * rnd.random())
    dc = -(D[1] - D[0]) * u if fam == 1 else (D[2] - D[1]) * u
    x, v = make(D, dc, rnd)
    L = Ref(D, x, v, bits=BITS, dc=dc); out = []
    for rel in (0.1, 1.0, 10.0):
        s = rel * ax[2]; X, V, m = L.position(s, True); out.append((s, [str(t) for t in X], [str(t) for t in V], str(m)))
    return job, ax, [str(t) for t in x], [str(t) for t in v], out, float(L.mu), float(L.mud)
if __name__ == '__main__':
    n = 20; t0 = time.time()
    jobs = [(k, pw, f, zlib.crc32(('%s %d %d %d' % (k, pw, f, j)).encode())) for k in ('pro', 'obl') for f in (1, 2) for pw in range(2, 15, 3) for j in range(n)]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(work, jobs, chunksize=8))
    print('reference %.1f s' % (time.time() - t0)); setprec(BITS)
    inp = []
    for job, ax, x, v, out, mu, mud in R:
        for s, X, V, m in out: inp.append('D ' + ' '.join(repr(float(t)) for t in list(ax) + x + v) + ' %r 0' % s)
    o = driver(inp); k = 0; res = {}
    for job, ax, x, v, out, mu, mud in R:
        for s, X, V, m in out:
            t = o[k].split(); k += 1
            e = float(sqrt(sum((mpfr(float(p)) - mpfr(q)) ** 2 for p, q in zip(t[:3], X)))) / ax[2]
            res.setdefault(job[:3], []).append((e, t[8] == '1', int(t[10]), t[9] == '1', mu, mud, abs(float(mpfr(float(t[6])) - mpfr(m))) / ax[2]))
    with open(DATA / 'biaxial.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow('kind power family Ex m_error terms ok'.split())
        for key in sorted(res):
            for q in res[key]: w.writerow([{'pro': '1,1+e,2', 'obl': '1,2-e,2'}[key[0]], key[1], key[2], repr(q[0]), repr(q[6]), q[2], int(q[1])])
    allE = [q[0] for z in res.values() for q in z]; print('arcs', len(allE), 'overall median %.3g max %.3g' % (median(allE), max(allE)))
    for key in sorted(res):
        z = res[key]
        print(key, 'Ex median %.2e max %.1e | m median %.1e | failed %d | terms %d | dual %d/%d | mu(Y) %.3f mu(1/Y) %.3f' %
              (median(q[0] for q in z), max(q[0] for q in z), median(q[6] for q in z), sum(not q[1] for q in z), median(q[2] for q in z), sum(q[3] for q in z), len(z), median(q[4] for q in z), median(q[5] for q in z)))
