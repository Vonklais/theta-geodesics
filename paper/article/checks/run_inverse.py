# -*- coding: utf-8 -*-
"""Inverse problem in double precision against the 170-bit reference.  usage: run_inverse.py [sets]   (writes data/inverse.csv, "random" starts the file anew)"""
import random, time, math, csv, sys
from statistics import median
import gmpy2
from gmpy2 import mpfr, sqrt
from ref import Ref, setprec
from refinv import RefInv
from common import DATA, driver
from concurrent.futures import ProcessPoolExecutor
BITS = 170
SHAPES = [(1.0, 1.001, 1.003), (1.0, 1.05, 1.1), (1.0, 1.2, 1.5), (1.0, 1.5, 2.0), (1.0, 1.01, 2.0), (1.0, 1.99, 2.0), (1.0, 2.0, 3.0), (1.0, 1.4, 4.0), (1.0, 3.8, 4.0), (1.0, 2.5, 6.0),
          (0.7071067811865476, 1.0, 1.4142135623730951)]
def pt(ax, rnd):
    u = [rnd.gauss(0, 1) for _ in range(3)]; n = math.sqrt(sum(t * t for t in u)); return [a * t / n for a, t in zip(ax, u)]
def end(ax, x, w, dc, s):
    """the point at the distance s from x on the geodesic with c = D2+dc; the vector w gives the signs of the initial velocity"""
    setprec(120); D = [mpfr(t) ** 2 for t in ax]; X, V = Ref(D, x, w, 120, dc=mpfr(dc)).position(s); return [float(t) for t in X]
def work(job):
    ax, x, y = job
    if isinstance(y, tuple): y = end(ax, x, *y)
    setprec(BITS); D = [mpfr(t) ** 2 for t in ax]; I = RefInv(D, x, y, BITS)
    return [str(t) for t in [I.s, I.m, I.dcs] + I.vx + I.vy], I.it, (I.same[1], I.a, I.b, I.dcs < 0), y
def closing(job):
    """independent check of the reference itself: run the direct problem from x and compare with y"""
    ax, x, y = job; setprec(BITS); D = [mpfr(t) ** 2 for t in ax]; I = RefInv(D, x, y, BITS)
    a, b = I.X; vs = I.vx if not I.swapped else [-t for t in I.vy]
    X, V = Ref(D, a, vs, BITS, dc=I.dcs).position(I.s); return float(max(abs(p - q) for p, q in zip(X, b)))
def make(kind, n, seed=1):
    rnd = random.Random(seed); jobs = []
    for ax in SHAPES:
        for _ in range(n):
            x = pt(ax, rnd)
            if kind == 'random': y = pt(ax, rnd)
            elif kind == 'close':
                h = 10 ** rnd.uniform(-8, -1); y = [p + h * a * rnd.gauss(0, 1) for p, a in zip(x, ax)]; k = math.sqrt(sum((p / a) ** 2 for p, a in zip(y, ax))); y = [p / k for p in y]
            elif kind == 'antipodal':
                h = 10 ** rnd.uniform(-6, -1); y = [-p + h * a * rnd.gauss(0, 1) for p, a in zip(x, ax)]; k = math.sqrt(sum((p / a) ** 2 for p, a in zip(y, ax))); y = [p / k for p in y]
            elif kind == 'planes':
                y = pt(ax, rnd); i, j = rnd.randrange(3), rnd.randrange(3); x[i] *= 10 ** rnd.uniform(-12, -1); y[j] *= 10 ** rnd.uniform(-12, -1)
                for p in (x, y):
                    k = math.sqrt(sum((q / a) ** 2 for q, a in zip(p, ax)))
                    for q in range(3): p[q] /= k
            elif kind == 'umbilic':
                D = [a * a for a in ax]; o = [math.sqrt(D[0] * (D[1] - D[0]) / (D[2] - D[0])), 0, math.sqrt(D[2] * (D[2] - D[1]) / (D[2] - D[0]))]
                h = 10 ** rnd.uniform(-8, -1); x = [p * rnd.choice((-1, 1)) + h * a * rnd.gauss(0, 1) for p, a in zip(o, ax)]; k = math.sqrt(sum((p / a) ** 2 for p, a in zip(x, ax))); x = [p / k for p in x]; y = pt(ax, rnd)
            elif kind == 'middle':               # |c-D2| is 10^-1...10^-16 of the smaller of the distances D2-lambda1(x), lambda2(x)-D2
                D = [a * a for a in ax]; g = [p / d for p, d in zip(x, D)]; w = [rnd.gauss(0, 1) for _ in range(3)]; k = sum(p * q for p, q in zip(w, g)) / sum(q * q for q in g)
                b = [p * q for p, q in zip(x, g)]; al, be = D[1] - D[0], D[2] - D[1]; q = be * (b[0] + b[1]) - al * (b[1] + b[2]); h = math.sqrt(q * q + 4 * al * be * b[1])
                y = ([p - k * q for p, q in zip(w, g)], rnd.choice((-1, 1)) * 10 ** rnd.uniform(-16, -1) * (h - abs(q)) / 2, 10 ** rnd.uniform(-2, 0) * ax[2])
            elif kind == 'plane2':               # both points near the plane X2=0
                y = pt(ax, rnd)
                for p in (x, y):
                    p[1] = rnd.choice((-1, 1)) * 10 ** rnd.uniform(-16, -1); k = math.sqrt(sum((q / a) ** 2 for q, a in zip(p, ax)))
                    for q in range(3): p[q] /= k
            jobs.append((ax, x, y))
    return jobs
def run(kind, n, ex):
    jobs = make(kind, n); R = list(ex.map(work, jobs, chunksize=10)); setprec(BITS)
    jobs = [(ax, x, r[3]) for (ax, x, y), r in zip(jobs, R)]; R = [r[:3] for r in R]
    if kind == 'random':
        print('reference closes with', '%.1e' % max(ex.map(closing, jobs[::7], chunksize=10)))
    o = driver('I ' + ' '.join(map(repr, list(a) + x + y)) for a, x, y in jobs)
    es, ev, em, it, bad, per = [], [], [], [], 0, {}
    cnt = {}
    for (ax, x, y), (r, k, key), l in zip(jobs, R, o):
        t = l.split(); f = [mpfr(float(q)) if q not in ('nan', '-nan', '-nan(ind)', 'nan(ind)') else mpfr('nan') for q in t[:9]]; g = [mpfr(q) for q in r]
        if not gmpy2.is_finite(f[0]): bad += 1; print('   nan at', ax, x, y); continue
        a = float(abs(f[0] - g[0])) / ax[2]; b = max(sqrt(sum((f[i] - g[i]) ** 2 for i in (3, 4, 5))), sqrt(sum((f[i] - g[i]) ** 2 for i in (6, 7, 8))))
        es.append(float(a)); ev.append(float(b)); em.append(float(abs(f[1] - g[1])) / ax[2]); it.append(int(t[9])); bad += t[10] != '1'
        per.setdefault(ax, []).append((float(a), float(b))); cnt[key] = cnt.get(key, 0) + 1
    new = kind == 'random'
    with open(DATA / 'inverse.csv', 'w' if new else 'a', newline='') as fh:
        w = csv.writer(fh)
        if new: w.writerow('set a1 a2 a3 x1 x2 x3 y1 y2 y3 length reduced_length c_minus_D2 length_error direction_error m_error evaluations'.split())
        for (ax, x, y), (r, k, key), a, b, c, d in zip(jobs, R, es, ev, em, it):
            w.writerow([kind] + [repr(t) for t in list(ax) + x + y] + [repr(float(mpfr(r[0]))), repr(float(mpfr(r[1]))), repr(float(mpfr(r[2]))), '%.3e' % a, '%.3e' % b, '%.3e' % c, d - 1])
    q = lambda z, p: sorted(z)[int(p * (len(z) - 1))]
    print('%-10s n=%d  length: median %.2e 95%% %.1e max %.1e | direction: median %.2e 95%% %.1e max %.1e | m median %.1e max %.1e | evaluations mean %.2f max %d | failed %d' %
          (kind, len(jobs), median(es), q(es, .95), max(es), median(ev), q(ev, .95), max(ev), median(em), max(em), sum(it) / len(it) - 1, max(it) - 1, bad))
    return per, cnt
if __name__ == '__main__':
    n = 100; kinds = sys.argv[1:] or ['random', 'close', 'antipodal', 'planes', 'umbilic', 'middle', 'plane2']; t0 = time.time()
    with ProcessPoolExecutor(10) as ex:
        for k in kinds:
            per, cnt = run(k, n, ex)
            if k == 'random':
                for ax, z in per.items(): print('    ', ax, 'length median %.1e max %.1e, direction median %.1e max %.1e' % (median(p[0] for p in z), max(p[0] for p in z), median(p[1] for p in z), max(p[1] for p in z)))
                print('     paths (X2 same sign, first to the upper end, through the lower end, c<D2):', cnt)
            print('     %.1f s' % (time.time() - t0))
