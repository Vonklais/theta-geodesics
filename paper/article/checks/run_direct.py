# -*- coding: utf-8 -*-
"""Direct problem: the released program on the arcs of the archived series (main, long, closed).  Karney's errors are taken from the archive.
usage: run_direct.py   (writes data/direct.csv)"""
import csv, time
from statistics import median
from concurrent.futures import ProcessPoolExecutor
from common import DATA, driver
rd = lambda n: csv.DictReader(open(DATA / (n + '.csv'), encoding='utf-8-sig', newline=''))
def jobs():
    lines = {r['name']: r for r in rd('adaptive/lines')}; J = []
    for r in rd('adaptive/errors'):
        if r['bits'] == '53' and r['method'] == 'K':
            l = lines[r['line']]; J.append((('main' if r['band'] == 'ordinary' else 'long'), r['line'], r['index'], [l[k] for k in 'abc'], [l[k] for k in ('x', 'y', 'z', 'vx', 'vy', 'vz')],
                                            float(r['relative_length']) * float(l['c']), r['Ex'], r['Ev']))
    K = {(r['case'], r['grid'], int(r['n']), float(r['half'])): r for r in rd('closed6/errors') if r['bits'] == '53' and r['method'] == 'K'}
    seen = {}
    for r in rd('closed4/targets'):
        if r['grid'] != 'near': continue
        key = (r['case'], 'near', int(r['n']), float(r['half'])); k = K.get(key)
        a3 = float(r['amax']); ax = {'3': ['1', '2', '3'], '2': ['1', '1.5', '2']}[r['amax'].split('.')[0]]
        J.append(('closed' if float(r['half']) == 0 else 'half', r['case'], r['n'], ax, None, r['s'], k['Ex'] if k else '', k['Ev'] if k else '', r))
    return J
def ref(group):
    import gmpy2; from gmpy2 import mpfr; from ref import Ref, setprec
    setprec(200); g = group; ax = [mpfr(t) for t in g[0][3]]; L = Ref([t * t for t in ax], g[0][4][:3], g[0][4][3:], bits=200); out = []
    for j in g:
        X, V, m = L.position(j[5], True); out.append([str(t) for t in X + V] + [str(m)])
    return out
if __name__ == '__main__':
    t0 = time.time(); J = jobs(); G = {}
    for j in J:
        if j[0] in ('main', 'long'): G.setdefault(j[1], []).append(j)
    keys = list(G)
    with ProcessPoolExecutor(10) as ex: R = dict(zip(keys, ex.map(ref, [G[k] for k in keys], chunksize=4)))
    import gmpy2; from gmpy2 import mpfr; gmpy2.get_context().precision = 200
    inp, rows = [], []
    start = {}
    for r in rd('closed4/targets'): start.setdefault(r['case'], r)
    for j in J:
        if j[0] in ('main', 'long'):
            inp.append('D ' + ' '.join(repr(float(t)) for t in j[3] + j[4]) + ' %r 0' % j[5]); rows.append((j, R[j[1]][G[j[1]].index(j)]))
        else:
            r = j[8]; s0 = start[j[1]]
            rows.append((j, [r[k] for k in ('x', 'y', 'z', 'vx', 'vy', 'vz')] + ['nan'])); inp.append(None)
    # initial data of the closed lines: position after n whole periods equals the starting point
    first = {j[1]: j[8] for j in J if j[0] == 'closed' and j[2] == '1'}
    for i, (j, _) in enumerate(rows):
        if inp[i] is None:
            f = first[j[1]]; inp[i] = 'D ' + ' '.join(repr(float(t)) for t in j[3] + [f[k] for k in ('x', 'y', 'z', 'vx', 'vy', 'vz')]) + ' %r 0' % float(j[5])
    o = driver(inp); assert len(o) == len(rows)
    nrm = lambda p, q: float(gmpy2.sqrt(sum((mpfr(float(a)) - mpfr(b)) ** 2 for a, b in zip(p, q))))
    res = {}
    with open(DATA / 'direct.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow('set line index a1 a2 a3 s Karney_Ex Karney_Ev Ex Ev m_error iterations ok'.split())
        for (j, r), l in zip(rows, o):
            t = l.split(); a3 = float(j[3][2]); Ex, Ev = nrm(t[:3], r[:3]) / a3, nrm(t[3:6], r[3:6]); em = '' if r[6] == 'nan' else abs(float(mpfr(float(t[6])) - mpfr(r[6]))) / a3
            w.writerow([j[0], j[1], j[2]] + j[3] + [repr(float(j[5])), j[6], j[7], repr(Ex), repr(Ev), em, t[7], t[8]]); res.setdefault(j[0], []).append((Ex, Ev, float(j[6]) if j[6] else None, float(j[7]) if j[7] else None, int(t[7]), t[8]))
    for k, z in res.items():
        c = [q for q in z if q[2] is not None]
        print('%-6s n %4d  ours: median Ex %.3g max %.3g median Ev %.3g | Karney (%d answers): median Ex %.3g max %.3g median Ev %.3g | ours on the same %.3g | ours better in %d | iterations %.2f failed %d' %
              (k, len(z), median(q[0] for q in z), max(q[0] for q in z), median(q[1] for q in z), len(c), median(q[2] for q in c), max(q[2] for q in c), median(q[3] for q in c), median(q[0] for q in c), sum(q[0] < q[2] for q in c), sum(q[4] for q in z) / len(z), sum(q[5] != '1' for q in z)))
    print('%.1f s' % (time.time() - t0))
