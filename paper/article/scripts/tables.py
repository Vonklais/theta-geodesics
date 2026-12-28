# -*- coding: utf-8 -*-
"""Recompute the numbers of section 6 of the article from the recorded results.  Python 3, standard library only."""
from pathlib import Path
from statistics import median
import csv
ROOT = Path(__file__).resolve().parents[1] / 'data'
def read(name):
    with (ROOT / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def show(title, ex, ev=None): print('  %-34s n %4d  median Ex %.3g  max Ex %.3g' % (title, len(ex), median(ex), max(ex)) + ('' if ev is None else '  median Ev %.3g' % median(ev)))
col = lambda rows, key: [float(r[key]) for r in rows]

print('Table 3. Direct problem')
d = read('direct'); closed = [r for r in d if r['set'] == 'closed']; main = [r for r in d if r['set'] == 'main']; long = [r for r in d if r['set'] == 'long']
old = [r for r in read('closed4/closure_errors') if r['grid'] == 'near' and r['precision'] == '53' and float(r['half']) == 0]
for m, t in (('DP14', 'closed, Dormand-Prince'), ('DPproj14', 'closed, with projection')):
    z = [r for r in old if r['solver'] == m]; assert len(z) == 56; show(t, col(z, 'Ex'), col(z, 'Ev'))
    print('     after 100 periods: median Ex %.3g' % median(col([r for r in z if r['n'] == '100'], 'Ex')))
assert len(closed) == 56 and len(main) == 1600 and len(long) == 800
for z, t in ((closed, 'closed'), (main, 'open')): show(t + ', Karney', col(z, 'Karney_Ex'), col(z, 'Karney_Ev')); show(t + ', theta functions', col(z, 'Ex'), col(z, 'Ev'))
print('  open: reduced length, median error %.2g, max %.2g' % (median(col(main, 'm_error')), max(col(main, 'm_error'))))
print('     after 100 periods: theta functions, median Ex %.3g' % median(col([r for r in closed if r['index'] == '100'], 'Ex')))
print('  open: theta functions more accurate in', sum(float(r['Ex']) < float(r['Karney_Ex']) for r in main), 'of 1600')
e = [r for r in main if float(r['a3']) in (2, 4)]              # here s/a3 is exact, and both programs certainly had the same s
print('  the same for a3 = 2 and 4: %d of %d, median Ex: Karney %.3g, theta functions %.3g' % (sum(float(r['Ex']) < float(r['Karney_Ex']) for r in e), len(e), median(col(e, 'Karney_Ex')), median(col(e, 'Ex'))))
c = [r for r in long if r['Karney_Ex']]; print('  long arcs: no answer of GeographicLib', 800 - len(c), ' on the other', len(c), 'median Ex: Karney %.3g, theta functions %.3g' % (median(col(c, 'Karney_Ex')), median(col(c, 'Ex'))))

print('Figure 6. Neighbourhood of c=D2, 600 arcs for each delta_c=10^-power (the direct series is stored with n and -n joined)')
for p in range(2, 15, 2):
    q = []
    for s in ('direct', 'dual'):
        z = [r for r in read('near') if r['power'] == str(p) and r['series'] == s]; ok = [r for r in z if r['ok'] == '1']; assert len(z) == 600
        if s == 'dual': e = median(col(z, 'm_error'))
        k = 2 if s == 'direct' else 1; q.append('%s: median %.2e max %.1e no solution %d terms: median %d max %d' % (s, median(col(ok, 'Ex')), max(col(ok, 'Ex')), 600 - len(ok), k * median(col(z, 'terms')), k * max(col(z, 'terms'))))
    print('  %2d  %s | reduced length: median error %.1e' % (p, ' | '.join(q), e))

print('Biaxial and nearly biaxial ellipsoids, special initial data')
z = read('biaxial'); show('nearly biaxial', col(z, 'Ex')); print('     reduced length: max error %.2g' % max(col(z, 'm_error')))
show('flat, a1 = 10^-1...10^-6', col([r for r in read('flat') if r['series'] == 'auto'], 'Ex')); z = read('special')
for k in ('revolution', 'meridian', 'pole', 'plane', 'turning', 'umbilic'): show(k, col([r for r in z if r['kind'] == k], 'Ex'))
show('meridian and pole together', col([r for r in z if r['kind'] in ('meridian', 'pole')], 'Ex'))
show('plane and turning together', col([r for r in z if r['kind'] in ('plane', 'turning')], 'Ex'))

print('Table 4. Inverse problem')
z = read('inverse')
for k in ('random', 'close', 'antipodal', 'planes', 'umbilic', 'plane2', 'middle'):
    r = [q for q in z if q['set'] == k]; a, b = col(r, 'length_error'), col(r, 'direction_error')
    print('  %-10s n %d  length %.2g %.2g  direction %.2g %.2g  evaluations %.1f' % (k, len(r), median(a), max(a), median(b), max(b), sum(col(r, 'evaluations')) / len(r)))
w = lambda r: max(float(q['direction_error']) * float(q['reduced_length']) / float(q['a3']) for q in r)
print('  largest (direction error)*(reduced length)/(major semi-axis): all %.2g, close points %.2g' % (w(z), w([q for q in z if q['set'] == 'close'])))
print('  reduced length: median error %.2g, max %.2g; largest length error %.2g' % (median(col(z, 'm_error')), max(col(z, 'm_error')), max(col(z, 'length_error'))))
z = read('middle'); r = [q for q in z if q['length_error']]
print('  first trial value c=D2: pairs %d, largest miss %.2g; against the reference %d pairs, largest error of the length %.2g, of the reduced length %.2g; evaluations up to %d' %
      (len(z), max(col(z, 'miss') + col(z, 'miss_back')), len(r), max(col(r, 'length_error')), max(col(r, 'm_error')), max(int(q['evaluations']) for q in z)))

print('Time of an earlier version of the program and of GeographicLib, microseconds')
z = [r for r in read('refine5/line_times') if r['bits'] == '53' and r['candidate'] == 'T' and r['stage'] == 'regular']
for m in ('T', 'K'): r = [q for q in z if q['method'] == m]; print('  ', {'T': 'theta functions', 'K': 'Karney'}[m], 'setup %.3f, point %.3f' % (median(col(r, 'setup')), median(col(r, 'point'))))
