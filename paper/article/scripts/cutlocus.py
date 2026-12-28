# -*- coding: utf-8 -*-
"""Figure 4, left part, figures/cutlocus.pdf: geodesics from the point x up to the cut locus."""
from pathlib import Path
from draw import *
OUT = Path(__file__).resolve().parents[1]/'figures'; OUT.mkdir(exist_ok=True)

x0 = (-sqrt(5/12), -sqrt(8/15), -sqrt(81/20)); l1, l2 = elliptic(x0)          # lambda_1 = 3, lambda_2 = 6
def unit(l):
    n = [p/(d - l) for p, d in zip(x0, D)]; r = sqrt(dot(n, n)); return [-p/r for p in n]
e1, e2 = unit(l1), unit(l2)                                                   # directions of increasing lambda_1, lambda_2
def velocity(f, sign=1): return tuple(sign*cos(f)*p + sin(f)*q for p, q in zip(e1, e2))
def oscillation(f, h=.01):
    """one complete oscillation of lambda_1; it ends on the other side of the plane X1 = 0"""
    y = (*x0, *velocity(f)); out = [y]
    while True:
        z = step(y, h)
        if y[0] > 0 and elliptic(y)[0] < l1 <= elliptic(z)[0]:
            lo, hi = 0., h
            for _ in range(50):
                m = (lo + hi)/2
                if elliptic(step(y, m))[0] < l1: lo = m
                else: hi = m
            out.append(step(y, hi)); return (len(out) - 2)*h + hi, out
        y = z; out.append(y); assert len(out) < 3000
def point(a, b, signs): return tuple(s*sqrt(D[i]*(D[i] - a)*(D[i] - b)/((D[i] - D[i-1])*(D[i] - D[i-2]))) for i, s in enumerate(signs))
def shortest(y):
    """direction and length of the shortest geodesic from x: the nearest point of a coarse fan, then Newton's method"""
    best = min((dot([p - q for p, q in zip(z, y)], [p - q for p, q in zip(z, y)]) + 1e-3*j, k, j) for k in range(360)
               for j, z in enumerate(geodesic(x0, velocity(2*pi*k/360), 8., .04))); f, s = 2*pi*best[1]/360, .04*best[2]
    for _ in range(20):
        z, d = geodesic(x0, velocity(f), s, s/400)[-1], geodesic(x0, velocity(f + 1e-6), s, s/400)[-1]
        r = [p - q for p, q in zip(y, z)]; a = [(p - q)/1e-6 for p, q in zip(d[:3], z)]; b = z[3:]
        A2, AB, B2, Ar, Br = dot(a, a), dot(a, b), dot(b, b), dot(a, r), dot(b, r); k = A2*B2 - AB*AB
        f += (Ar*B2 - Br*AB)/k; s += (A2*Br - AB*Ar)/k
    assert sqrt(dot(r, r)) < 1e-10; return f, s

view = View(); W = 118.; S = W/2/(view.w*1.03); H = 2*S*view.h*1.02; page = Page(W, H)
place = lambda q: [(W/2 + S*a, H/2 + S*b) for a, b in q]
draw = lambda points, width: [page.line(place(q), width) for q in view.visible(points)]
for i in range(30):
    f = -pi/2 + pi*(i + .5)/30; L, g = oscillation(f); draw(g, .25)
    g2 = geodesic(x0, velocity(f, -1), L); draw(g2, .25)                       # the other geodesic comes to the same point
    assert sqrt(sum((p - q)**2 for p, q in zip(g[-1][:3], g2[-1]))) < 1e-6
locus = [oscillation(-pi/2 + pi*(i + .5)/80)[1][-1] for i in range(80)]; assert all(view.near(p) > 0 for p in locus)
draw(locus, 1.7)
ends = {'y1': point(2.5, 7.6, (1, -1, 1)), 'y2': point(2.6, 8.4, (1, 1, -1))}
for k, y in ends.items():
    f, s = shortest(y); print(k, 'length %.6f' % s); draw(geodesic(x0, velocity(f), s), 1.)
page.line(place(view.outline()), .45)
for k, y in ends.items(): (a, b), = place([view.xy(y)]); page.dot(a, b, 1.6); print(k, 'at %.4f, %.4f of the width and height' % (a/W, b/H))
page.save(OUT/'cutlocus.pdf')
