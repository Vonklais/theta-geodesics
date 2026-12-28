# -*- coding: utf-8 -*-
"""Geodesics on the ellipsoid with semiaxes 1, 2, 3 for the figures and a writer of PDF line drawings.  Standard library only."""
import zlib
from math import sqrt, sin, cos, pi, hypot

A = (1., 2., 3.)
D = (1., 4., 9.)

def dot(a, b): return sum(x*y for x, y in zip(a, b))

def rhs(y):
    a, b, c, u, v, w = y
    k = -(u*u + v*v/4 + w*w/9)/(a*a + b*b/16 + c*c/81)
    return (u, v, w, k*a, k*b/4, k*c/9)

def step(y, h):
    """one Runge-Kutta step, after it the point returns to the surface and the velocity to the tangent plane"""
    k1 = rhs(y)
    k2 = rhs([p + h/2*q for p, q in zip(y, k1)])
    k3 = rhs([p + h/2*q for p, q in zip(y, k2)])
    k4 = rhs([p + h*q for p, q in zip(y, k3)])
    y = [p + h/6*(a + 2*b + 2*c + d) for p, a, b, c, d in zip(y, k1, k2, k3, k4)]
    q = sqrt(y[0]**2 + y[1]**2/4 + y[2]**2/9); x = [t/q for t in y[:3]]
    n = (x[0], x[1]/4, x[2]/9); t = dot(y[3:], n)/dot(n, n); v = [p - t*g for p, g in zip(y[3:], n)]; r = sqrt(dot(v, v))
    return (*x, *(t/r for t in v))

def geodesic(x, v, L, h=.01):
    y = (*x, *v); out = [y]; N = int(round(L/h))
    for _ in range(N): y = step(y, L/N); out.append(y)
    return out

def P(x): return 36*(x[0]**2 + x[1]**2/16 + x[2]**2/81)

def caustic(y): return P(y)*(y[3]**2 + y[4]**2/4 + y[5]**2/9)

def elliptic(x):
    """lambda_1, lambda_2"""
    s = 14 - dot(x[:3], x[:3]); q = sqrt(max(s*s - 4*P(x), 0)); return (s - q)/2, (s + q)/2

def section(i, n=721):
    """the section X_i = 0"""
    j, k = [(1, 2), (0, 2), (0, 1)][i]; out = []
    for m in range(n):
        p = [0.]*3; p[j] = A[j]*cos(2*pi*m/(n - 1)); p[k] = A[k]*sin(2*pi*m/(n - 1)); out.append(p)
    return out

class View:
    """orthogonal projection along the direction with longitude theta and latitude phi"""
    def __init__(self, theta=.5, phi=.42):
        n = (cos(theta)*cos(phi), sin(theta)*cos(phi), sin(phi)); self.m = [a/b for a, b in zip(n, D)]
        self.e = (-sin(theta), cos(theta), 0.); self.f = (-cos(theta)*sin(phi), -sin(theta)*sin(phi), cos(phi))
        self.w = sqrt(sum((a*b)**2 for a, b in zip(self.e, A))); self.h = sqrt(sum((a*b)**2 for a, b in zip(self.f, A)))
    def xy(self, p): return dot(self.e, p[:3]), dot(self.f, p[:3])
    def near(self, p): return dot(self.m, p[:3])
    def outline(self, n=721):
        b = sum(p*q*a*a for p, q, a in zip(self.e, self.f, A))/self.w; k = sqrt(self.h**2 - b*b)
        return [(self.w*cos(t), b*cos(t) + k*sin(t)) for t in (2*pi*i/(n - 1) for i in range(n))]
    def visible(self, points):
        """pieces of a curve on the near side, cut at the outline"""
        cur = []; q0 = w0 = None
        for p in points:
            q, w = self.xy(p), self.near(p)
            if q0 is not None and (w0 >= 0) != (w >= 0):
                t = w0/(w0 - w); cur.append((q0[0] + t*(q[0] - q0[0]), q0[1] + t*(q[1] - q0[1])))
                if w0 >= 0: yield cur; cur = []
            if w >= 0: cur.append(q)
            q0, w0 = q, w
        if len(cur) > 1: yield cur

def simplify(p, tol):
    """Douglas-Peucker"""
    keep = {0, len(p) - 1}; todo = [(0, len(p) - 1)]
    while todo:
        a, b = todo.pop(); dx, dy = p[b][0] - p[a][0], p[b][1] - p[a][1]; r = hypot(dx, dy); best, k = tol, None
        for i in range(a + 1, b):
            d = abs(dx*(p[i][1] - p[a][1]) - dy*(p[i][0] - p[a][0]))/r if r > 1e-12 else hypot(p[i][0] - p[a][0], p[i][1] - p[a][1])
            if d > best: best, k = d, i
        if k is not None: keep.add(k); todo += [(a, k), (k, b)]
    return [p[i] for i in sorted(keep)]

class Page:
    """black lines and dots on one PDF page, units are points"""
    def __init__(self, w, h): self.w, self.h, self.s = w, h, ['1 J 1 j 0 G 0 g']
    def line(self, p, width, tol=.012):
        if len(p) > 1: self.s.append('%.3g w ' % width + ' '.join('%.2f %.2f %s' % (x, y, 'l' if i else 'm') for i, (x, y) in enumerate(simplify(p, tol))) + ' S')
    def dot(self, x, y, r):
        k = .5523*r; arcs = ((r, k, k, r, 0, r), (-k, r, -r, k, -r, 0), (-r, -k, -k, -r, 0, -r), (k, -r, r, -k, r, 0))
        self.s.append('%.2f %.2f m ' % (x + r, y) + ' '.join('%.2f %.2f %.2f %.2f %.2f %.2f c' % tuple(q + (y if i % 2 else x) for i, q in enumerate(a)) for a in arcs) + ' f')
    def save(self, path):
        z = zlib.compress('\n'.join(self.s).encode(), 9)
        obj = [b'<</Type/Catalog/Pages 2 0 R>>', b'<</Type/Pages/Kids[3 0 R]/Count 1>>',
               b'<</Type/Page/Parent 2 0 R/MediaBox[0 0 %.2f %.2f]/Contents 4 0 R/Resources<<>>>>' % (self.w, self.h),
               b'<</Length %d/Filter/FlateDecode>>\nstream\n' % len(z) + z + b'\nendstream']
        out = b'%PDF-1.4\n'; pos = []
        for i, o in enumerate(obj, 1): pos.append(len(out)); out += b'%d 0 obj\n' % i + o + b'\nendobj\n'
        x = len(out); out += b'xref\n0 5\n0000000000 65535 f \n' + b''.join(b'%010d 00000 n \n' % p for p in pos)
        with open(path, 'wb') as f: f.write(out + b'trailer\n<</Size 5/Root 1 0 R>>\nstartxref\n%d\n%%%%EOF\n' % x)
