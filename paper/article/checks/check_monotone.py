# -*- coding: utf-8 -*-
"""Theorem 5.  1) The derivative of the difference of the complete integrals, used in the proof, 30 digits.
2) S' on the chain of three branches for random pairs of points: number of sign changes and monotonicity.  usage: check_monotone.py seed"""
import sys, time
import numpy as np
from mpmath import mp, mpf, sqrt, sin, pi, quad, nstr
mp.dps = 30
def oscillation(D, c, j, f):
    """integral of f(lambda_j) dmu_j over the complete oscillation"""
    lo, hi = (D[0], min(c, D[1])) if j == 1 else (max(c, D[1]), D[2]); rest = [z for z in (D[0], D[1], D[2], c) if z not in (lo, hi)]
    def g(t):
        l = lo + (hi - lo) * sin(t) ** 2; r = mpf(1)
        for z in rest: r *= abs(l - z)
        return f(l) / sqrt(r)
    return 2 * quad(g, [0, pi / 32, pi / 8, pi / 4, 3 * pi / 8, 15 * pi / 32, pi / 2])
def identity():
    for D in ((1, 4, 9), (1, mpf('1.02'), mpf('1.05')), (1, mpf('3.9'), 4), (1, mpf('1.1'), 25)):
        D = [mpf(d) for d in D]; worst = [mpf(0), mpf(0)]; ok = True
        for u in ('0.02', '0.5', '0.97', '1.03', '1.5', '1.98'):
            u = mpf(u); c = D[0] + (D[1] - D[0]) * u if u < 1 else D[1] + (D[2] - D[1]) * (u - 1); one = lambda l: mpf(1)
            W = lambda q: oscillation(D, q, 1, sqrt) - oscillation(D, q, 2, sqrt); h = mpf('1e-7') * min(abs(c - d) for d in D)
            left = (W(c - 2 * h) - 8 * W(c - h) + 8 * W(c + h) - W(c + 2 * h)) / (12 * h); f = lambda l: 1 / (sqrt(l) + sqrt(c))
            right = (oscillation(D, c, 1, f) - oscillation(D, c, 2, f)) / 2; ok &= right > 0
            worst = [max(worst[0], abs(oscillation(D, c, 1, one) / oscillation(D, c, 2, one) - 1)), max(worst[1], abs(left / right - 1))]
        print('D =', [nstr(d, 4) for d in D], ' equality of the integrals of dmu:', nstr(worst[0], 2), ' derivative:', nstr(worst[1], 2), ' positive:', bool(ok))
gx, gw = np.polynomial.legendre.leggauss(160); U, G = .5 * (gx + 1), .5 * gw
def part(a, b, lo, hi, c, D):
    """integral of sqrt(lambda) dmu from a to b inside the interval [lo, hi] whose ends are singular; nodes are graded towards both ends"""
    ta, tb = (np.arcsin(np.sqrt(np.clip((q - lo) / (hi - lo), 0, 1))) for q in (a, b)); m, s = .5 * (ta + tb), 0.
    for p, q, up in ((ta, m, 0), (m, tb, 1)):
        L = q - p
        if L <= 0: continue
        t = q - L * U ** 4 if up else p + L * U ** 4; l = lo + (hi - lo) * np.sin(t) ** 2; r = np.ones_like(l)
        for z in (D[0], D[1], D[2], c):
            if z != lo and z != hi: r *= np.abs(l - z)
        s += np.sum(G * 4 * L * U ** 3 * np.sqrt(l / r))
    return s
def elliptic(D, X):
    P = np.prod(D) * np.sum(X * X / D ** 2); S = D.sum() - X @ X; l2 = (S + np.sqrt(max(S * S - 4 * P, 0))) / 2; return P / l2, l2
TOP = {(True, -1): 1, (True, 0): 0, (True, 1): 0, (False, -1): 0, (False, 0): 1, (False, 1): 1}       # table 2: lambda_1 through the upper end
LOW = {(True, -1): 0, (True, 0): 0, (True, 1): 1, (False, -1): 1, (False, 0): 1, (False, 1): 0}       # lambda_2 through the lower end
def derivative(D, x, y, lx, ly, chi):
    near, far = min(lx[1], ly[1]), max(lx[1], ly[1]); c = lx[0] + (near - lx[0]) * np.sin(chi) ** 2; k = ((x[1] > 0) == (y[1] > 0), -1 if chi < 0 else 1 if chi > np.pi / 2 else 0)
    t, l = min(c, D[1]), max(c, D[1]); A = lambda a, b: part(a, b, D[0], t, c, D); B = lambda a, b: part(a, b, l, D[2], c, D)
    I1 = A(lx[0], t) if TOP[k] else 0.; q = t if TOP[k] else lx[0]; I1 += A(ly[0], q) if (x[0] > 0) == (y[0] > 0) else A(D[0], q) + A(D[0], ly[0])
    I2 = B(l, near) if LOW[k] else 0.; q = l if LOW[k] else near; I2 += B(q, far) if (x[2] > 0) == (y[2] > 0) else B(q, D[2]) + B(far, D[2])
    return (I1 - I2) / 2
def chain(seed, seconds=30):
    rng = np.random.default_rng(seed); t0 = time.time(); n = mono = 0; changes = {}
    while time.time() - t0 < seconds:
        a = np.sort(np.array([1, 1 + 3 * rng.random(), 1 + 5 * rng.random()]))
        if min(np.diff(a)) < .02: continue
        D = a * a; x, y = (u / np.linalg.norm(u) * a for u in rng.normal(size=(2, 3))); lx, ly = elliptic(D, x), elliptic(D, y)
        if lx[0] < ly[0]: x, y, lx, ly = y, x, ly, lx
        c0 = np.arcsin(np.sqrt((D[1] - lx[0]) / (min(lx[1], ly[1]) - lx[0]))); chi = np.concatenate([[1e-3], np.pi * np.arange(1, 120) / 120, [np.pi - 1e-3]]) - c0
        v = np.array([derivative(D, x, y, lx, ly, t) for t in chi]); k = int(np.sum(np.sign(v[1:]) != np.sign(v[:-1]))); changes[k] = changes.get(k, 0) + 1; d = np.diff(v); mono += bool(np.all(d > 0) or np.all(d < 0)); n += 1
    print('pairs', n, ' sign changes of S\' (number: pairs)', changes, ' monotone', mono)
if __name__ == '__main__':
    identity(); chain(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
