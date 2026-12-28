# -*- coding: utf-8 -*-
"""Independent check: Taylor integration of X''=-k D^-1 X together with the Jacobi equation m''=-K m."""
from mpmath import mp, mpf, fabs, sqrt

def conv(a, b, n):
    return sum(a[j] * b[n - j] for j in range(n + 1))

def step_series(D, X, V, ms, order):
    """Taylor coefficients in arc length. ms: list of (m, m') pairs for the Jacobi equation."""
    x = [[X[i]] for i in range(3)]
    v = [[V[i]] for i in range(3)]
    m = [[a] for a, b in ms]
    dm = [[b] for a, b in ms]
    G, H, k, K = [], [], [], []       # G=sum x^2/D^2, H=sum v^2/D, k=H/G, K=1/(prodD*G^2)
    pD = D[0] * D[1] * D[2]
    G2 = []
    for n in range(order):
        G.append(sum(conv(x[i], x[i], n) / D[i] ** 2 for i in range(3)))
        H.append(sum(conv(v[i], v[i], n) / D[i] for i in range(3)))
        k.append((H[n] - sum(k[j] * G[n - j] for j in range(n))) / G[0])
        G2.append(conv(G, G, n))
        K.append(((1 / pD if n == 0 else 0) - sum(K[j] * G2[n - j] for j in range(n))) / G2[0])
        for i in range(3):
            x[i].append(v[i][n] / (n + 1))
        for i in range(3):
            v[i].append(-conv(k, x[i], n) / D[i] / (n + 1))
        for q in range(len(ms)):
            m[q].append(dm[q][n] / (n + 1))
        for q in range(len(ms)):
            dm[q].append(-conv(K, m[q], n) / (n + 1))
    return x, v, m, dm

def horner(c, h):
    r = mpf(0)
    for a in reversed(c):
        r = r * h + a
    return r

def integrate(D, X, V, s, order=None, ms=((0, 1), (1, 0))):
    """returns X(s), V(s), [(m,m')...]"""
    D = [mpf(d) for d in D]
    X = [mpf(t) for t in X]
    V = [mpf(t) for t in V]
    ms = [(mpf(a), mpf(b)) for a, b in ms]
    order = order or int(mp.dps * 1.1) + 10
    s = mpf(s)
    sgn = 1 if s >= 0 else -1
    rest = fabs(s)
    while rest > 0:
        x, v, m, dm = step_series(D, X, V, ms, order)
        big = max(max(fabs(c[order]), fabs(c[order - 1])) for c in x + v + m + dm)
        h = (mpf(10) ** (-mp.dps - 3) / big) ** (mpf(1) / order) if big > 0 else mpf(1)
        h = min(h, rest)
        X = [horner(c, sgn * h) for c in x]
        V = [horner(c, sgn * h) for c in v]
        ms = [(horner(a, sgn * h), horner(b, sgn * h)) for a, b in zip(m, dm)]
        rest -= h
    return X, V, ms
