# -*- coding: utf-8 -*-
"""Theta solution of the Jacobi problem in mpmath, written from the article's formulas.
Everything here is high precision; it is used to check formulas and to make references."""
from mpmath import mp, mpf, matrix, sqrt, cos, sin, exp, pi, log, tan, atan2, sign, floor, nint, fabs
import mpmath as mpm
from functools import lru_cache

@lru_cache(maxsize=None)
def gl(n, prec):
    """Gauss-Legendre nodes and weights on [0,1]."""
    with mp.workprec(prec + 20):
        xs, ws = [], []
        for k in range(1, n + 1):
            x = cos(pi * (k - mpf(1) / 4) / (n + mpf(1) / 2))
            for _ in range(200):
                p0, p1 = mpf(1), x
                for j in range(2, n + 1):
                    p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if fabs(dx) < mpf(2) ** (-(prec + 5)):
                    break
            xs.append((1 - x) / 2)
            ws.append(1 / ((1 - x * x) * dp * dp))
        return xs, ws

def halfint(l, b, others, tmax, fs, n=None):
    """int over z from l towards b, z=(l+b t^2)/(1+t^2), t in [0,tmax], of f(z)/sqrt|P5|, P5 = prod over 5 roots.
    others: the three remaining roots.  Differences are formed directly (enough guard digits assumed)."""
    n = n or max(30, int(mp.dps * 0.9))
    xs, ws = gl(n, mp.prec)
    li = [fabs(l - e) for e in others]
    bi = [fabs(b - e) for e in others]
    if tmax == 0:
        return [mpf(0) for _ in fs]
    scale = min([mpf(1)] + [sqrt(p / q) for p, q in zip(li, bi)])
    cuts = [tmax]
    while cuts[-1] > scale and len(cuts) < 400:
        cuts.append(cuts[-1] / 2)
    cuts.append(mpf(0))
    tot = [mpf(0) for _ in fs]
    for hi, lo in zip(cuts[:-1], cuts[1:]):
        h = hi - lo
        for xk, wk in zip(xs, ws):
            t = lo + h * xk
            t2 = t * t
            pr = mpf(1)
            for p, q in zip(li, bi):
                pr *= p + q * t2
            g = 2 * sqrt((1 + t2) / pr) * wk * h
            z = (l + b * t2) / (1 + t2)
            for i, f in enumerate(fs):
                tot[i] += g * f(z)
    return tot

def full(l, b, others, fs):
    a = halfint(l, b, others, mpf(1), fs)
    c = halfint(b, l, others, mpf(1), fs)
    return [p + q for p, q in zip(a, c)]

def partial(l, b, z, others, fs):
    """integral from l to z inside [l,b] (absolute values of dz)"""
    d, dp = fabs(z - l), fabs(b - z)
    if d <= dp:
        return halfint(l, b, others, sqrt(d / dp), fs)
    tot = full(l, b, others, fs)
    rest = halfint(b, l, others, sqrt(dp / d), fs)
    return [p - q for p, q in zip(tot, rest)]

ONE = lambda z: mpf(1)
ID = lambda z: z

class Line:
    """Regular geodesic. D = (D1<D2<D3), x on the ellipsoid, v unit tangent."""
    def __init__(self, D, x, v, c=None, lam=None, sig=None):
        self.D = D = [mpf(d) for d in D]
        self.x = x = [mpf(t) for t in x]
        self.v = v = [mpf(t) for t in v]
        D1, D2, D3 = D
        P = D1 * D2 * D3 * sum(a * a / (d * d) for a, d in zip(x, D))
        self.c = c = P * sum(a * a / d for a, d in zip(v, D)) if c is None else mpf(c)
        S = sum(D) - sum(a * a for a in x)
        disc = sqrt(S * S - 4 * P)
        l1, l2 = (S - disc) / 2, (S + disc) / 2
        self.lam = l1, l2 = lam or (l1, l2)
        w = []
        for l in (l1, l2):
            s = mpf(0)
            for i in range(3):
                pr = x[i] * v[i]
                for k in range(3):
                    if k != i:
                        pr *= l - D[k]
                s += pr
            w.append(-s)
        self.w = w
        self.sig = s1, s2 = sig or (int(sign(w[0])), int(sign(w[1])))
        self.e = e = sorted([-D3, -D2, -D1, -c, mpf(0)])
        self.J = []
        for j in range(4):
            oth = [e[k] for k in range(5) if k not in (j, j + 1)]
            self.J.append(full(e[j], e[j + 1], oth, [ONE, ID]))
        J1, J2, J3, J4 = self.J
        A = matrix([[2 * J1[0], -2 * J3[0]], [2 * J1[1], -2 * J3[1]]])
        Ai = A ** -1
        Bm = matrix([[2 * (J2[0] - J4[0]), -2 * J4[0]], [2 * (J2[1] - J4[1]), -2 * J4[1]]])
        self.A, self.Ai, self.Bm = A, Ai, Bm
        self.Y = Ai * Bm
        self.U = [2 * Ai[0, 0], 2 * Ai[1, 0]]
        self.V = [2 * Ai[0, 1], 2 * Ai[1, 1]]
        z1, z2 = -l1, -l2
        I2 = partial(e[0], e[1], z2, [e[2], e[3], e[4]], [ONE, ID])
        I1 = partial(e[2], e[3], z1, [e[0], e[1], e[4]], [ONE, ID])
        rhs = matrix([s2 * I2[i] - s1 * (J1[i] - I1[i]) for i in range(2)])
        p0 = Ai * rhs
        self.rhs = rhs
        self.p0 = [p0[0], p0[1]]
        # characteristics (2alpha | 2beta)
        fam1 = c < D2
        self.ch = {0: ((0, 0), (0, 1)), 1: ((0, 1), (1, 0)),
                   2: ((1, 0), (1, 1)) if fam1 else ((0, 1), (1, 1)), 3: ((1, 0), (0, 1)),
                   'c': ((0, 1), (1, 1)) if fam1 else ((1, 0), (1, 1))}
        sg = [int(sign(x[0])), s1 * int(sign(x[1])), s1 * s2 * int(sign(x[2]))]
        self.k = []
        for i in range(3):
            den = mpf(1)
            for j in range(3):
                if j != i:
                    den *= fabs(D[i] - D[j])
            self.k.append(sg[i] * mpm.root(D[i] ** 3 * fabs(D[i] - c) / den, 4))
        self.kc = mpm.root(c * fabs((D1 - c) * (D2 - c) * (D3 - c)), 4)
        self.N = 12

    def T(self, name, p, ders=()):
        """direct series; ders: list of direction vectors, returns product of derivatives along them"""
        (a1, a2), (b1, b2) = self.ch[name]
        Y = self.Y
        tot = mpf(0)
        N = self.N
        for m1 in range(-N, N + 1):
            for m2 in range(-N, N + 1):
                n1, n2 = m1 + mpf(a1) / 2, m2 + mpf(a2) / 2
                q = Y[0, 0] * n1 * n1 + (Y[0, 1] + Y[1, 0]) * n1 * n2 + Y[1, 1] * n2 * n2
                if pi * q > mp.prec * 0.8 + 20:
                    continue
                ph = 2 * pi * (n1 * (p[0] + mpf(b1) / 2) + n2 * (p[1] + mpf(b2) / 2))
                f = exp(-pi * q)
                for d in ders:
                    f *= 2 * pi * (n1 * d[0] + n2 * d[1])
                r = len(ders) % 4
                trig = [cos(ph), -sin(ph), -cos(ph), sin(ph)][r]
                tot += f * trig
        return tot

    def Tdual(self, name, p, N=6):
        """Poisson dual series"""
        (a1, a2), (b1, b2) = self.ch[name]
        Yi = self.Bm ** -1 * self.A
        det = self.Y[0, 0] * self.Y[1, 1] - self.Y[0, 1] * self.Y[1, 0]
        tot = mpf(0)
        q1, q2 = p[0] + mpf(b1) / 2, p[1] + mpf(b2) / 2
        c1, c2 = int(nint(q1)), int(nint(q2))
        for m1 in range(c1 - N, c1 + N + 1):
            for m2 in range(c2 - N, c2 + N + 1):
                u, w = q1 - m1, q2 - m2
                q = Yi[0, 0] * u * u + (Yi[0, 1] + Yi[1, 0]) * u * w + Yi[1, 1] * w * w
                s = -1 if (a1 * m1 + a2 * m2) % 2 else 1
                tot += s * exp(-pi * q)
        return tot / sqrt(det)

    def phase(self, eta):
        return [self.p0[0] + self.U[0] * eta, self.p0[1] + self.U[1] * eta]

    def X(self, eta, dual=False):
        p = self.phase(eta)
        T = self.Tdual if dual else self.T
        t0 = T(0, p)
        return [self.k[i] * T(i + 1, p) / t0 for i in range(3)]

    def setup_arc(self):
        D1, D2, D3 = self.D
        P0 = self.lam[0] * self.lam[1]
        p = self.p0
        t0, tu, tv, tuv = self.T(0, p), self.T(0, p, [self.U]), self.T(0, p, [self.V]), self.T(0, p, [self.U, self.V])
        self.F0 = tv / t0
        self.a = P0 - (tuv / t0 - tu * tv / t0 ** 2)

    def ell(self, eta):
        p = self.phase(eta)
        return self.a * eta + self.T(0, p, [self.V]) / self.T(0, p) - self.F0

    def eta_of_s(self, s):
        eta = mpf(s) / self.a
        for _ in range(60):
            p = self.phase(eta)
            t0, tu, tv, tuv = self.T(0, p), self.T(0, p, [self.U]), self.T(0, p, [self.V]), self.T(0, p, [self.U, self.V])
            f = self.a * eta + tv / t0 - self.F0 - s
            df = self.a + tuv / t0 - tu * tv / t0 ** 2
            step = f / df
            eta -= step
            if fabs(step) < mpf(10) ** (-mp.dps + 6):
                break
        return eta

def rhs_ode(D, y):
    X, V = y[:3], y[3:6]
    num = sum(V[i] ** 2 / D[i] for i in range(3))
    den = sum(X[i] ** 2 / D[i] ** 2 for i in range(3))
    k = -num / den
    return list(V) + [k * X[i] / D[i] for i in range(3)]
