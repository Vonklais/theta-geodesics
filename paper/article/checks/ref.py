# -*- coding: utf-8 -*-
"""High-precision reference (gmpy2/MPFR) for the direct problem: same formulas as the article, any number of bits.
Checked against Taylor integration of the equations of motion (check_formulas.py)."""
import gmpy2
from gmpy2 import mpfr, sqrt, exp, sin, cos, sinh, cosh, rint
from functools import lru_cache

def setprec(bits):
    gmpy2.get_context().precision = bits

def PI():
    return gmpy2.const_pi()

@lru_cache(maxsize=None)
def gauss(n, bits):
    pi = PI(); xs, ws = [], []
    eps = mpfr(2) ** (-(bits - 8))
    for k in range(1, n + 1):
        x = cos(pi * (4 * k - 1) / (4 * n + 2))
        for _ in range(100):
            p0, p1 = mpfr(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            d = p1 / dp; x -= d
            if abs(d) < eps: break
        xs.append((1 - x) / 2); ws.append(1 / ((1 - x * x) * dp * dp))
    return xs, ws

CH1 = [((0, 0), (0, 1)), ((0, 1), (1, 0)), ((1, 0), (1, 1)), ((1, 0), (0, 1)), ((0, 1), (1, 1))]
CH2 = [((0, 0), (0, 1)), ((0, 1), (1, 0)), ((0, 1), (1, 1)), ((1, 0), (0, 1)), ((1, 0), (1, 1))]

class Ref:
    def __init__(self, D, x, v, bits=170, dc=None, series=None):
        """dc = c-D2 may be prescribed (then v only gives signs)"""
        setprec(bits); self.bits = bits
        self.D = D = [mpfr(d) for d in D]; D1, D2, D3 = D
        self.x = x = [mpfr(t) for t in x]; self.v = v = [mpfr(t) for t in v]
        al, be = D2 - D1, D3 - D2
        b = [x[i] * x[i] / D[i] for i in range(3)]; s = sum(b); b = [t / s for t in b]
        q = be * (b[0] + b[1]) - al * (b[1] + b[2]); r = al * be * b[1]; h = sqrt(q * q + 4 * r)
        if q >= 0: d2 = (q + h) / 2; d1 = r / d2
        else: d1 = (h - q) / 2; d2 = r / d1
        l1 = al * (al + be) * b[0] / (al + d2); u2 = be * (al + be) * b[2] / (be + d1)
        lam1, lam2 = D1 + l1, D3 - u2
        e = [x[i] * v[i] for i in range(3)]
        w1 = -(e[0] * d1 * (d1 + be) - e[1] * l1 * (d1 + be) - e[2] * l1 * d1)
        w2 = -(-e[0] * d2 * u2 - e[1] * (al + d2) * u2 + e[2] * (al + d2) * d2)
        if dc is None:
            t1 = w1 * w1 / (lam1 * l1 * d1 * (d1 + be)); t2 = w2 * w2 / (lam2 * (al + d2) * d2 * u2)
            f = (d1 + d2) / (t1 + t2); t1 *= f; t2 *= f
            dc = (d2 * t1 - d1 * t2) / (d1 + d2)
        else:
            dc = mpfr(dc); t1 = d1 + dc; t2 = d2 - dc
        self.dc = dc; self.c = c = D2 + dc; fam1 = self.fam1 = dc < 0
        s1, s2 = (1 if w1 >= 0 else -1), (1 if w2 >= 0 else -1)
        g = [D1, l1 + t1 if fam1 else al, abs(dc), be if fam1 else u2 + t2]
        R = [mpfr(0)]
        for t in g: R.append(R[-1] + t)
        i2 = 3 if fam1 else 2
        n = max(24, int(bits * 0.27)); xs, ws = gauss(n, bits)
        def dist(i, j):
            if i > j: i, j = j, i
            return sum(g[i:j], mpfr(0))
        def half(k, lower, tmax):
            il, ib = (k, k + 1) if lower else (k + 1, k)
            l, bb = R[il], R[ib]
            oth = [r for r in range(5) if r not in (il, ib)]
            li = [dist(il, r) for r in oth]; bi = [dist(ib, r) for r in oth]
            scale = min([mpfr(1)] + [sqrt(p / q) for p, q in zip(li, bi)])
            sl = dist(il, i2) * (1 if il < i2 else -1); sb = dist(ib, i2) * (1 if ib < i2 else -1)
            out = [mpfr(0)] * 4; hi = mpfr(tmax)
            while True:
                lo = hi / 2 if hi > scale else mpfr(0)
                H = hi - lo
                for xk, wk in zip(xs, ws):
                    t = lo + H * xk; t2 = t * t; qq = 1 / (1 + t2)
                    G = 2 * wk * H * sqrt((1 + t2) / ((li[0] + bi[0] * t2) * (li[1] + bi[1] * t2) * (li[2] + bi[2] * t2)))
                    S = (sl + sb * t2) * qq; lam = (l + bb * t2) * qq
                    out[0] += G; out[1] += G * S; out[2] += G * lam; out[3] -= G * lam * S
                if lo == 0: return out
                hi = lo
        add = lambda p, q: [a + b for a, b in zip(p, q)]
        J1 = add(half(3, True, 1), half(3, False, 1)); J3 = add(half(1, True, 1), half(1, False, 1))
        J2 = add(half(2, True, 1), half(2, False, 1)); J4 = add(half(0, True, 1), half(0, False, 1))
        up, dn = (t1 if fam1 else d1), l1
        if up <= dn: L1 = half(1, False, sqrt(up / dn)); n1 = 0
        else: L1 = half(1, True, sqrt(dn / up)); n1 = 1
        up, dn = u2, (d2 if fam1 else t2)
        if up <= dn: L2 = half(3, False, sqrt(up / dn)); n2 = 0
        else: L2 = half(3, True, sqrt(dn / up)); n2 = 1
        A = [2 * J1[0], -2 * J3[0], 2 * J1[1], -2 * J3[1]]; da = A[0] * A[3] - A[1] * A[2]
        Ai = [A[3] / da, -A[1] / da, -A[2] / da, A[0] / da]
        B = [2 * (J2[0] - J4[0]), -2 * J4[0], 2 * (J2[1] - J4[1]), -2 * J4[1]]; db = B[0] * B[3] - B[1] * B[2]
        self.Y = [Ai[0] * B[0] + Ai[1] * B[2], Ai[0] * B[1] + Ai[1] * B[3], Ai[2] * B[1] + Ai[3] * B[3]]
        self.Yi = [(B[3] * A[0] - B[1] * A[2]) / db, (B[3] * A[1] - B[1] * A[3]) / db, (B[0] * A[3] - B[2] * A[1]) / db]
        u = [2 * Ai[0], 2 * Ai[2]]; self.V = [2 * Ai[1], 2 * Ai[3]]
        self.U = [u[i] + D2 * self.V[i] for i in (0, 1)]
        self.W = [u[i] - dc * self.V[i] for i in (0, 1)]
        R0 = [s2 * (1 - 2 * n2) * L2[i] + s1 * (1 - 2 * n1) * L1[i] for i in (0, 1)]
        self.p0 = [mpfr(s2 * n2 - s1) / 2 + Ai[0] * R0[0] + Ai[1] * R0[1], mpfr(-s1 * n1) / 2 + Ai[2] * R0[0] + Ai[3] * R0[1]]
        r = J1[2] / J3[2]
        self.a = (J1[3] - r * J3[3]) / (r * J3[0] - J1[0]); self.r = r
        self.om = [t / self.a for t in self.U]; self.P0 = lam1 * lam2
        c1, c3 = (g[1] if fam1 else al + g[2]), (be + g[2] if fam1 else g[3])
        r4 = lambda t: sqrt(sqrt(t)); sx = lambda t: 1 if t >= 0 else -1
        self.k = [sx(x[0]) * sqrt(D1) * r4(D1 * c1 / (al * (al + be))), sx(x[1]) * s1 * sqrt(D2) * r4(D2 * g[2] / (al * be)),
                  sx(x[2]) * s1 * s2 * sqrt(D3) * r4(D3 * c3 / ((al + be) * be)), r4(c * c1 * g[2] * c3)]
        self.Pi = (-1 if fam1 else 1) * c1 * g[2] * c3; self.t = (t1, t2)
        small = lambda M: 2 * (M[0] * M[2] - M[1] ** 2) / (M[0] + M[2] + sqrt((M[0] - M[2]) ** 2 + 4 * M[1] ** 2))
        self.mu, self.mud = small(self.Y), small(self.Yi)
        self.dual = (self.mud > self.mu) if series is None else series == 'dual'
        self.build()
        T = self.sums(0, self.p0, self.V); self.F0 = T[1] / T[0]

    def build(self):
        M = self.Yi if self.dual else self.Y; pi = PI()
        rmax = mpfr(0)
        if self.dual: rmax = (M[0] + 2 * abs(M[1]) + M[2]) / 4
        cut = (sqrt(mpfr(self.bits + 10) * mpfr('0.6931') / pi) + sqrt(rmax)) ** 2; det = M[0] * M[2] - M[1] ** 2
        m1, m2 = int(sqrt(cut * M[2] / det)) + 2, int(sqrt(cut * M[0] / det)) + 2
        self.items = []
        for (a, b) in (CH1 if self.fam1 else CH2):
            o = b if self.dual else a; lst = []
            for p in range(-m1, m1 + 1):
                for q in range(-m2, m2 + 1):
                    k1, k2 = 2 * p + o[0], 2 * q + o[1]
                    e = (M[0] * k1 * k1 + 2 * M[1] * k1 * k2 + M[2] * k2 * k2) / 4
                    if e > cut: continue
                    if not self.dual and (k1 < 0 or (k1 == 0 and k2 < 0)): continue
                    w = exp(-pi * e)
                    if self.dual:
                        if ((a[0] * (k1 + b[0]) + a[1] * (k2 + b[1])) // 2) % 2: w = -w
                    elif k1 or k2: w *= 2
                    lst.append((w, k1, k2))
            self.items.append(lst)

    def sums(self, i, p, d=None, f=None):
        """value and derivatives along d, along f, along both of T_i; the dual form omits exp(-pi r Yi r) sqrt(det) but
        keeps its logarithmic derivative"""
        pi = PI(); a, b = (CH1 if self.fam1 else CH2)[i]
        T0 = T1 = T2 = T3 = mpfr(0)
        if self.dual:
            m = [int(rint(t)) for t in p]; r = [p[0] - m[0], p[1] - m[1]]; Yi = self.Yi
            z = [Yi[0] * r[0] + Yi[1] * r[1], Yi[1] * r[0] + Yi[2] * r[1]]
            ap = lambda q: [Yi[0] * q[0] + Yi[1] * q[1], Yi[1] * q[0] + Yi[2] * q[1]]
            dd = ap(d) if d else None; ff = ap(f) if f else None
            E1, E2 = {}, {}
            for w, k1, k2 in self.items[i]:
                if k1 not in E1: E1[k1] = exp(pi * k1 * z[0])
                if k2 not in E2: E2[k2] = exp(pi * k2 * z[1])
                e = w * E1[k1] * E2[k2]; T0 += e
                if d:
                    u = pi * (k1 * dd[0] + k2 * dd[1]); T1 += e * u
                    if f: q = pi * (k1 * ff[0] + k2 * ff[1]); T2 += e * q; T3 += e * u * q
            if (a[0] * m[0] + a[1] * m[1]) % 2: T0, T1, T2, T3 = -T0, -T1, -T2, -T3
            if d:
                gd = -2 * pi * (z[0] * d[0] + z[1] * d[1])
                if f:
                    gf = -2 * pi * (z[0] * f[0] + z[1] * f[1]); gdf = -2 * pi * (dd[0] * f[0] + dd[1] * f[1])
                    T3 = T3 + gd * T2 + gf * T1 + (gdf + gd * gf) * T0; T2 = T2 + gf * T0
                T1 = T1 + gd * T0
        else:
            C1, C2 = {}, {}
            q = [p[0] + mpfr(b[0]) / 2, p[1] + mpfr(b[1]) / 2]
            for w, k1, k2 in self.items[i]:
                if k1 not in C1: C1[k1] = (cos(pi * k1 * q[0]), sin(pi * k1 * q[0]))
                if k2 not in C2: C2[k2] = (cos(pi * k2 * q[1]), sin(pi * k2 * q[1]))
                x1, y1 = C1[k1]; x2, y2 = C2[k2]; x = w * (x1 * x2 - y1 * y2); y = w * (y1 * x2 + x1 * y2)
                T0 += x
                if d:
                    u = pi * (k1 * d[0] + k2 * d[1]); T1 -= u * y
                    if f: v = pi * (k1 * f[0] + k2 * f[1]); T2 -= v * y; T3 -= u * v * x
        return T0, T1, T2, T3

    def phase(self, eta):
        q = []
        for i in (0, 1):
            t = self.p0[i] + self.U[i] * eta; q.append(t - 2 * rint(t / 2))
        return q

    def solve(self, s):
        s = mpfr(s); u = mpfr(0); lo = hi = None
        tol = mpfr(2) ** (-(self.bits - 20)) * (1 + abs(s))
        for it in range(400):
            p = self.phase((s + u) / self.a); T = self.sums(0, p, self.U, self.V)
            FU = T[3] / T[0] - T[1] * T[2] / T[0] ** 2; rho = u + T[2] / T[0] - self.F0
            if rho > 0: hi = u
            else: lo = u
            nu = u - rho / (1 + FU / self.a)
            if lo is not None and hi is not None and not (lo <= nu <= hi): nu = (lo + hi) / 2
            if abs(nu - u) < tol: u = nu; break
            u = nu
        self.its = it
        return (s + u) / self.a

    def position(self, s, reduced=False):
        eta = self.solve(s); p = self.phase(eta); T = self.sums(0, p, self.U, self.V)
        P = self.a + T[3] / T[0] - T[1] * T[2] / T[0] ** 2
        X, V = [], []
        for i in range(3):
            q = self.sums(i + 1, p, self.U)
            X.append(self.k[i] * q[0] / T[0]); V.append(self.k[i] * (q[1] - q[0] * T[1] / T[0]) / T[0] / P)
        if not reduced: return X, V
        q = self.sums(4, p, self.W); q0 = self.sums(4, self.p0, self.U, self.W); t0 = self.sums(0, self.p0)[0]
        kap = self.Pi * self.P0 / (self.t[0] * self.t[1]) - (q0[3] / q0[0] - q0[1] * q0[2] / q0[0] ** 2)
        m = self.k[3] ** 2 / self.Pi * (q0[0] * q[1] - q[0] * q0[2] + kap * eta * q0[0] * q[0]) / (t0 * T[0])
        return X, V, m
