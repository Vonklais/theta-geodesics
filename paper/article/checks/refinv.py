# -*- coding: utf-8 -*-
"""High-precision reference for the inverse problem (gmpy2).  The chain of paths and the equation are those of the article."""
import gmpy2
from gmpy2 import mpfr, sqrt, sin, cos, asin
from ref import gauss, setprec, PI

class RefInv:
    def __init__(self, D, x, y, bits=170):
        setprec(bits); self.bits = bits
        D = [mpfr(t) for t in D]
        def proj(p):
            p = [mpfr(t) for t in p]; n = sqrt(sum(a * a / d for a, d in zip(p, D))); return [a / n for a in p]
        x, y = proj(x), proj(y)
        self.D = D; self.al, self.be = D[1] - D[0], D[2] - D[1]
        X, C = [x, y], [self.coord(x), self.coord(y)]
        self.swapped = C[0][1] > C[1][1]                      # D2-lambda1 larger at x
        if self.swapped: X.reverse(); C.reverse()
        self.X, self.C = X, C
        sg = lambda t: 1 if t >= 0 else -1
        self.same = [sg(X[0][i]) == sg(X[1][i]) for i in range(3)]
        self.near = 0 if (C[0][2] < C[1][2] if abs(C[0][2] - C[1][2]) > abs(C[0][3] - C[1][3]) else C[0][3] >= C[1][3]) else 1
        self.cl, self.cr = -C[0][1], C[self.near][2]; self.len = self.cr - self.cl
        n = max(24, int(bits * 0.27)); self.xs, self.ws = gauss(n, bits)
        self.solve()

    def coord(self, x):
        D, al, be = self.D, self.al, self.be
        b = [x[i] * x[i] / D[i] for i in range(3)]
        q = be * (b[0] + b[1]) - al * (b[1] + b[2]); r = al * be * b[1]; h = sqrt(q * q + 4 * r)
        if q >= 0: d2 = (q + h) / 2; d1 = r / d2 if d2 > 0 else mpfr(0)
        else: d1 = (h - q) / 2; d2 = r / d1
        return (al * (al + be) * b[0] / (al + d2), d1, d2, be * (al + be) * b[2] / (be + d1))   # l1,d1,d2,u2

    def quad(self, l, b, li, bi, sg, cl, cb, atc, which, ta, tb):
        """returns f0, df0/dc, f1 over t in [ta,tb]"""
        if not tb > ta: return [mpfr(0)] * 3
        scale = sqrt(min(mpfr(1), l / b, li[0] / bi[0], li[1] / bi[1]))
        F = [mpfr(0)] * 3; hi = tb; stop = max(scale, 2 * ta)
        while True:
            lo = hi / 2 if hi > stop else ta
            H = hi - lo
            for xk, wk in zip(self.xs, self.ws):
                t = lo + H * xk; t2 = t * t; q = 1 / (1 + t2); L = l + b * t2
                q0, q1 = li[0] + bi[0] * t2, li[1] + bi[1] * t2
                g = 2 * H * wk * sqrt(L * q / (q0 * q1)); d = (cl + cb * t2) * q
                F[0] += g; F[2] += g * d
                F[1] += g * (1 / L - sg[0] / q0 - sg[1] / q1) / 2 if atc else (-g / d / 2 if which == 0 else g / d / 2)
            if lo == ta: break
            hi = lo
        if atc:
            for t, s in ((tb, -1), (ta, 1)):
                if t > 0:
                    t2 = t * t; L = l + b * t2
                    F[1] += s * 2 * sqrt(L / ((1 + t2) * (li[0] + bi[0] * t2) * (li[1] + bi[1] * t2))) * (1 + t2) / (2 * t * (-cb if which == 0 else cb))
        return F

    def eval(self, chi):
        D, al, be = self.D, self.al, self.be; Z = mpfr(0); O = mpfr(1)
        s2 = sin(chi) ** 2; c2 = 1 - s2
        dc = self.cl + self.len * s2 if s2 < 0.5 else self.cr - self.len * c2
        c = D[1] + dc; f1 = dc < 0; ad = abs(dc)
        top, bot = min(c, D[1]), max(c, D[1])
        C = self.C; N, R = C[self.near], C[1 - self.near]
        t1 = chi < 0; t2 = chi > PI() / 2
        a, b = t1 == self.same[1], t2 == self.same[1]
        A, B = [Z] * 3, [Z] * 3
        # descriptions of the four halves: (l,b,li,bi,sg,cl,cb,atc)
        wt, wb = top - D[0], D[2] - bot
        side = [(D[0], top, [wt + ad, al + be], [ad, D[2] - top], (0, 0), c - D[0], abs(c - top), False),
                (top, D[0], [ad, D[2] - top], [wt + ad, al + be], (-1, -1), abs(c - top), c - D[0], f1),
                (bot, D[2], [ad, bot - D[0]], [wb + ad, al + be], (1, 1), abs(c - bot), D[2] - c, not f1),
                (D[2], bot, [wb + ad, al + be], [ad, bot - D[0]], (0, 0), D[2] - c, abs(c - bot), False)]
        def piece(w, p, q, mult, acc):
            # p,q: (distance to the lower end, to the upper end)
            if p[0] > q[0]: p, q = q, p
            r = [Z] * 3
            if p[0] < p[1]:
                r = self.quad(*side[2 * w], w, sqrt(p[0] / p[1]), sqrt(q[0] / q[1]) if q[0] < q[1] else O)
            if q[0] >= q[1]:
                r2 = self.quad(*side[2 * w + 1], w, sqrt(q[1] / q[0]), O if p[0] < p[1] else sqrt(p[1] / p[0]))
                r = [u + v for u, v in zip(r, r2)]
            return [u + mult * v for u, v in zip(acc, r)]
        lamx = [(C[i][0], (dc + C[i][1]) if f1 else C[i][1]) for i in (0, 1)]        # lambda1: to D1, to top
        lam2 = [(K[2] if f1 else K[2] - dc, K[3]) for K in (N, R)]                     # lambda2: to bot, to D3
        L1, U1 = (Z, wt), (wt, Z); L2, U2 = (Z, wb), (wb, Z)
        if a: A = piece(0, lamx[0], U1, 2, A)
        if self.same[0]: A = piece(0, lamx[1], lamx[0], 1, A)
        else: A = piece(0, L1, lamx[0], 1, A); A = piece(0, L1, lamx[1], 1, A)
        if not b:
            if self.same[2]: B = piece(1, lam2[0], lam2[1], 1, B)
            else: B = piece(1, lam2[0], U2, 1, B); B = piece(1, lam2[1], U2, 1, B)
        else:
            B = piece(1, L2, lam2[0], 1, B)
            if self.same[2]: B = piece(1, L2, lam2[1], 1, B)
            else: B = piece(1, L2, U2, 1, B); B = piece(1, lam2[1], U2, 1, B)
        self.dc, self.a, self.b = dc, a, b
        return A[0] - B[0], A[1] - B[1], (A[2] + B[2]) / 2

    def solve(self):
        chi0 = asin(sqrt(self.C[0][1] / self.len)); lo, hi = -chi0, PI() - chi0; chi = PI() / 4
        sn = -1 if self.same[1] else 1; tol = mpfr(2) ** (-(self.bits * 2 // 3)); self.it = 0
        for _ in range(400):
            self.it += 1
            Phi, Phic, S = self.eval(chi); f = sn * Phi; d = sn * Phic * self.len * sin(2 * chi)
            if f > 0: hi = chi
            else: lo = chi
            if d > 0 and abs(f / d) < tol: chi -= f / d; break
            new = chi - f / d if d > 0 else (lo + hi) / 2
            if not (lo < new < hi): new = (lo + hi) / 2
            if hi - lo < tol: break
            chi = new
        self.chi = chi; Phi, Phic, S = self.eval(chi); self.s = S; self.dcs = self.dc
        C = self.C; dc = self.dc
        t = [(dc + K[1], K[2] - dc) for K in C]; self.m = sqrt(abs(t[0][0] * t[0][1] * t[1][0] * t[1][1])) * abs(Phic)
        a1 = 1 if self.a else -1; b1 = -1 if self.same[0] else 1
        if not self.b:
            if self.same[2]: a2 = b2 = 1 if self.near == 0 else -1
            else: a2, b2 = 1, -1
        elif self.same[2]: a2, b2 = -1, 1
        else: a2 = b2 = -1 if self.near == 0 else 1
        v = [self.vel(0, t[0], a1, a2), self.vel(1, t[1], b1, b2)]
        if self.swapped: v = [[-p for p in v[1]], [-p for p in v[0]]]
        self.vx, self.vy = v

    def vel(self, n, t, s1, s2):
        l1, d1, d2, u2 = self.C[n]; al, be, D = self.al, self.be, self.D; g = d1 + d2; Z = mpfr(0)
        q1 = s1 * sqrt(max(t[0], Z) / g); q2 = s2 * sqrt(max(t[1], Z) / g)
        e = [((al + d2) * d1 * (d1 + be) / (al * (al + be)), l1 * d2 * u2 / (al * (al + be))),
             (d2 * l1 * (d1 + be) / (al * be), d1 * (al + d2) * u2 / (al * be)),
             (u2 * l1 * d1 / (be * (al + be)), (d1 + be) * (al + d2) * d2 / (be * (al + be)))]
        z = [(1, 1), (-1, 1), (-1, -1)]; lam1, lam2 = D[1] - d1, D[1] + d2
        return [(1 if self.X[n][i] >= 0 else -1) * sqrt(D[i]) * (q1 * z[i][0] * sqrt(e[i][0] / (lam1 * g)) + q2 * z[i][1] * sqrt(e[i][1] / (lam2 * g))) for i in range(3)]
