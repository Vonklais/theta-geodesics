# -*- coding: utf-8 -*-
"""Inverse problem prototype (works in float or mpmath, depending on `ctx`).
Unknown: theta, c = cl + (cr-cl) sin^2(theta), cl = lambda1(x), cr = min(lambda2(x), lambda2(y)).
Phi(c) = int_{path of lambda1} f0 - int_{path of lambda2} f0,  f0 = sqrt(lambda/(|c-lambda| |prod(lambda-Di)|)),
S(c)   = 1/2 int_{both paths} f1,  f1 = sqrt(lambda |c-lambda| / |prod|),   dS/dc = Phi/4."""
from mpmath import mp, mpf
import mpmath as mpm
from jac import gl

class Inv:
    def __init__(self, D, x, y, n=None):
        self.D = [mpf(d) for d in D]
        self.n = n or max(16, int(mp.dps * 0.9))
        x = [mpf(t) for t in x]; y = [mpf(t) for t in y]
        lx, ly = self.lam(x), self.lam(y)
        self.swapped = lx[0] < ly[0]
        if self.swapped:
            x, y, lx, ly = y, x, ly, lx
        self.x, self.y, self.lx, self.ly = x, y, lx, ly
        D1, D2, D3 = self.D
        self.cl, self.cr = lx[0], min(lx[1], ly[1])
        self.same = (x[1] >= 0) == (y[1] >= 0)
        self.near = x if lx[1] <= ly[1] else y       # end point nearer to the lower end of lambda2
        self.thD = mpm.asin(mpm.sqrt((D2 - self.cl) / (self.cr - self.cl))) if self.cr > self.cl else mpf(0)

    def lam(self, x):
        D1, D2, D3 = self.D
        P = D1 * D2 * D3 * sum(a * a / (d * d) for a, d in zip(x, self.D))
        S = sum(self.D) - sum(a * a for a in x)
        q = mpm.sqrt(max(S * S - 4 * P, mpf(0)))
        return (S - q) / 2, (S + q) / 2

    # integrals over [a,b] inside [l,h] (h or l may equal c); returns (int f0, d/dc of it, int f1)
    def piece(self, which, a, b, c):
        """which=1: lambda1 in [D1, min(c,D2)], which=2: lambda2 in [max(c,D2), D3]"""
        D1, D2, D3 = self.D
        if b < a: a, b = b, a
        if a == b: return (mpf(0),) * 3
        if which == 1: l, h = D1, min(c, D2)
        else: l, h = max(c, D2), D3
        mid = (l + h) / 2
        out = [mpf(0)] * 3
        if a < mid:
            r = self.half(l, h, a, min(b, mid), c)
            out = [p + q for p, q in zip(out, r)]
        if b > mid:
            r = self.half(h, l, b, max(a, mid), c)
            out = [p + q for p, q in zip(out, r)]
        return out

    def half(self, l, b, u, v, c):
        """from the end l (other end b) between points u (closer to l) and v; variable t: lam=(l+b t^2)/(1+t^2)"""
        D1, D2, D3 = self.D
        ta = mpm.sqrt(abs(u - l) / abs(b - u)); tb = mpm.sqrt(abs(v - l) / abs(b - v))
        roots = [r for r in (D1, D2, D3, c)]
        # remove l and b from the list of roots
        for r in (l, b):
            k = min(range(len(roots)), key=lambda i: abs(roots[i] - r)); roots.pop(k)
        li = [abs(l - r) for r in roots]; bi = [abs(b - r) for r in roots]
        scale = min([mpf(1)] + [mpm.sqrt(p / q) if q > 0 else mpf(1) for p, q in zip(li, bi)])
        xs, ws = gl(self.n, mp.prec)
        cuts = [tb]
        while cuts[-1] > max(scale, 2 * ta) and len(cuts) < 500:
            cuts.append(cuts[-1] / 2)
        if cuts[-1] > ta: cuts.append(ta)
        base_c = (l == c)
        F0 = F0c = F1 = mpf(0)
        for hi, lo in zip(cuts[:-1], cuts[1:]):
            H = hi - lo
            for xk, wk in zip(xs, ws):
                t = lo + H * xk; t2 = t * t
                lam = (l + b * t2) / (1 + t2)
                q = [p + s * t2 for p, s in zip(li, bi)]
                g = 2 * mpm.sqrt(lam / (q[0] * q[1])) * wk * H
                F0 += g
                F1 += g * abs(c - lam)
                if base_c:
                    d = 1 / (l + b * t2)
                    for r, qq in zip(roots, q):
                        d -= (1 if l > r else -1) / qq
                    F0c += g * d / 2
                else:
                    F0c += -g / (2 * (c - lam)) if lam < c else g / (2 * (lam - c))
        if base_c:
            # moving limits t(u), t(v)
            for p, sg in ((v, 1), (u, -1)):
                tp = mpm.sqrt(abs(p - l) / abs(b - p))
                if tp == 0: continue
                t2 = tp * tp
                lam = (l + b * t2) / (1 + t2)
                qq = [r1 + s * t2 for r1, s in zip(li, bi)]
                g = 2 * mpm.sqrt(lam / (qq[0] * qq[1]))
                # dt/dc : t^2=(p-l)/(b-p)  (signs cancel)  -> 2t dt = -dl/(b-p)
                F0c += sg * g * (-1 / (b - p)) / (2 * tp)
        return [F0, F0c, F1]

    def types(self, th):
        a = (th < 0) == self.same        # lambda1 first goes to its upper end
        b = (th > mpm.pi / 2) == self.same  # lambda2 goes through its lower end
        return a, b

    def evaluate(self, th):
        D1, D2, D3 = self.D
        c = self.cl + (self.cr - self.cl) * mpm.sin(th) ** 2
        a, b = self.types(th)
        lx, ly, x, y = self.lx, self.ly, self.x, self.y
        top, bot = min(c, D2), max(c, D2)
        A = [mpf(0)] * 3; B = [mpf(0)] * 3
        add = lambda R, r, k=1: [p + k * q for p, q in zip(R, r)]
        # path of lambda1
        if a:
            A = add(A, self.piece(1, lx[0], top, c), 2)
        if (x[0] >= 0) == (y[0] >= 0):
            A = add(A, self.piece(1, ly[0], lx[0], c))
        else:
            A = add(A, self.piece(1, D1, lx[0], c)); A = add(A, self.piece(1, D1, ly[0], c))
        # path of lambda2 (omega in the half plane; X3>0 or <0)
        s3 = (x[2] >= 0) == (y[2] >= 0)
        if not b:
            if s3:
                B = add(B, self.piece(2, lx[1], ly[1], c))
            else:
                B = add(B, self.piece(2, lx[1], D3, c)); B = add(B, self.piece(2, ly[1], D3, c))
        else:
            if s3:
                B = add(B, self.piece(2, bot, lx[1], c)); B = add(B, self.piece(2, bot, ly[1], c))
            else:   # through the lower end on the side of the nearer point, then over D3 to the other
                near, far = min(lx[1], ly[1]), max(lx[1], ly[1])
                B = add(B, self.piece(2, bot, near, c))
                B = add(B, self.piece(2, bot, D3, c)); B = add(B, self.piece(2, far, D3, c))
        Phi = A[0] - B[0]; Phic = A[1] - B[1]; S = (A[2] + B[2]) / 2
        return c, Phi, Phic, S, a, b

    def solve(self, tol=None, verbose=False, maxit=200):
        tol = tol or mpf(10) ** (-mp.dps + 5)
        lo, hi = -self.thD, mpm.pi - self.thD
        sgn = -1 if self.same else 1            # sign of Phi at the left end: same: +inf at lo, opposite: -inf
        th = mpm.pi / 4
        it = 0
        while True:
            it += 1
            c, Phi, Phic, S, a, b = self.evaluate(th)
            f = Phi * sgn            # increasing function of theta (at the root)
            if verbose: print(it, mpm.nstr(th, 12), mpm.nstr(c, 15), mpm.nstr(Phi, 6), a, b)
            if f > 0: hi = th
            else: lo = th
            d = Phic * (self.cr - self.cl) * mpm.sin(2 * th) * sgn
            new = th - f / d if d != 0 else (lo + hi) / 2
            if not (lo < new < hi): new = (lo + hi) / 2
            if abs(new - th) < tol or it >= maxit or hi - lo < tol: break
            th = new
        self.th, self.c, self.S, self.it, self.a, self.b, self.Phic = th, c, S, it, a, b, Phic
        psi = lambda l: mpm.sqrt((c - l[0]) * (l[1] - c))
        self.m = abs(psi(self.lx) * psi(self.ly) * Phic)
        return S

    # unit vectors along the coordinate lines
    def frame(self, X, lam):
        D = self.D
        E = []
        for j in (0, 1):
            y = [X[i] / (D[i] - lam[j]) for i in range(3)]
            n = mpm.sqrt(sum(t * t for t in y))
            # direction of increasing lambda_j:  dX_i/dlambda_j = -X_i/(2(D_i-lambda_j))
            E.append([-t / n for t in y])
        return E

    def directions(self):
        """unit velocities at the two given points, along the motion from x to y (in the internal order)"""
        c, a, b = self.c, self.a, self.b
        res = []
        D1, D2, D3 = self.D
        lx, ly, x, y = self.lx, self.ly, self.x, self.y
        # signs of lambda' at x
        s1x = 1 if a else -1
        same1 = (x[0] >= 0) == (y[0] >= 0)
        s1y = -1 if same1 else 1
        s3 = (x[2] >= 0) == (y[2] >= 0)
        if not b:
            if s3: s2x = s2y = 1 if ly[1] > lx[1] else -1
            else: s2x, s2y = 1, -1
        else:
            if s3: s2x, s2y = -1, 1
            else:
                if lx[1] <= ly[1]: s2x, s2y = -1, -1   # x near: down, up over D3, down to y
                else: s2x, s2y = 1, 1                  # y near: up over D3, down to bottom, up to y
        for X, l, s1, s2 in ((x, lx, s1x, s2x), (y, ly, s1y, s2y)):
            e1, e2 = self.frame(X, l)
            a1 = s1 * mpm.sqrt((c - l[0]) / (l[1] - l[0])); a2 = s2 * mpm.sqrt((l[1] - c) / (l[1] - l[0]))
            res.append([a1 * p + a2 * q for p, q in zip(e1, e2)])
        return res
