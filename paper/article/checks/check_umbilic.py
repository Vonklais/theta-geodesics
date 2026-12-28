# -*- coding: utf-8 -*-
"""Umbilic geodesics: the formulas of the article against Taylor integration; the constant Delta against Hart (1849) and Roberts (1850);
the identities used in the proof."""
from mpmath import mp, mpf, mpc, sqrt, quad, pi, exp, sin, cos, asin, log, cot, diff, nstr, ellipk, ellipf, jtheta
from taylor import integrate
mp.dps = 40
I = mpc(0, 1)
class Umbilic:
    def __init__(self, D):
        D1, D2, D3 = self.D = [mpf(d) for d in D]; self.kappa = sqrt(D2 * (D2 - D1) * (D3 - D2))
        f = lambda t: 2 / sqrt(D3 - D1 * sin(t) ** 2); g = lambda t: 2 / sqrt(D1 + (D3 - D1) * sin(t) ** 2)      # dlambda/sqrt|F| on (0,D1) and (D1,D3)
        A = self.A = quad(f, [0, pi / 2]) / pi; self.B = -2 / A * quad(g, [0, pi / 4, pi / 2])
        self.h0 = -quad(g, [asin(sqrt((D2 - D1) / (D3 - D1))), pi / 2]) / A; self.h = self.h0 + pi * I
        self.C = self.kappa / pi * quad(lambda t: f(t) / (D1 * sin(t) ** 2 - D2), [0, pi / 2])
        self.H = -quad(lambda t: f(t) * D1 * sin(t) ** 2, [0, pi / 2]) / (2 * pi)
        self.rho = -2 * D2 / A; self.sigma = self.kappa + self.C * D2 / A; self.Delta = self.sigma * self.B / self.rho - self.h0
    def th(self, j, k, z, d=0):
        s = mpc(0)
        for m in range(-16, 17):
            q = m + mpf(k) / 2; s += q ** d * exp(self.B / 2 * q * q + q * (z + j * pi * I))
        return s
    def start(self, alpha, sign=1):
        D1, D2, D3 = self.D; th = self.th; h = self.h; self.eps = log(cot(alpha / 2)) + pi * I / 2
        O = [sqrt(D1 * (D2 - D1) / (D3 - D1)), mpf(0), sqrt(D3 * (D3 - D2) / (D3 - D1))]; t = [O[2] / D3, mpf(0), -O[0] / D1]; n = sqrt(t[0] ** 2 + t[2] ** 2)
        self.k = [O[0] * th(1, 1, h) / th(0, 0, h), sign * I * self.A * D2 * th(1, 1, h) / th(1, 1, 0, 1), O[2] * th(1, 1, h) / th(0, 1, h)]
        return O, [cos(alpha) * t[0] / n, sign * sin(alpha), cos(alpha) * t[2] / n]
    def L(self, tau):
        th, h = self.th, self.h; z = self.rho * tau; e = exp(self.sigma * tau + self.eps); G = e * th(1, 1, z + h) + th(1, 1, z - h) / e
        return z, e, G, (e * th(1, 1, z + h, 1) + th(1, 1, z - h, 1) / e - self.C / 2 * (e * th(1, 1, z + h) - th(1, 1, z - h) / e)) / G
    def point(self, tau):
        th, h, k = self.th, self.h, self.k; z, e, G, L = self.L(tau)
        X = [k[0] * (e * th(0, 0, z + h) - th(0, 0, z - h) / e) / G, k[1] * th(1, 1, z) / G, k[2] * (e * th(0, 1, z + h) - th(0, 1, z - h) / e) / G]
        return X, 2 * self.D[1] * self.H / self.A * tau + 2 / self.A * (L - self.L(mpf(0))[3])
if __name__ == '__main__':
    for D, alpha, sign in (((1, 4, 9), '0.7', 1), ((2, 3, 7), '2.1', -1)):
        u = Umbilic(D); O, v = u.start(mpf(alpha), sign)
        for tau in ('-0.3', '-0.8', '0.45'):
            X, s = u.point(mpf(tau)); Y = integrate(D, O, v, s.real)[0]
            print('D =', D, 'tau', tau, 's = %s' % nstr(s.real, 10), 'error of coordinates and arc length', nstr(max([abs(a - b) for a, b in zip(X, Y)] + [abs(s.imag)]), 2))
    for D in ((1, 4, 9), (2, 3, 7), (1, mpf('1.96'), 16), (mpf(1) / 2, 1, 2)):
        u = Umbilic(D); D1, D2, D3 = u.D
        hart = 2 * quad(lambda p: sqrt((D3 - D2) * (D2 - D1)) * cos(p) ** 2 / sqrt((D3 * sin(p) ** 2 + D2 * cos(p) ** 2) * (D1 * sin(p) ** 2 + D2 * cos(p) ** 2)), [0, pi / 4, pi / 2])
        k2 = (D3 - D1) / D3; K = ellipk(k2); q = exp(-pi * ellipk(1 - k2) / K); l = pi * ellipf(asin(sqrt((D3 - D2) / (D3 - D1))), k2) / (2 * K); T = lambda x: jtheta(4, x, q)
        print('Delta =', nstr(u.Delta, 20), ' minus Hart', nstr(u.Delta - hart, 2), ' minus Roberts', nstr(u.Delta + pi * diff(T, l + pi / 2) / T(l + pi / 2), 2))
    u = Umbilic((1, 4, 9)); th, h = u.th, u.h; f = lambda z: th(1, 1, z, 1) / th(1, 1, z); r = []
    for a, b in ((mpc('0.31', '0.2'), mpc('-0.77', '0.9')), (mpc('1.1', '-0.4'), mpc('0.35', '0.6')), (mpc('-0.2', '1.3'), mpc('0.9', '-1.1'))):
        z = a + b; P = th(1, 1, a - h) * th(1, 1, b - h); Q = th(1, 1, a + h) * th(1, 1, b + h); e = exp(log(P / Q) / 2); G = e * th(1, 1, z + h) + th(1, 1, z - h) / e
        L = (e * th(1, 1, z + h, 1) + th(1, 1, z - h, 1) / e - u.C / 2 * (e * th(1, 1, z + h) - th(1, 1, z - h) / e)) / G
        r.append([(th(1, 1, z + h) * P + th(1, 1, z - h) * Q) / (th(1, 1, z) * th(1, 1, a) * th(1, 1, b))] + [(th(0, k, z + h) * P - th(0, k, z - h) * Q) / (th(1, 1, z) * th(0, k, a) * th(0, k, b)) for k in (0, 1)] + [L - f(a) - f(b)])
    print('identities: variation of c_1, c_00, c_01', [nstr(max(abs(q[i] / r[0][i] - 1) for q in r), 2) for i in range(3)], ' L-f(u1)-f(u2)', nstr(max(abs(q[3]) for q in r), 2), ' C-2f(h)', nstr(abs(u.C - 2 * f(h)), 2))
