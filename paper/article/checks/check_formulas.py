# -*- coding: utf-8 -*-
"""40 digits: coordinates, arc length and reduced length by theta functions against Taylor integration of the equations of motion."""
from mpmath import mp, mpf, sqrt, fabs, nstr
from jac import Line
from taylor import integrate
mp.dps = 40
def unit(D, x, w):
    g = [x[i] / D[i] for i in range(3)]; t = sum(w[i] * g[i] for i in range(3)) / sum(a * a for a in g)
    w = [w[i] - t * g[i] for i in range(3)]; n = sqrt(sum(a * a for a in w)); return [a / n for a in w]
F = mpf
CASES = [((1, 4, 9), (F(1) / 3, F(4) / 3, F(2)), (-2, 4, -3)), ((1, 4, 9), (F(1) / 3, F(4) / 3, F(2)), (3, -1, -3)), ((1, 4, 9), (-F(2) / 3, F(4) / 3, -F(1)), (1, 2, 5)),
         ((2, 3, 7), None, (-1, 1, 2)), ((2, 3, 7), None, (4, 1, -1))]
if __name__ == '__main__':
    for D, x, w in CASES:
        D = [mpf(d) for d in D]
        if x is None: x = [sqrt(D[0]) * mpf(3) / 7, -sqrt(D[1]) * mpf(2) / 7, sqrt(D[2]) * mpf(6) / 7]
        v = unit(D, x, [mpf(t) for t in w]); L = Line(D, x, v); L.setup_arc(); s = mpf('7.3'); eta = L.eta_of_s(s)
        X = L.X(eta); X2, V2, ms = integrate(D, x, v, s); dual = L.X(eta, dual=True)
        c = L.c; Pi = (D[0] - c) * (D[1] - c) * (D[2] - c); W = [L.U[i] - c * L.V[i] for i in range(2)]; p, p0 = L.phase(eta), L.p0
        T, T_0, dT, dT_0, B, B_0 = L.T('c', p), L.T('c', p0), L.T('c', p, [W]), L.T('c', p0, [W]), L.T(0, p), L.T(0, p0); l1, l2 = L.lam
        g = Pi * l1 * l2 / ((c - l1) * (l2 - c)) - (L.T('c', p0, [L.U, W]) / T_0 - L.T('c', p0, [L.U]) * dT_0 / T_0 ** 2)
        m = sqrt(c * fabs(Pi)) / Pi * (T_0 * dT - T * dT_0 + g * eta * T_0 * T) / (B_0 * B)
        print('c = %s, s = 7.3: coordinates %s, dual series %s, reduced length %s' % (nstr(c, 8), nstr(max(fabs(a - b) for a, b in zip(X, X2)), 2), nstr(max(fabs(a - b) for a, b in zip(X, dual)), 2), nstr(fabs(m - ms[0][0]), 2)))
