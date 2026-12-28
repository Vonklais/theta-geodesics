# -*- coding: utf-8 -*-
"""Proof of theorem 5: the difference Phi(c) of the complete integrals and its derivative, both without cancellation, and the
common limit of Phi from the two sides of c=D2.  40 digits, independent of the program.   usage: check_split.py"""
from mpmath import mp, mpf, sqrt, asinh, sinh, quad, nstr
mp.dps = 40
SHAPES = ((1, 4, 9), (1, mpf('1.02'), mpf('1.05')), (1, mpf('3.9'), 4), (1, mpf('1.1'), 25), (mpf(1) / 2, 1, 2))
def oscillation(D, c, j, f):
    """integral of f(lambda_j) dmu_j over the complete oscillation; the close roots c and D2 are removed by lambda=end -+ gap*sinh(u)^2"""
    top, bot = min(c, D[1]), max(c, D[1]); gap = bot - top
    if j == 1: end, w, far, sgn = top, top - D[0], D[2], -1
    else: end, w, far, sgn = bot, D[2] - bot, D[0], 1
    U = asinh(sqrt(w / gap)); half = asinh(sqrt(w / gap / 2))           # the other end of the interval is an ordinary root
    def g(u): l = end + sgn * gap * sinh(u) ** 2; return f(l) * 2 / sqrt(abs(l - far) * (w - gap * sinh(u) ** 2))
    def h(t): x = w * t * t; l = (D[0] if j == 1 else D[2]) - sgn * x; return f(l) * 2 * w * t / sqrt(w * t * t * (w - x) * (w - x + gap) * abs(l - far))
    n = max(2, int(half / 3)); return quad(g, [half * k / n for k in range(n + 1)]) + quad(h, [0, sqrt((w - gap * sinh(half) ** 2) / w)])
if __name__ == '__main__':
    for D in SHAPES:
        D = [mpf(d) for d in D]; e1 = e2 = e3 = e4 = mpf(0)
        limit = -quad(lambda t: 2 / (sqrt(D[0] + (D[2] - D[0]) * mp.sin(t) ** 2) + sqrt(D[1])), [0, mp.pi / 4, mp.pi / 2])
        for p in (1, 2, 4, 6, 8, 10, 12):
            for side in (-1, 1):
                c = D[1] + side * (D[1] - D[0] if side < 0 else D[2] - D[1]) * mpf(10) ** (-p) * mpf('0.7'); r = sqrt(c); one = lambda l: mpf(1)
                Phi = lambda q: oscillation(D, q, 1, sqrt) - oscillation(D, q, 2, sqrt)
                f47 = lambda l: abs(l - c) / (sqrt(l) + r); f50 = lambda l: abs(l - c) / (sqrt(l) + r) ** 2
                b = -oscillation(D, c, 1, f47) - oscillation(D, c, 2, f47); d = (oscillation(D, c, 1, f50) + oscillation(D, c, 2, f50)) / (4 * r)
                s = abs(c - D[1]) * mpf('1e-6'); num = (Phi(c - 2 * s) - 8 * Phi(c - s) + 8 * Phi(c + s) - Phi(c + 2 * s)) / (12 * s)
                e1 = max(e1, abs(oscillation(D, c, 1, one) / oscillation(D, c, 2, one) - 1)); e2 = max(e2, abs(Phi(c) / b - 1)); e3 = max(e3, abs(num / d - 1))
                assert d > 0
                if p == 12: e4 = max(e4, abs(b - limit) / abs(c - D[1]) / d)
        print('D =', [nstr(d, 4) for d in D], ' equality of the integrals of dmu', nstr(e1, 2), ' Phi', nstr(e2, 2), " Phi'", nstr(e3, 2), ' limit', nstr(limit, 17), ' |Phi-limit|/(Phi\'|c-D2|) for |c-D2| of order 1e-12:', nstr(e4, 6))
