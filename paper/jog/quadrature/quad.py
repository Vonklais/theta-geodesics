"""Reference direct solution by separated Jacobi quadratures (Sections 2 and 6.2).

The two phase integrals and the angular variation are independent of the
theta series. Only regular triaxial arcs are supported here.
"""

from functools import lru_cache
from typing import NamedTuple

import gmpy2 as g
from gmpy2 import cos, mpfr, sin, sqrt


class Position(NamedTuple):
    X: tuple
    V: tuple
    m: mpfr | None


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _unit(v):
    length = sqrt(_dot(v, v))
    if not length:
        raise ValueError("zero vector after tangent projection")
    return tuple(x / length for x in v)


def _normalize(D, x, v):
    normal = [u / d for u, d in zip(x, D)]
    radius = sqrt(_dot(x, normal))
    if not radius:
        raise ValueError("zero initial point")
    h = _dot(v, normal) / _dot(normal, normal)
    return tuple(u / radius for u in x), _unit([p - h * q for p, q in zip(v, normal)])


def _transverse(D, x, v):
    n = [u / d for u, d in zip(x, D)]
    return _unit([n[i-2] * v[i-1] - n[i-1] * v[i-2] for i in range(3)])


@lru_cache(maxsize=8)
def _nodes(bits):
    """Gauss-Legendre nodes and weights mapped to the unit interval."""
    n = 36 if bits <= 128 else 62
    out = []
    for i in range(1, n // 2 + 1):
        x = cos(g.const_pi() * (4*i - 1) / (4*n + 2))
        for _ in range(30):
            p, q = mpfr(1), x
            for j in range(2, n + 1):
                p, q = q, ((2*j - 1) * x * q - (j - 1) * p) / j
            derivative = n * (p - x*q) / (1 - x*x)
            step = q / derivative
            x -= step
            if abs(step) < mpfr(2) ** (6 - bits):
                break
        else:
            raise ArithmeticError("Gauss-Legendre node did not converge")
        weight = 1 / ((1 - x*x) * derivative**2)
        out.extend([((1-x)/2, weight), ((1+x)/2, weight)])
    return tuple(out)


class _Oscillator:
    """One separated coordinate, lambda = L + (U-L) sin(theta)^2."""

    def __init__(self, lower, upper, r, q, middle, lam, increasing):
        self.lower, self.upper = lower, upper
        self.r, self.q, self.middle = r, q, middle
        self.nodes = _nodes(g.get_context().precision)
        self.half_pi = g.const_pi() / 2
        left = self._part(lower, upper, mpfr(1))
        right = self._part(upper, lower, mpfr(1))
        self.T, self.S = left[0] + right[0], left[1] + right[1]
        angle = g.asin(sqrt((lam - lower) / (upper - lower)))
        self.alpha = angle if increasing else 2*self.half_pi - angle
        self.t0, self.s0 = self._primitive(self.alpha)

    def _part(self, start, end, top):
        # tan(theta) from the lower root, or cot(theta) from the upper.
        a, b = abs(start - self.r), abs(end - self.r)
        c, d = abs(start - self.q), abs(end - self.q)
        scale = min(sqrt(start/end), sqrt(a/b), sqrt(c/d), mpfr(1)) / 2
        t = s = mpfr(0)
        while top > 0:
            low = top / 2 if top > scale else mpfr(0)
            h = top - low
            for z, weight in self.nodes:
                v = (low + h*z)**2
                num = start + end*v
                term = weight * h * sqrt(num / ((1 + v) * (a + b*v) * (c + d*v)))
                t += term
                s += term * (num / (1 + v) - self.middle)
            top = low
        return t, s

    def _primitive(self, angle):
        # Extract whole quarter-periods before quadrature of the remainder.
        k = g.floor(angle / self.half_pi + mpfr("0.5"))
        delta = angle - k * self.half_pi
        start, end = self.lower, self.upper
        if k % 2:
            start, end = end, start
        t, s = self._part(start, end, abs(g.tan(delta)))
        sign = 1 if delta >= 0 else -1
        return k*self.T + sign*t, k*self.S + sign*s

    def value(self, angle):
        lam = self.lower + (self.upper - self.lower) * sin(angle)**2
        dt = sqrt(lam / abs((lam - self.r) * (lam - self.q)))
        t, s = self._primitive(angle)
        return t - self.t0, s - self.s0, lam, dt


def _state(D, x, v, s):
    # Find the two elliptic coordinates and the caustic parameter.
    total = sum(D) - _dot(x, x)
    product = D[0]*D[1]*D[2] * sum((u/d)**2 for u, d in zip(x, D))
    c = product * sum(u*u/d for u, d in zip(v, D))
    upper = (total + sqrt(total*total - 4*product)) / 2
    lower = product / upper
    lo, hi = sorted((c, D[1]))
    if not (D[0] < lower < lo < hi < upper < D[2]):
        raise ValueError("need a regular start away from planes, turning points and c = D2")

    def increasing(lam):
        return sum(y*z / (d - lam) for y, z, d in zip(x, v, D)) < 0

    inc1, inc2 = increasing(lower), increasing(upper)
    A = _Oscillator(D[0], lo, hi, D[2], D[1], lower, inc1)
    B = _Oscillator(hi, D[2], D[0], lo, D[1], upper, inc2)

    # Solve Delta T1 = Delta T2 and Delta S2 - Delta S1 = s.
    tau = s / (B.S/B.T - A.S/A.T)
    a = A.alpha + tau*A.half_pi/A.T
    b = B.alpha + tau*B.half_pi/B.T
    tol = mpfr(2) ** (28 - g.get_context().precision) * (1 + abs(s))
    previous = None
    for _ in range(80):
        t1, s1, l1, f1 = A.value(a)
        t2, s2, l2, f2 = B.value(b)
        r, e = t1 - t2, s2 - s1 - s
        if max(abs(r), abs(e)) <= tol:
            break
        residual = abs(r) + abs(e)
        if previous is not None and residual > previous:
            a, b = (a + old_a)/2, (b + old_b)/2
            continue
        old_a, old_b, previous = a, b, residual
        da = (-e - (l2 - D[1])*r) / ((l2 - l1)*f1)
        db = (-e - (l1 - D[1])*r) / ((l2 - l1)*f2)
        damping = max(1, abs(da), abs(db))
        a += da/damping
        b += db/damping
    else:
        raise ArithmeticError("the two phase residuals did not converge")

    # Track Cartesian signs through every axis crossing.
    signs = [1 if u >= 0 else -1 for u in x]
    if not inc2:
        signs[2] *= -1
    if c > D[1] and not inc1:
        signs[1] *= -1
    phases = sin(a), sin(b) if c < D[1] else cos(a), cos(b)
    dl1 = (A.upper - A.lower) * sin(2*a) / (f1 * (l2 - l1))
    dl2 = (B.upper - B.lower) * sin(2*b) / (f2 * (l2 - l1))
    X, V = [], []
    for i, d in enumerate(D):
        if d == l1 or d == l2:
            raise ArithmeticError("coordinate-plane endpoint is singular in this chart")
        sign = signs[i] if phases[i] >= 0 else -signs[i]
        coord = sign * sqrt(d*(d - l1)*(d - l2) / ((d - D[i-1])*(d - D[i-2])))
        X.append(coord)
        V.append(-coord/2 * (dl1/(d - l1) + dl2/(d - l2)))
    return tuple(X), tuple(V)


def position(axes, x, v, s, *, bits=256, reduced=True):
    """Return (X, V, m) after signed arc length s, with m=None if reduced=False.

    Supply three increasing semiaxis lengths, a Cartesian point and tangent.
    The point is projected radially and the tangent projected and normalized.
    The study used 128/256 bits for X,V and 200/256 bits for the variation.
    """
    with g.context(g.get_context(), precision=bits):
        axes, x, v = (tuple(map(mpfr, vec)) for vec in (axes, x, v))
        s = mpfr(s)
        if not len(axes) == len(x) == len(v) == 3 or not 0 < axes[0] < axes[1] < axes[2]:
            raise ValueError("supply 3D vectors and semiaxes 0 < a1 < a2 < a3")
        if not all(map(g.is_finite, axes + x + v + (s,))):
            raise ValueError("nonfinite argument")
        D = tuple(a*a for a in axes)
        x, v = _normalize(D, x, v)
        X, V = _state(D, x, v, s)
        if not reduced:
            return Position(X, V, None)

        # Differentiate at fixed arc length and project onto N(s) cross V(s).
        # The orientation gives m(0) = 0, m'(0) = 1.
        h = mpfr(2) ** (-72 if bits == 200 else -round(95 * bits / 256))
        u = _transverse(D, x, v)

        def endpoint(step):
            perturbed = _unit([a + step*b for a, b in zip(v, u)])
            return _state(D, x, perturbed, s)[0]

        plus, minus = endpoint(h), endpoint(-h)
        dx = [(p - q)/(2*h) for p, q in zip(plus, minus)]
        return Position(X, V, _dot(_transverse(D, X, V), dx))
