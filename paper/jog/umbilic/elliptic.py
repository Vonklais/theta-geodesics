"""Geodesics starting at an umbilic, using the one-variable theta formulas.

The real sums follow the elliptic reference calculation in Section 6.2.
Whole crossings are removed with the angle law of Section 4.2.
"""
from typing import NamedTuple

from mpmath import mp, mpf


class Point(NamedTuple):
    X: tuple             # Cartesian coordinates
    V: tuple             # derivative with respect to signed length
    s: mpf               # signed length evaluated by the elliptic formula
    tau: mpf             # tau = -eta


class UmbilicLine:
    """Start at O1,O3 > 0. Take the other umbilics by reflecting X and V.

    axes are lengths in increasing order. The initial velocity is
    cos(alpha)*t_O + sign*sin(alpha)*e2 with 0 < alpha < pi.
    Pass decimal strings for high-precision inputs.
    """

    def __init__(self, axes, alpha, sign=1, *, dps=35):
        if not isinstance(dps, int) or dps < 15:
            raise ValueError("dps must be an integer >= 15")
        ctx = self._ctx = mp.clone()
        ctx.dps = dps + 15
        a, b, c = self.axes = tuple(map(ctx.mpf, axes))
        angle = ctx.mpf(alpha)
        if not (0 < a < b < c and ctx.isfinite(c)):
            raise ValueError("expected finite semiaxes 0 < a1 < a2 < a3")
        if not (0 < angle < ctx.pi and sign in (-1, 1)):
            raise ValueError("expected 0 < alpha < pi and sign = +1 or -1")
        self._tol = c * ctx.power(10, -dps)
        self._log_tan = ctx.log(ctx.tan(angle / 2))
        d1, d2, d3 = self.D = (a*a, b*b, c*c)
        self.origin = (a * ctx.sqrt((d2-d1)/(d3-d1)), ctx.zero,
                       c * ctx.sqrt((d3-d2)/(d3-d1)))
        # Section 4.1 integrals after the substitutions lambda = D1 sin² t
        # and lambda = D3 - (D3-D1) sin² t. mpmath takes the parameter k².
        m = d1/d3
        mc = (d3-d1)/d3
        k = ctx.ellipk(m)
        self._A = 2*k/(ctx.pi*c)
        self._B = -4*ctx.ellipk(mc)/(c*self._A)
        phi = ctx.asin(ctx.sqrt((d3-d2)/(d3-d1)))
        self._h = -2*ctx.ellipf(phi, mc)/(c*self._A)
        kappa = b * ctx.sqrt((d2-d1)*(d3-d2))
        self._C = -2*kappa*ctx.ellippi(d1/d2, m)/(ctx.pi*c*d2)
        self._H = -c*(k-ctx.ellipe(m))/ctx.pi
        self._rho = -2*d2/self._A
        self._sigma = kappa + self._C*d2/self._A
        self.delta = self._sigma*self._B/self._rho - self._h
        self.tau_step = -self._B/self._rho
        self.half_perimeter = 2*c*ctx.ellipe(mc)
        # Retain the Gaussian peak and both tails through working precision.
        self._radius = 2 + int(ctx.ceil(ctx.sqrt(-2*ctx.prec*ctx.log(2)/self._B)))
        hh, _, th, _, oh, _ = self._theta(self._h)
        self._coeff = (self.origin[0]*hh/th, sign*self._A*d2*hh/self._theta(0)[5],
                       self.origin[2]*hh/oh)

    def angle(self, n):
        """Angle to (-1)^n t_O on the nth passage. n may be negative."""
        if not isinstance(n, int):
            raise TypeError("expected an integer passage number")
        return 2*self._ctx.atan(self._ctx.exp(self._log_tan + n*self.delta))

    def _theta(self, z):
        # Real half-integer sum, alternating integer sum and alternating
        # half-integer sum. Each is followed by its derivative in z.
        ctx = self._ctx
        center = int(ctx.nint(-z/self._B))
        h = dh = t = dt = o = do = ctx.zero
        for j in range(center-self._radius, center+self._radius+1):
            sign = -1 if j % 2 else 1
            q = j + ctx.mpf("0.5")
            term = ctx.exp(q*(q*self._B/2 + z))
            h += term
            dh += q*term
            o += sign*term
            do += sign*q*term
            integer = sign*ctx.exp(j*(j*self._B/2 + z))
            t += integer
            dt += j*integer
        return h, dh, t, dt, o, do

    def _local(self, t, n):
        """Point on the reflected arc at local parameter t, and -ds/dtau."""
        ctx = self._ctx
        rho, sigma = self._rho, self._sigma
        z = rho*t
        xi = sigma*t - self._log_tan - n*self.delta
        # Scale the numerator, denominator and derivatives by exp(-abs(xi)).
        ep = ctx.exp(min(0, 2*xi))
        em = ctx.exp(min(0, -2*xi))
        e0 = ctx.exp(-abs(xi))
        hp, dhp, tp, dtp, op, dop = self._theta(z + self._h)
        hm, dhm, tm, dtm, om, dom = self._theta(z - self._h)
        o, do = self._theta(z)[4:]
        den = ep*hp + em*hm
        diff = ep*hp - em*hm
        dz = ep*dhp + em*dhm
        # L(0,2 epsilon) = 0 by C = 2 theta'_11(h)/theta_11(h).
        L = (dz - self._C*diff/2)/den
        s = 2*(self.D[1]*self._H*t + L)/self._A if t else ctx.zero
        num = (ep*tp + em*tm, e0*o, ep*op - em*om)
        dnum = (rho*(ep*dtp + em*dtm) + sigma*(ep*tp - em*tm),
                rho*e0*do, rho*(ep*dop - em*dom) + sigma*(ep*op + em*om))
        dden = rho*dz + sigma*diff
        factors = tuple((-k if n % 2 else k)/den for k in self._coeff)
        X = tuple(f*u for f, u in zip(factors, num))
        if not t:
            X = tuple(-x if n % 2 else x for x in self.origin)
        P = ctx.fprod(self.D) * sum((x/d)**2 for x, d in zip(X, self.D))
        # Chain rule with ds/dtau = -lambda_1 lambda_2 = -P.
        V = tuple((x*dden/den - f*du)/P for x, f, du in zip(X, factors, dnum))
        return Point(X, V, s, t), P

    def _split(self, value, step):
        value = self._ctx.mpf(value)
        if not self._ctx.isfinite(value):
            raise ValueError("expected a finite argument")
        n = int(self._ctx.nint(value/step))
        return n, value - n*step

    def _restore(self, p, n):
        return Point(p.X, p.V, p.s + n*self.half_perimeter, p.tau + n*self.tau_step)

    def at_parameter(self, tau):
        """Evaluate the Cartesian coordinates, unit tangent and signed length."""
        n, t = self._split(tau, self.tau_step)
        return self._restore(self._local(t, n)[0], n)

    def position(self, s):
        """Invert the monotone length formula by bracketed Newton steps."""
        n, target = self._split(s, self.half_perimeter)
        lo, hi = (self.tau_step, 0) if target >= 0 else (0, -self.tau_step)
        t = self.tau_step * target/self.half_perimeter
        for _ in range(2*self._ctx.prec):
            p, P = self._local(t, n)
            residual = p.s - target
            if abs(residual) <= self._tol:
                return self._restore(p, n)
            if residual > 0:
                lo = t
            else:
                hi = t
            new = t + residual/P
            t = new if lo < new < hi else (lo+hi)/2
        raise ArithmeticError("elliptic length inversion failed to reach tolerance")
