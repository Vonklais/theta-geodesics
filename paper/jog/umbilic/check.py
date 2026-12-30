"""Exercise the Section 4 formulas and compare with Cartesian integration."""
from pathlib import Path
import sys
import unittest

from mpmath import mp

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from paper.article.checks.taylor import integrate
from paper.jog.direct.check import load
from paper.jog.umbilic import UmbilicLine


class EllipticTest(unittest.TestCase):
    def close(self, actual, expected, tolerance="1e-27"):
        self.assertLess(abs(actual - expected), mp.mpf(tolerance))

    def test_signed_lengths(self):
        # Set the data of the ODE directly, independently of the theta sums.
        with mp.workdps(33):
            x, z = mp.sqrt(mp.mpf(3)/8), 3*mp.sqrt(mp.mpf(5)/8)
            norm = mp.sqrt(x*x + (z/9)**2)
            for sign, alpha, s in ((-1, "2.1", "-0.75"), (1, "0.7", "7")):
                a = mp.mpf(alpha)
                v = (mp.cos(a)*z/(9*norm), sign*mp.sin(a), -mp.cos(a)*x/norm)
                X, V, _ = integrate((1, 4, 9), (x, 0, z), v, s, ms=())
                p = UmbilicLine((1, 2, 3), alpha, sign).position(s)
                self.close(p.s, mp.mpf(s))
                for actual, expected in zip(p.X + p.V, X + V):
                    self.close(actual, expected)

    def test_long_arc(self):
        # Section 6.2, s/a3 = 5. Elliptic reference for the exact start.
        with mp.workdps(40):
            line = UmbilicLine((1, 5, 7), "0.7")
            p = line.position(35)
            for x, ref in zip(p.X, ("-0.88345408698497124760368091184853",
                                   "0.31201772416253910714273916569695",
                                   "3.2504029004590360318887434667897")):
                self.close(x, mp.mpf(ref))
            for s in (-10000, 35, 10000):
                p = line.position(s)
                self.close(p.s, s)
                self.close(line.at_parameter(p.tau).s, s)
                self.close(sum(v*v for v in p.V), 1)
                self.close(sum((x/a)**2 for x, a in zip(p.X, line.axes)), 1)

    def test_passages(self):
        with mp.workdps(40):
            line = UmbilicLine((1, 2, 3), "0.7")
            # Hart integral, Section 4.2.
            def integrand(t):
                u, v = mp.sin(t)**2, mp.cos(t)**2
                return 2*mp.sqrt(15)*v/mp.sqrt((9*u + 4*v)*(u + 4*v))
            delta = mp.quad(integrand, [0, mp.pi/2])
            self.close(line.delta, delta)
            for n in (-3, -1, 0, 1, 2):
                sign = (-1)**abs(n)
                p = line.position(n*line.half_perimeter)
                self.close(p.tau, n*line.tau_step)
                for x, origin in zip(p.X, line.origin):
                    self.close(x, sign*origin)
                angle = 2*mp.atan(mp.tan(mp.mpf("0.35"))*mp.exp(n*delta))
                self.close(line.angle(n), angle)
                self.close(p.V[1], sign*mp.sin(angle))

    def test_section_6_elliptic_references(self):
        samples = load()
        rows = samples["umb"] + samples["extra"]
        self.assertEqual(len(rows), 168)
        with mp.workdps(50):
            errors = []
            for row in rows:
                # First restore the exact binary64 numbers recorded in the archive.
                a, b, c, x, z, vx, vy, vz, s = (
                    mp.mpf(float(row[k])) for k in "a1 a2 a3 x1 x3 v1 v2 v3 s".split())
                sx, sz = mp.sign(x), mp.sign(z)
                if row["id"].startswith("extra-"):
                    index = int(row["id"].split("-")[1])
                    alpha = "0.7" if index <= 4 else "2.1"
                else:
                    # Orthogonal projection onto the tangent plane at the exact
                    # umbilic, after reflection into the positive quadrant.
                    tx = mp.sqrt((c*c-b*b)/(c*c-a*a))/c
                    tz = -mp.sqrt((b*b-a*a)/(c*c-a*a))/a
                    vt = (sx*vx*tx + sz*vz*tz)/mp.sqrt(tx*tx + tz*tz)
                    alpha = mp.atan2(abs(vy), vt)
                line = UmbilicLine((a, b, c), alpha, int(mp.sign(vy)))
                x1, x2, x3 = line.position(s).X
                ref = [mp.mpf(row["elliptic_X" + j]) for j in "123"]
                diff = [u-v for u, v in zip((sx*x1, x2, sz*x3), ref)]
                error = mp.sqrt(sum(d*d for d in diff))/c
                self.assertLess(error, mp.mpf("1e-32"), row["id"])
                errors.append(error)
            print(f"{len(rows)} elliptic references, max |dX|/a3 = {mp.nstr(max(errors), 4)}")

    def test_domain(self):
        for args in [((1, 1, 2), 1), ((1, 2, 3), 0), ((1, 2, 3), 1, 0)]:
            with self.assertRaises(ValueError):
                UmbilicLine(*args)


if __name__ == "__main__":
    unittest.main()
