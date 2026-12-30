# Separated Jacobi quadratures · Sections 2 and 6.2

This is the high-precision reference calculation for long arcs and returns.
It uses Python 3.10+ and gmpy2. Run from the repository root.

```sh
python -m pip install gmpy2==2.3.2
python paper/jog/quadrature/check.py
python paper/jog/quadrature/check.py --all
```

The quick check uses seven arcs, covering both caustic families and both
signs of the reduced length. The full check uses all 56 returns and 800
long arcs in [arcs.zip](../direct/arcs.zip). Both commands read the
recorded input decimals as binary64 before raising the precision.

## Compute a point

```python
from paper.jog.quadrature.quad import position

p = position((1, 2, 3), (1/3, 4/3, 2), (1, -1, 0), 1)
print([float(t) for t in p.X])  # [0.75040219..., 0.45065827..., 1.86416469...]
print(float(p.m))              # 0.97589319...
```

Pass three increasing semiaxis lengths, a Cartesian point, a tangent
and a signed distance. The calculation projects the point radially onto
the ellipsoid, then projects and normalizes the tangent. The result
contains the position `X`, unit tangent `V` and signed reduced length
`m` as MPFR numbers. Pass `reduced=False` to skip the two perturbed
solutions and return `m=None`. The caller's MPFR precision is restored
after the calculation.

Use this reference for regular triaxial arcs starting off the coordinate
planes and away from turning points and the separating caustic. The final
velocity formula also requires an endpoint off the coordinate planes.
The [C++ library](../../../include/theta_geodesics/jacobi.hpp) handles
special cases separately.

## Numerical checks

For each coordinate, substitute `lambda = L + (U-L) sin(theta)^2`.
With the two remaining roots `r, q`, integrate
`dT/dtheta = sqrt(lambda / abs((lambda-r)(lambda-q)))` and
`dS = (lambda-D2) dT`. Whole quarter-periods are counted explicitly.
The remaining intervals use tangent or cotangent substitution and
Gauss–Legendre quadrature, with 36 nodes at 128 bits and 62 nodes at
200 or 256 bits. Damped Newton steps solve the two equations
`delta_T1 = delta_T2` and `delta_S2 - delta_S1 = s`.

For the reduced length, perturb the initial unit tangent by
`±h (N × V)`, with outward unit normal `N`, and renormalize it. Project
the central difference of the endpoints at the same distance onto
`N(s) × V(s)`. This preserves the sign of the angular variation. The two
checks use `h = 2^-72` at 200 bits and `h = 2^-95` at 256 bits.

`Ex, Ev, Em` compare the 256-bit result with the archived references.
`delta_X, delta_V` compare 128 and 256 bits. `delta_m` compares 200 and
256 bits. Position and tangent differences use the Euclidean norm.
Position and reduced-length errors are divided by the largest semiaxis.
Each diagnostic must be finite and below 1e-18. The archived positions
and tangents come from Taylor integration for distances up to 1,000
largest semiaxes and these quadratures for longer arcs. Agreement in
the latter cases tests reproducibility of the reference calculation.

The full check with gmpy2 2.3.2 gave maximum differences of 3.68e-24
for position, 1.36e-23 for the tangent and 1.24e-29 for reduced length
against the archive. Between precision settings, the corresponding
maxima were 1.19e-25, 2.37e-25 and 4.25e-24.
