# Geodesics from an umbilic

`UmbilicLine` evaluates the one-variable theta formulas of Section 4.
It reproduces the independent position check in Section 6.2 with mpmath.
The C++ direct solver uses a limiting genus-two calculation for the same
geometry.

Run from the repository root with Python 3 and mpmath (tested with Python
3.12 and mpmath 1.4.1).

```sh
python -m pip install mpmath
python paper/jog/umbilic/check.py
```

```python
from mpmath import mp
from paper.jog.umbilic import UmbilicLine

line = UmbilicLine((1, 5, 7), "0.7", sign=1)
p = line.position(35)
print(mp.nstr(p.X, 12))  # (-0.883454086985, 0.312017724163, 3.25040290046)
print(mp.nstr(p.V, 12))
print(mp.nstr(line.at_parameter(p.tau).s, 12))  # 35.0
print(mp.nstr(line.angle(1), 12))               # 2.17583085062
```

Give **semiaxis lengths** in strictly increasing order. The start is
`line.origin`, the umbilic with positive first and third coordinates.
The angle in radians lies strictly between 0 and π and is measured from
the unit tangent of the middle section pointing toward the positive short
axis. The sign of the initial second velocity component is `sign` (±1).
For the other umbilics, reflect the corresponding first or third components
of both position and velocity. The principal ellipse at angles 0 and π is
outside this parameterization.

`position(s)` accepts signed lengths in the units of the axes. It removes
whole passages of length `half_perimeter`, applies Hart's angle law in
logarithmic form and inverts the remaining length by bracketed Newton steps.
`at_parameter(tau)` uses τ = −η directly. Both methods return position
`X`, unit tangent `V`, evaluated length `s` and parameter `tau`.
`angle(n)` gives the angle on crossing number n, including negative n.
Its reference tangent reverses on odd passages.

Use decimal strings to avoid rounding inputs to binary64. The default
`dps=35` sets the local inversion tolerance to 10⁻³⁵ times the largest
semiaxis. Increase it for very long arcs or nearly coincident axes and
compare successive results. The length tolerance alone gives no error bound
for the coordinates. This module returns no reduced length. Use the Jacobi
equation for that quantity near an umbilic.

The tests compare both signs of motion with independent Cartesian Taylor
integration, check the passage law against Hart's integral, and replay the
160 umbilic starts and eight supplemental arcs in [arcs.zip](../direct/arcs.zip).
They restore the exact umbilic from the axes and compare with the
`elliptic_X*` columns. The `ref_X*` columns use rounded Cartesian inputs.
