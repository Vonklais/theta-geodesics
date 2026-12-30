# Direct problem · Section 6.2

Start at the repository root. The first command checks the recorded results
using Python 3.10+ and its standard library. The CMake commands also run
[the C++ driver](../../article/program/driver.cpp) against the reference solutions.

```sh
python paper/jog/direct/check.py
cmake -S . -B build -DTHETA_JOG=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target jog_driver
ctest --test-dir build -C Release -R "^jog_direct$" -V
```

For an existing build, use `python paper/jog/direct/check.py --driver build/jog_driver`
or pass `build/Release/jog_driver.exe` with Visual Studio. The script reads the
ZIP directly and leaves the data unchanged.

## What the numbers mean

- [Table 3](table3.csv) covers 56 returns, 1,600 ordinary arcs, 800 long arcs
  and 4,200 arcs near the separating caustic. Each row counts the calls with
  `Ex <= 1e-8` among all attempts. Medians and maxima include every returned
  answer, including the 13 returns and 4 near-caustic arcs where Bulirsch–Stoer
  exceeded the threshold.
- [Figure 5](figure5.csv) compares 2,291 arcs on which both methods returned
  results. GeographicLib reached its iteration limit on the other 109 long arcs.
  The bins are half-open in `log10(s/a3)`. The first and third quartiles are
  `median_Ex - down` and `median_Ex + up`, with linear interpolation at
  `p*(n-1)`. The horizontal offset affects only the plot marker.
- [Figure 6](figure6.csv) uses the intersection of successful forced-series
  calls for the left panel and all 600 automatic calls per level for the right
  panel. The original series missed the residual tolerance 75 times. The dual
  series met it in all 4,200 cases.

**A small position error does not guarantee a reliable reduced length.**
At `delta_c = 1e-14`, automatic selection gave median `Ex = 2.64e-15` and
median `Em = 3.17e-4`. For `extra-3` on semiaxes (1, 5, 7) at distance 35,
the recorded formula gave `m = -6.28e38` while the reference was 0.484336.
Near the separating caustic and at umbilics, integrate the Jacobi equation
for this quantity.

## Data and checks

[arcs.zip](arcs.zip) contains one CSV with 6,824 rows. It joins the study's
Cartesian inputs, reference solutions, and results by arc ID. In addition
to the four Table 3 samples, it includes 160 rounded umbilic starts (`umb`)
and eight starts recognized as umbilics in the recorded build (`extra`).

| Columns | Meaning |
|---|---|
| `id, line, side, power` | Arc, geodesic, sign of `c - D2`, and the exponent in `delta_c = 10^(-power)` for the near sample |
| `a1…a3, x1…x3, v1…v3, s` | Semiaxis lengths in increasing order, Cartesian position and unit tangent at the start, arc length |
| `X1…X3, V1…V3, m` | Recorded automatic theta solution, including signed reduced length |
| `ref_*` | Independent solution for the rounded Cartesian inputs, stored to 35 significant digits |
| `elliptic_X*` | Section 4 solution from the exact umbilic start for the 160 `umb` arcs and 8 `extra` arcs |
| `geo_*` | Sine and cosine pairs supplied to GeographicLib 2.8 with axes in reverse order |
| `karney_*, bs_*, projected_*` | Status and errors for GeographicLib 2.8 and Bulirsch–Stoer without and with projection |
| `original_*, dual_*` | Status and position error when forcing the corresponding series |

The binary64 inputs and outputs use round-trip decimal strings. The references
use double-double Taylor integration through `s/a3 = 1000` and separated Jacobi
quadratures beyond that distance. For returns and long arcs, the reference
for `m` uses angular variation at fixed distance. The eight `extra` references
use 256-bit integration. Storage precision does not establish accuracy.

The script recomputes `Ex = ||X - ref_X|| / a3`, `Ev = ||V - ref_V||` and
`Em = |m - ref_m| / a3` for the automatic solution. It uses recorded errors
for the comparison methods, each against its own rounded inputs.
`wrong` marks a returned result above threshold, `iteration_limit` a missing
answer and `solver_flag` a failed phase test. Empty fields carry no measurement.
The [earlier data directory](../../article/data) supplies additional checks
for nearly equal axes, flattened ellipsoids and special starts.

## Additional live checks

[shapes.zip](shapes.zip) adds 3,268 inputs with reference positions, tangents
and reduced lengths. The 1,200 nearly biaxial arcs (`pro`, `obl`) and 1,188
flattened arcs (`flat`) use the same theta formulas at 240 bits, evaluated
before rounding the initial position and velocity. This tests numerical
precision. For the other 880 arcs, the reference comes from independent
Taylor integration at 110 bits. They cover ellipsoids of revolution,
meridians, poles, coordinate planes and turning points.

The live run evaluates all 10,092 inputs and forces both series on the 4,200
near cases. It requires `Ex, Ev <= 1e-8` on successful calls. Only the forced
original series may fail the residual test, with successes required at every
level. The extra regression limits on `Em` are `1e-3` for long arcs,
`1e-5` for nearly equal axes and `1e-8` for the other regular samples.
These limits apply to these inputs only. Live errors can vary by platform.

The script reports `Em` separately near the separating caustic, at umbilics
and on spheroid meridians. The additional Windows replay found nonfinite
`m` in 2 of 160 meridian calls and 12 of 160 starts at a pole. Some finite
values also had large errors. Use the Jacobi equation for reduced length
in these cases. The paper's special-start comparison measures position.

Optionally regenerate the 3,268 additional references using the article's
seeds and [special-start inputs](../../article/data/special.csv). This takes
longer and requires two Python packages. Choose a new output file.

```sh
python -m pip install gmpy2==2.3.2 mpmath==1.4.1
python paper/jog/direct/prepare_shapes.py build/shapes.zip
python paper/jog/direct/check.py --driver build/jog_driver --shapes build/shapes.zip
```
