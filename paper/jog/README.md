# Computing geodesics on a triaxial ellipsoid

**The direct and inverse problems** · Numerical supplement to the Journal of Geodesy manuscript by V. K. Ionkin, V. A. Kibkalo and V. A. Chertopolokhov. [Инструкции на русском](RUN_RU.md)

## Run the checks

Use a C++17 compiler, CMake 3.20+ and Python 3.10+ from the repository root.
The default checks use the Python standard library. No data downloads are needed.

```sh
cmake -S . -B build -DTHETA_TESTS=ON -DTHETA_JOG=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release -V
```

With Visual Studio, executables are in `build/Release/` and have the
`.exe` suffix. The examples below use the single-configuration paths.
All scripts read their inputs in place and leave the recorded results intact.

| Manuscript | Implementation | What the check exercises |
|---|---|---|
| §§3, 6.1 | [Line and Theta](../../include/theta_geodesics/jacobi.hpp) | Regular and near-degenerate direct problems, both theta series, automatic selection, inversion of arc length and signed reduced length |
| §4 | [UmbilicLine](umbilic/README.md) | Elliptic solution, passage law and inversion for an exact umbilic start. Optional Python check |
| §§5, 6.1 | [Inverse](../../include/theta_geodesics/jacobi.hpp) | Shortest length, both tangents, reduced length, stationary action and complete oscillations near the middle branch |
| §6.2 | [Direct data](direct/README.md) · [Table 3](direct/table3.csv) · [Fig. 5](direct/figure5.csv) · [Fig. 6](direct/figure6.csv) | Recompute errors and figure coordinates, solve the arcs again and force both series near the separating caustic |
| §6.2 | [Taylor integration](../../include/theta_geodesics/jacobi_ode.hpp) · [Bulirsch–Stoer](bulirsch_stoer.hpp) · [Separated quadratures](quadrature/README.md) | Independent checks of position, unit tangent and signed reduced length, including long arcs and returns |
| §6.3 | [Tables 4 and 5](inverse/README.md) · [Middle branch](middle.cpp) | Seven sets, nine Cayley examples, and 16,384 pairs in both directions with the first trial at the separating value |
| §6.4 | [Timing](timing/README.md) | Recover Table 6 from line medians and inverse timing histograms |

To verify only the archived statistics, run these scripts without compiling.

```sh
python paper/jog/direct/check.py
python paper/jog/inverse/check.py
python paper/jog/timing/check.py
```

## Choosing a calculation

Give semiaxis **lengths** in increasing order and use that same Cartesian
axis order throughout. The surface point satisfies Σ(xᵢ/aᵢ)² = 1. Its
unit tangent satisfies Σ xᵢvᵢ/aᵢ² = 0. Positions, arc lengths and reduced
lengths use the same units. The [installed example](../../examples/point.cpp)
shows how to link the header-only CMake target `ThetaGeodesics::theta_geodesics`.

```cpp
#include <theta_geodesics/jacobi_ode.hpp>  // also includes jacobi.hpp
#include <cmath>
#include <iostream>

int main() {
    using namespace jacobi;
    const Ellipsoid e(1, 2, 3);
    const double u = std::sqrt(0.5);
    const Vec x{1./3, 4./3, 2}, v{u, -u, 0};

    const Line line(e, x, v, 0, true);
    const auto p = line.position(1.0, true);
    if (!p.ok) return 1;
    const Inverse inv(e, x, p.X, true);
    if (!inv.ok) return 1;
    const auto ref = integrate_jacobi(e, x, v, 1.0);
    std::cout << inv.s << "  " << p.m << "  " << inv.m << "  " << ref.m << '\n';
}
```

- **Repeated positions.** Construct `Line` once. Query any signed lengths
  in any order. The fourth argument selects automatic (0), original (1)
  or dual (2) summation. Leave it at 0 for ordinary use. The solver uses
  stable root differences, subdivided 16-point Gaussian quadrature, a
  safeguarded Newton iteration and final corrections to position and velocity.
  Frequency errors can grow with the distance even for independent queries.
- **Two distinct endpoints.** `Inverse(e,x,y,true)` computes a shortest
  arc and its reduced length from the second derivative of the action.
  Both tangents point from x to y. More than one shortest arc can exist.
  The theorem assumes points off the coordinate planes. The implementation
  replaces components below 1e-25 times their semiaxis in magnitude by
  that small positive value. Equal semiaxes are treated by a limiting
  calculation. Very close points can give sensitive directions.
- **Reduced length.** On regular arcs, pass `true` at line construction
  and at each query requiring `m`. A one-off request on a line prepared
  without it recomputes the constants. The sign matters after conjugate points.
  A successful `p.ok` checks the phase residual only. **At an umbilic or
  near c = D₂, use `integrate_jacobi(e,x,v,s).m`** for moderate lengths.
  Use the same alternative on meridians of ellipsoids of revolution,
  including starts at poles, where the regular formula can return NaN.
  On the manuscript's (1,5,7) example at s = 35, this gives 0.484336
  where the regular formula gave −6.28e38. The original formula remains
  available for reproducing this failure.
- **Independent integration.** The Cartesian routine projects the rounded
  inputs, then advances the geodesic and Jacobi equations together by
  order-36 Taylor series in double-double arithmetic. It returns binary64
  `X, V, m, dm, steps` and throws on invalid initial normalization, nonfinite
  output or a step failure. The optional fifth argument caps steps (default
  5,000,000). Cost increases with length. Avoid fast-math optimizations.
  The [quadrature reference](quadrature/README.md) separates whole periods
  on long regular triaxial arcs.

## Main results

Errors in position, length and signed reduced length are absolute errors
divided by the largest semiaxis. The tangent error uses the Euclidean norm.
These are **recorded measurements** for the listed inputs.

| Test | Cases | Median | Maximum |
|---|---:|---:|---:|
| Position, returns | 56 | 1.14e-14 | 3.73e-13 |
| Position, main set | 1,600 | 2.21e-16 | 3.09e-14 |
| Position, long arcs | 800 | 7.72e-13 | 2.13e-10 |
| Position, c near D₂ | 4,200 | 1.17e-15 | 4.25e-10 |
| Shortest length, Cayley | 500,000 | 1.22e-16 | 1.00e-15 |
| Shortest length, seven sets | 7,700 | 5.28e-17 | 7.97e-16 |

Near D₂ the original series missed the residual test 75 times. The dual
series passed all 4,200. With automatic selection the sign of the reduced
length was wrong in four cases. For the 1,100 nearby pairs the largest
direction error was 1.84e-8. These observations limit the interpretation of
the small position and length errors.

## Extended verification

The following command checks all 5,968 Taylor reference cases plus
320 meridian and pole starts. It also
repeats the Bulirsch–Stoer comparison with and without projection.

```sh
python paper/jog/check_ode.py build/jog_ode --all --bs
```

The Taylor check allows 1e-12 in the normalized errors, plus one binary64
spacing of m divided by the largest semiaxis for the reduced length.
Near the separating caustic, |m| can exceed a million. The script prints
the unadjusted errors. The Bulirsch–Stoer check includes every returned
result. Its last digits can vary with compiler settings and the math library.
For independent comparison with Karney's implementation, see the optional
[GeographicLib 2.8 adapter](geographiclib/README.md).

For comparison with the recorded Bulirsch–Stoer run on an AVX2 machine,
use the original compiler settings in an x64 Native Tools Command Prompt
after creating the build directory. This uses the static MSVC runtime.
In a local replay, the default Visual Studio CMake build gave 9.74e-11
for the maximum position error on projected returns. The command below
reproduced the reported 1.02e-10. Both runs passed all 56 returns.

```bat
cl /std:c++17 /EHsc /O2 /fp:precise /arch:AVX2 /MT /Iinclude /Fobuild\reference.obj /Febuild\reference.exe paper\jog\ode.cpp
python paper/jog/check_ode.py build/reference.exe --bs
```

For arbitrary inputs, `jog_ode` reads one row per line with the three axes,
three position components, three tangent components and signed length.
It writes the three coordinates, three velocity components, m, m′ and
the step count. The comparison modes `--bs` and `--project` return only
the two vectors and the step count. The [batch theta driver](../article/program/driver.cpp)
accepts `D a1 a2 a3 x1 x2 x3 v1 v2 v3 s series` or
`I a1 a2 a3 x1 x2 x3 y1 y2 y3`. Its outputs are
`X(3) V(3) m iterations ok dual terms dc rho` and
`s m dc vx(3) vy(3) evaluations ok`, respectively. Here `dc = c - D₂`.

Optional high-precision checks use the following tested versions. Install
in a virtual environment. For all 856 long arcs and returns or all 7,700
inverse references, append `--all` to the corresponding check.

```sh
python -m pip install -r paper/jog/requirements.txt
python paper/jog/umbilic/check.py
python paper/jog/quadrature/check.py
python paper/jog/inverse/reference.py
```

For the complete authors' side of Table 4, obtain Charles F. F. Karney's
[Geod3Test-v1.txt](https://doi.org/10.5281/zenodo.12510796) and pass its path.
The [script](cayley.py) checks the original file digest, converts the angles
at 180 bits, and rounds the Cartesian inputs to binary64. It compares both
tangents on the same minimizing arc, accounting for 1,622 azimuth alternatives
and 176 reflections. The opposite umbilics (pair 3) enter only the length
and reduced-length statistics.

```sh
python paper/jog/cayley.py build/jog_driver Geod3Test-v1.txt
```

Additional stress programs use positive integer sizes. For the runs in
Section 6 use `jog_grid 2`, `jog_arcs SEED 100000` for seeds 1–6, and
`jog_stress SEED 25000` for seeds 1–4 and 11–14. The last program tests
five types per seed. Standard-library random distributions can vary between
compilers. See the archived [grid](../article/data/grid.txt),
[direct](../article/data/arcs.txt) and [inverse](../article/data/stress.txt) logs.

## Provenance

The calculation used the [original C++ solver at e584db6](https://github.com/Vonklais/theta-geodesics/blob/e584db63d38c417fb509198628511f1b5b07e65e/include/theta_geodesics/jacobi.hpp)
and the same batch input format as the current driver. The current header
also handles one-off requests for reduced length. The article driver
already prepared the constants for every such request. The additional
reference interfaces expose the numerical procedures separately.
The archive keeps numerical inputs, reference values, selected measurements
and summary statistics. It excludes manuscript files and third-party libraries.
See [NOTICE](../../NOTICE.md) for attribution.
