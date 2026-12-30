# Inverse problem · Section 6.3

From the repository root, rebuild Tables 4 and 5 with Python 3.10+ and its
standard library. The script checks the reported figures to three significant
digits and exits with an error on a discrepancy.

```sh
python paper/jog/inverse/check.py
```

To also solve the 7,700 pairs and nine Cayley examples with the installed
compiler, build the [C++ driver](../../article/program/driver.cpp) and run
the same check through CTest.

```sh
cmake -S . -B build -DTHETA_JOG=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target jog_driver
ctest --test-dir build -C Release -R "^jog_inverse$" -V
```

The equivalent Python option is `--driver build/jog_driver` for a single
configuration or `--driver build/Release/jog_driver.exe` for Visual Studio.
GeographicLib 2.8 results are read from the archive in both modes.

## Cayley's ellipsoid · Table 4

[cayley.csv](cayley.csv) keeps the minimum, the central rank(s) and the top
ten errors for each method and metric, sorted by error then pair number.
Ranks and pair numbers start at one. The smallest error in each upper tail
is below the comparison threshold of 1e-12, so the ten rows cover every
exceedance. The medians, maxima, worst pair numbers and counts can thus
be recovered from 63 rows. The archive omits the full series of individual
scores.

The references are Charles F. F. Karney's
[Geod3Test-v1](https://doi.org/10.5281/zenodo.12510796). GeographicLib
received the tabulated angles. Our solver received Cartesian endpoints
rounded to binary64. Both results were scored against the original tables.
Length and reduced-length errors (`Es`, `Em`) are absolute differences
divided by the longest semiaxis. For `Edir`, take the larger Euclidean
error of the two forward tangents, minimizing over complete shortest arcs
when there is a choice. Pair 3, opposite umbilics, is excluded only for
`Edir`. The two `Em` exceedances occur at pairs 4153 and 172361.

[cayley_cases.csv](cayley_cases.csv) serves a separate regression test.
It contains nine rounded Cartesian inputs on semiaxes
`(0.7071067811865476, 1, 1.4142135623730951)` and the lengths `s_ref` and
`m_ref` obtained by shooting on the corresponding branch with a
double-double Taylor integrator. These references use the rounded inputs
projected radially onto the ellipsoid. The nine cases include the largest
errors from Table 4 and the coordinate conversion example 451146.

## Seven sets · Table 5

The Cartesian [inputs](../../article/data/inverse.csv) and
[pairs.csv](pairs.csv) have matching row order. `pair` starts at one within
each set. Each set contains 100 pairs per ellipsoid on 11 ellipsoids. The
[generator](../../article/checks/run_inverse.py) records the sampling rules.

| Set | Endpoints | Maximum Es, ours | Maximum Es, Karney |
|---|---|---:|---:|
| random | Independent random points | 5.29e-16 | 1.50e-15 |
| close | Nearby | 1.80e-16 | 5.45e-14 |
| antipodal | Nearly antipodal | 7.97e-16 | 1.86e-15 |
| planes | Near coordinate planes | 5.29e-16 | 9.52e-7 |
| umbilic | One near an umbilic | 7.11e-16 | 2.48e-12 |
| plane2 | Both near X2 = 0 | 4.79e-16 | 4.48e-3 |
| middle | Caustic parameter near D2 | 2.23e-16 | 4.16e-14 |

* `s`, `m` and `s_karney` are binary64 results stored as round-trip
  decimals. The two length columns share the same Cartesian reference
  `s_ref`, obtained by solving the stationary-action equation at 170 bits.
  The checker subtracts before rounding the error to binary64. All 7,700
  rows enter the summary, including all 94 GeographicLib exceedances.
* `m_ref` comes from integrating the geodesic and Jacobi equations, with
  256-bit refinements on 172 selected pairs. Extra decimal places preserve
  the calculations and do not imply that all digits are accurate.
* `vx1` to `vy3` are 21-significant-digit reference tangents at the start
  and end, both directed from x to y. `dir_error` and `dir_error_karney`
  are the recorded direction errors for the original Cartesian endpoints.

The live check requires a finite, successful result and `Es <= 1e-12`.
It checks `Em <= 1e-12` on all seven sets and `Em <= 1e-9` on the nine
Cayley examples to allow the observed loss at pair 4153. It tests both
tangents on the seven sets with `Edir <= 1e-10`, relaxed to `1e-7` for
nearby endpoints where small changes in position can strongly affect
direction. These are regression tolerances for these samples.
