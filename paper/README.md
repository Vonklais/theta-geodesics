# Reproducing the numerical results

**[Journal of Geodesy numerical supplement](jog/README.md)** covers
*Computing geodesics on a triaxial ellipsoid. The direct and inverse problems*.
Use it for Tables 3–6, Figures 5–6 and the GeographicLib 2.8 comparisons.
See also the [Russian instructions](jog/RUN_RU.md).

## Earlier versions

The earlier Russian article is *Вычисление геодезических на трёхосном эллипсоиде. Прямая
и обратная задачи*. Its data, checks and figure scripts are in
[article](article/README.md).

The following instructions concern an earlier 32-page manuscript,
*Вычисление геодезических на трёхосном эллипсоиде с помощью тета-функций
Римана*, on the direct problem and, in Appendix A, on Kerr orbits. The table,
figure, section and equation numbers below refer to it. The manuscripts and
the third-party solver distributions are not included.

| Question | Procedure |
|---|---|
| Can the library reproduce the six components at each arc length? | [Replay the C++ solver](#replay-the-c-solver) |
| How were Tables 1–4, Figures 1–5 and the timing ratios obtained? | [Jacobi experiments](jacobi/README.md) |
| How were the eight closed geodesics selected? | [Independent resonance calculation](jacobi/periods.py) |
| How does the bounded correction transfer to Kerr orbits? | [Appendix A and Table 5](kerr/README.md) |

## Replay the C++ solver

Build with `THETA_REPLAY=ON` as described in [CONTRIBUTING.md](../CONTRIBUTING.md).
Use Python 3.12 from the repository root. With single-configuration
generators the commands are

```sh
python paper/replay.py build/replay53
python paper/replay.py build-mp/replay143
```

For Visual Studio use `build/Release/replay53.exe` and
`build-mp/Release/replay143.exe`. The second program requires the optional
MPFR build. The Python driver uses only the standard library.

[replay.py](replay.py) reads the original decimal inputs from
[jacobi/data.zip](jacobi/data.zip), runs [evaluate.cpp](evaluate.cpp)
and compares all returned states to the higher-precision references.
It reports the position error divided by the largest semiaxis and the
absolute tangent error. Both are Euclidean norms. The replay includes
additional lengths from the original runs. Use the [row selection](jacobi/README.md)
to recover a specific table. In particular, `near` in the replay combines
returns and half-turns. Table 1 uses only returns.

| Input group | Queries per method and precision | Purpose |
|---|---:|---|
| `old` | 2,400 | 200 geodesics, eight regular and four long arcs each |
| `fresh` | 3,840 | 320 more geodesics on 16 ellipsoids |
| `closed` | 272 | 112 returns and half-turns, 64 interior points and 96 very long arcs |
| `stress` | 168 | Two caustic families approaching the separating value |

The portable check requires complete finite answers outside `stress`.
On the regular open and closed samples it checks both errors against
$2^{18}$ times the spacing at one. This loose regression threshold allows
for phase sensitivity and platform differences. The archived maxima for
these samples reach several thousand spacings. The long-arc and boundary
runs are reported separately because the same tolerance fails there.

### Exact comparison with the research build

Add `--strict` to require the [original output fingerprints](baseline.sha256).
They cover 6,680 requests per method and precision, including failed queries.
The digest is SHA-256 over the original `value` rows for modes 1727 and 3775,
in run order, with LF line endings and each error field reduced to `ERROR`.
It covers all six printed components on successes and the exact location of
every failure. The original MSVC 14.50 x64 build used `/O2 /fp:precise` and
MPFR C++ 3.7.2 with MPFR 4.2.2 for the 143-bit runs.

The Windows replay matched all eight fingerprints. In the boundary sample
T failed on 6 queries at 53 bits and 8 at 143 bits. H failed on 2 and 3,
respectively. These were failures of scalar inversion. More precision alone
does not ensure convergence when the theta sum is truncated. Other compilers
or math libraries can give different last bits and different failure sets.

### Relationship to the research code

[geodesic.hpp](../include/theta_geodesics/geodesic.hpp) rejects inconsistent
states and invalid semiaxes before evaluating the series. The experimental
mode switches, including the wider lattice
`Geodesic<T,true>`, are excluded from the library. Results of those controls
remain in the paper data.

Timing tables use the recorded measurements, including the original
GeographicLib 2.7 Cartesian adapter. No timing comparison is run by the
installation tests. The Kerr experiment uses a separate Fourier
representation and shares only the idea of a bounded time correction.
