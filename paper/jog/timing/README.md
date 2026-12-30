# Computation time · Section 6.4

Run `python paper/jog/timing/check.py` from the repository root.
It checks all eight rows of Table 6 with the Python standard library.
These are **archived medians in microseconds per call**, measured on a
single thread of an Intel Core 7 240H, Windows 11, MSVC 19.50, C++17,
`/O2 /fp:precise /arch:AVX2`. Reduced length, input, reference solutions
and ellipsoid setup were outside the timed regions.

| Operation | Cases | Authors | Karney | Bulirsch–Stoer |
|---|---:|---:|---:|---:|
| Geodesic setup | 200 | 10.27 | 24.90 | — |
| First point, s = a₃ | 200 | 11.95 | 29.37 | 8.02 |
| First point, s = 100 a₃ | 200 | 12.17 | 29.10 | 907.2 |
| Next point | 200 | 1.42 | 3.51 | — |
| Cayley, given angles | 500,000 | 9.1 | 184.3 | — |
| Cayley, Cartesian | 498,720 | 8.9 | 178.9 | — |
| Seven sets, given angles | 7,606 | 8.1 | 258.8 | — |
| Seven sets, Cartesian | 7,606 | 9.9 | 351.6 | — |

[lines.csv](lines.csv) retains the per-line median of seven measurements
for each operation on the 200 main geodesics. The first point includes line
setup. For subsequent points each measurement used 1,000 calls on the
same line. The theta calculation returned Cartesian coordinates and a
unit tangent. GeographicLib 2.8 returned angles and azimuth.

[inverse.zip](inverse.zip) contains `histogram.csv` with the observed
time in microseconds and its multiplicity. For each of the two input
conventions we retained the first full run and selected the same pairs
for both methods, requiring both length errors to be at most 1e-12.
`hard` denotes the seven sets in Table 5. The authors' solver always took
Cartesian points. The `angles` and `cartesian` labels indicate whether
GeographicLib received precomputed angles or converted the points within
the timed region. Both solvers returned the distance and two Cartesian
tangents. Batches of 64 pairs alternated the order of the solvers.

For Cayley with given angles the ratio of medians was 20.3, the 95th
percentiles were 24.6 and 882 microseconds, and the full runs took 6.41
and 153.39 seconds. The histograms preserve the medians and percentiles.
They discard individual pair IDs, batch overheads, and the separate
resampling experiment. Timings depend on hardware, inputs and background load.

## Local measurement

The optional [bench program](../../article/program/bench.cpp) provides a
separate microbenchmark of the authors' library on 200 lines. It reports
line setup, subsequent points with and without m, and inverse queries.
Its inverse inputs and measurement protocol differ from Table 6.

```sh
# Bash, single-configuration CMake build
build/jog_bench < paper/article/program/bench_in.txt
```

```powershell
# PowerShell, Visual Studio
Get-Content paper/article/program/bench_in.txt | .\build\Release\jog_bench.exe
```
