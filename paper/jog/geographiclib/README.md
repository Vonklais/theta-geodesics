# GeographicLib 2.8 comparison

This optional adapter reruns Karney's direct and inverse solvers for the
GeographicLib columns in Tables 3 and 5. The regular library and the
archived summaries work without it. Use a separate double-precision
installation of [GeographicLib 2.8](https://sourceforge.net/projects/geographiclib/files/distrib-C++/GeographicLib-2.8.zip/download),
a C++17 compiler and Python 3.10+ with its standard library.

From the repository root, with the installed headers and library on the
compiler and linker search paths, run

```sh
mkdir -p build
c++ -std=c++17 -O2 paper/jog/geographiclib/geo.cpp -lGeographicLib -o build/jog_geo
python paper/jog/geographiclib/check.py build/jog_geo
```

In the x64 Native Tools Command Prompt, set `GEOLIB` to the installation
prefix. For a static library built with the Release DLL runtime, use

```bat
if not exist build mkdir build
cl /std:c++17 /EHsc /O2 /fp:precise /MD /DGEOGRAPHICLIB_SHARED_LIB=0 /I"%GEOLIB%\include" paper\jog\geographiclib\geo.cpp "%GEOLIB%\lib\GeographicLib.lib" /Fo:build\geo.obj /Fe:build\jog_geo.exe
python paper\jog\geographiclib\check.py build\jog_geo.exe
```

Match the runtime flag to the library (`/MT` for the static runtime).
The recorded build used MSVC with `/O2 /fp:precise /arch:AVX2`.
Add `--strict` to the Python command to check all reported counts and
three-significant-digit statistics. The default checks the sample sizes,
finite results and median error thresholds. Exact results, including the
number of iterations reaching the limit, can vary with compiler and hardware.

## What is compared

- **Table 3.** The 6,656 requests use the saved sine and cosine pairs and
  distances from [arcs.zip](../direct/arcs.zip). The program converts the
  returned angular coordinates and azimuth to Cartesian position and tangent.
  [angular.zip](angular.zip) holds the authors' independently computed
  references for these rounded angular inputs, keyed by arc ID. Its CSV
  stores `X1 X2 X3 V1 V2 V3` to 30 significant digits. Taylor integration
  supplied the reference through 1,000 longest semiaxes, separated Jacobi
  quadratures for longer arcs. These references differ slightly from those
  for rounded Cartesian inputs. The archived run reached the iteration limit
  on 109 long arcs. They count toward the total sample size and have no
  error value.
- **Table 5.** The program projects the 7,700 [Cartesian endpoint pairs](../../article/data/inverse.csv)
  radially, computes the sines and cosines in 55-digit decimal arithmetic
  and rounds them to binary64. Both solvers share the
  [original Cartesian length references](../inverse/pairs.csv). All pairs
  enter the summary, including the 94 recorded errors above 10⁻¹².

The adapter accepts whitespace-separated rows on standard input. Each
starts with `D` or `I` and the three semiaxis lengths in increasing order.
The C++ code reverses the axes for GeographicLib. Each angle below is a
sine followed by a cosine.

| Mode | Remaining inputs | Output |
|---|---|---|
| D | Initial β, ω, azimuth and signed distance | Final β, ω and azimuth, or `iteration_limit` |
| I | β and ω for each endpoint | Distance and both forward azimuths |
