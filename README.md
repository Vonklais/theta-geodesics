# Theta Geodesics

Given three increasing semiaxes, a point on the ellipsoid and a unit tangent,
compute the Cartesian position and tangent at any requested signed arc length.
The C++17 library prepares a genus-two Riemann theta series once per geodesic.
Each query solves for a bounded correction to the phase, so the lengths can
be supplied in any order.

The solver covers regular triaxial geodesics. The starting point must be off
the coordinate planes and away from turning points. Accuracy deteriorates
near the caustic separating the two families and on sufficiently long arcs.

## First calculation

In PowerShell or Bash, start at the repository root with CMake 3.20 or newer and a C++17 compiler.

```sh
cmake -S . -B build
cmake --install build --prefix "$PWD/prefix"
cmake -S examples -B build/example "-DCMAKE_PREFIX_PATH=$PWD/prefix"
cmake --build build/example --config Release
ctest --test-dir build/example -C Release -V
```

The install contains four headers and a CMake target. The [example](examples/point.cpp)
uses the installed copy. Double precision requires only the C++ standard library.

```cpp
#include <theta_geodesics/geodesic.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    using Line = jacobi5::Geodesic<double>;
    double u = 1 / std::sqrt(2.0);
    Line line({1, 2, 3}, {1.0 / 3, 4.0 / 3, 2, u, -u, 0});

    for (double s : {0.5, 1.0}) {
        auto y = line(s);
        std::cout << std::fixed << std::setprecision(8) << s << "  " << y[0] << "  " << y[1] << "  "
                  << y[2] << '\n';
    }
}
```

The example prints `s x y z` at two arc lengths on the same geodesic.

```text
0.50000000  0.60330040  0.91865815  1.95586525
1.00000000  0.75040219  0.45065827  1.86416469
```

Replace the first array with the **semiaxis lengths**, smallest first.
The second array and the return value both have the order `x, y, z, vx, vy, vz`.
Use the same length unit for position, semiaxes and `s`.

## Using the results

- [API and method](docs/method.md) covers the initial tangent, the hybrid option for short arcs, 143-bit arithmetic and failure modes.
- [Reproduce the paper](paper/README.md) connects the implementation to the manuscript, the independent references and the archived timings.
- [Development](CONTRIBUTING.md) explains how to build, test and report a numerical discrepancy.

For a reproducible citation, give the author and title in [CITATION.cff](CITATION.cff)
and the Git commit used in the calculation. The manuscript is in Russian.
See [authorship and terms](NOTICE.md) for reuse and external dependencies.
