# Theta Geodesics

Geodesics on a triaxial ellipsoid in C++17.

`Line` solves the direct problem. Given the semiaxes, a point on the ellipsoid
and a unit tangent, it computes the Cartesian position and tangent at any
requested signed arc length. It prepares a genus-two Riemann theta series once
per geodesic. Each query solves for a bounded correction to the phase, so the
lengths can be supplied in any order.

`Inverse` solves the inverse problem. Given two points, it finds the length of
the shortest geodesic between them and its directions at both ends.

The starting point can lie anywhere on the surface, and two or all three
semiaxes may be equal. The error does not pass from one query to the next,
but it does grow on very long arcs.

## First calculation

In PowerShell or Bash, start at the repository root with CMake 3.20 or newer and a C++17 compiler.

```sh
cmake -S . -B build
cmake --install build --prefix "$PWD/prefix"
cmake -S examples -B build/example "-DCMAKE_PREFIX_PATH=$PWD/prefix"
cmake --build build/example --config Release
ctest --test-dir build/example -C Release -V
```

The install contains the headers and a CMake target. The [example](examples/point.cpp)
uses the installed copy. Double precision requires only the C++ standard library.

```cpp
#include <theta_geodesics/jacobi.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    using namespace jacobi;
    const double u = 1 / std::sqrt(2.0);
    const Ellipsoid E(1, 2, 3);
    const Vec x{1.0 / 3, 4.0 / 3, 2}, v{u, -u, 0};

    const Line line(E, x, v);
    std::cout << std::fixed << std::setprecision(8);
    for (double s : {0.5, 1.0}) {
        auto p = line.position(s);
        std::cout << s << "  " << p.X[0] << "  " << p.X[1] << "  " << p.X[2] << '\n';
    }

    const Inverse back(E, x, line.position(1.0).X);
    std::cout << back.s << '\n';
}
```

The example prints `s x y z` at two arc lengths on the same geodesic, then
the length of the shortest geodesic from the starting point to the last of them.

```text
0.50000000  0.60330040  0.91865815  1.95586525
1.00000000  0.75040219  0.45065827  1.86416469
1.00000000
```

`Ellipsoid` takes the **semiaxis lengths**, smallest first. Use the same length
unit for position, semiaxes and `s`. `position` returns the point `X` and the
tangent `V`. In `Inverse`, the length is `s` and the tangents at the two points
are `vx` and `vy`. If `ok` is `false`, no answer was found.

## Using the results

- [jacobi.hpp](include/theta_geodesics/jacobi.hpp) is the whole program. Its comments describe the remaining options, including the reduced length.
- [The earlier solver](docs/method.md), `geodesic.hpp`, handles the direct problem only. It can also work in 143-bit arithmetic.
- [Reproduce the paper](paper/README.md) connects the implementation to the article, the independent references and the archived timings.
- [Development](CONTRIBUTING.md) explains how to build, test and report a numerical discrepancy.

For a reproducible citation, give the authors and title in [CITATION.cff](CITATION.cff)
and the Git commit used in the calculation. The manuscript is in Russian.

The code is available under the [MIT License](LICENSE). External dependencies
have their own terms, listed in [NOTICE.md](NOTICE.md).
