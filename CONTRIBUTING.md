# Building and testing

Use a C++17 compiler and CMake 3.20 or newer. Keep the default rounding
mode and avoid fast-math options. The quadrature and phase reduction depend
on the evaluation order of floating-point expressions.

```sh
cmake -S . -B build -DTHETA_TESTS=ON -DTHETA_REPLAY=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Also run the [installation example](README.md#first-calculation). It locates
the installed package with `find_package`. Its test checks the printed rows.
Neither tests nor examples write reference data.

To run the optional 143-bit tests and [paper calculation](paper/README.md)
install the development headers for MPFR C++, MPFR and GMP and their required
libraries. For a standard system installation run

```sh
cmake -S . -B build-mp -DTHETA_TESTS=ON -DTHETA_REPLAY=ON -DTHETA_MPFR=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-mp --config Release
ctest --test-dir build-mp -C Release --output-on-failure
```

For nonstandard locations specify `MPREAL_INCLUDE_DIR`, `MPFR_INCLUDE_DIR`,
`GMP_INCLUDE_DIR`, `MPFR_LIBRARY` and `GMP_LIBRARY` as CMake cache entries.
On Windows put the corresponding DLL directory on `PATH`. The exported
target carries no MPFR dependency. Consumers choosing this arithmetic must
link MPFR and GMP in their own program.

## Numerical changes

`tests/jacobi.cpp` checks the article's program on an open arc, umbilic points,
points on the axes, an ellipsoid of revolution and a sphere. The other fast
tests cover both caustic families, a nearly spherical ellipsoid,
a near-separatrix short arc, a closed orbit and its half-turn symmetry.
They check tangency, speed, reversal and independence of query order.
Position differences are scaled by the largest semiaxis. The tests allow
128 binary64 spacings at one for short arcs and constraints, 512 for the
return and 1,024 for the two computations in the reversal test.
These margins allow for phase error over longer lengths and variation in
elementary functions. They are regression tolerances for the listed cases.
The MPFR return has an absolute component tolerance of 2⁻¹³².

For a change to the arithmetic, run the [full replay](paper/README.md)
and describe any differences, including failures. Keep the original data
and fingerprints intact. Include a small regression test with a separate
reference or a geometric identity for each numerical fix.

To report a problem, open an issue on the repository hosting your copy.
Include the commit, compiler and flags, precision, axes, six initial
components, length, method and expected result or exception. For a patch,
include the test command and explain which cases the change affects.
