# Evaluating a geodesic with the earlier solver

This page describes `geodesic.hpp`, which handles the direct problem in double
and 143-bit arithmetic. The article uses a later program,
[jacobi.hpp](../include/theta_geodesics/jacobi.hpp), described in the [README](../README.md).
Section numbers below refer to the [earlier manuscript](../paper/README.md).

Include `<theta_geodesics/geodesic.hpp>`. In a separate CMake project, set
`CMAKE_PREFIX_PATH` to the absolute installation prefix and link the exported target.

```cmake
find_package(ThetaGeodesics CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE ThetaGeodesics::theta_geodesics)
```

## Initial state

`jacobi5::Geodesic<double>` takes two arrays. `Axes` is `std::array<double,3>`,
containing $0<a_1<a_2<a_3$. `State` is `std::array<double,6>` with the position
$X$ followed by $V=dX/ds$. In the [manuscript](../paper/README.md),
$D_i=a_i^2$ and $D=\operatorname{diag}(D_1,D_2,D_3)$. The constraints are

$$
X^\mathsf{T}D^{-1}X=1,\qquad V^\mathsf{T}V=1,\qquad X^\mathsf{T}D^{-1}V=0.
$$

For a trial direction $w$, set $g=D^{-1}X$, subtract $g(w\cdot g)/(g\cdot g)$
from $w$, then normalize the remaining vector. A direction parallel to $g$
has no tangential component. If the semiaxes were supplied in descending
order, reverse each of the three triples separately, including the velocity.
Undo the permutation on both output triples.

In the [example](../examples/point.cpp), $g=(1/3,1/3,2/9)$, so $(1,-1,0)$ is
tangent. All lengths are in the same units. For very large or small scales,
divide the semiaxes, position and requested lengths by $a_1$. Multiply the
returned position by $a_1$ and leave the tangent unchanged.

## Queries and cost

`line(s)` returns a `State` by value. Negative lengths follow the same parametrization
backwards. The reported velocity always points in the direction of increasing
$s$. `line(0)` returns the input unchanged. The line owns its coefficients.

`Method::Theta` (T) is the default. `Method::Hybrid` (H) adds three Taylor
expansions at setup. The first covers a neighbourhood of zero, the next two
extend coverage in the positive direction. H uses T outside their intervals
or if local arc inversion fails. For a single query the extra setup can cost
more than it saves. To compare both methods or prepare several lines, reuse
the quadrature nodes and weights.

```cpp
using namespace jacobi5;
Rule<double> rule;
Geodesic<double> direct(rule, axes, state);
Geodesic<double> hybrid(rule, axes, state, Method::Hybrid);
auto a = direct(s);
auto b = hybrid(s);
```

## From length to phase

[Quadrature](../include/theta_geodesics/detail/quadrature.hpp) (§§8.1–8.2)
recovers the signed distances to the branch points. It integrates from the
nearer endpoint and keeps the remaining half-periods as integers. Each
Gauss–Legendre panel has 16 nodes in binary64 or 40 at 143 bits. Only the
panel next to the endpoint is bisected while its width exceeds the distance
to the nearest imaginary singularity in the transformed variable.

[The direct solver](../include/theta_geodesics/detail/theta.hpp) (§8.3)
stores the frequency vector $\omega$ in `om`. The auxiliary parameter $\eta$
and the length satisfy $s=a\eta+h(p_0+U\eta)$, with $\omega=U/a$ and $h$
periodic. First reduce $p_s=p_0+\omega s$ modulo 2. Then solve for the
bounded difference $u=a\eta-s$ (`q` in the loop),

$$
G_s(u)=u+h(p_s+\omega u)=0.
$$

Here $h(p)=F(p)-F(p_0)$ is `jet.f - f0`, a difference of logarithmic
derivatives of the denominator theta function. Only that series is needed
during the scalar solve. The three numerator series enter at the final phase.
Doubled integer indices encode half-characteristics. The fixed cutoffs
$N=8,10$ correspond to 53 and 143 bits. Terms below the weight threshold
$\epsilon/10^8$ are omitted, where $\epsilon=2^{1-b}$ at $b$ bits.

The loop starts at zero and takes safeguarded Newton steps, bisecting the
bracket when needed. The stopping criterion is $|G_s(u)|\le 48\epsilon$.
The signed residual $\rho$ (`r`) is the error in arc length for otherwise
exact data. The solver moves back by $\rho V$, corrects the position along
the normal, and adjusts the tangent. In §8.3, Eq. (43), the position error
after the two shifts is at most $(a_3/a_1^2)^2|\rho|^3$ **if solving for the
scalar root is the only source of error**. This excludes frequency error,
series truncation and rounding. An error in $\omega$ can produce a phase
error proportional to $|s|$ even though each query is independent.

[The local expansions](../include/theta_geodesics/detail/forward.hpp) (§8.4)
have degrees 42 and 82. The last six coefficients set an empirical interval
for each expansion. There is no certified error bound for this switch.

## Domain and errors

- An invalid semiaxis order, nonfinite argument, coordinate-plane start,
  inconsistent initial state or precision mismatch raises `std::invalid_argument`.
  The input check allows $128\epsilon$ in each of the three constraints above,
  multiplying the last residual by $a_1$ to make it dimensionless. This guard
  detects input mistakes and leaves the supplied state unchanged.
- The regular formula excludes initial turning points and singular caustics.
  A detected degeneracy, excessive subdivision, failure to bracket the root,
  exhaustion of 120 iterations or a nonfinite result raises `std::runtime_error`.
  Near a singularity, rounded data can also yield a finite, inaccurate answer.
- The [boundary sample](../paper/jacobi/README.md) approaches $c=D_2$.
  No automatic switch to a wider theta sum or to an umbilic solution is made.
  For sensitive calculations check convergence independently.

## 143-bit arithmetic

Use MPFR C++ with MPFR and GMP. Include `<mpreal.h>` before the solver
header. Set `mpfr::mpreal::set_default_prec(143)` before constructing any
input, then use `Geodesic<mpfr::mpreal>`. Parse decimals from strings.
A literal like `0.1` has already been rounded to double.
Keep the precision fixed and rounding to nearest throughout the process.
The solver caches constants for each scalar type. See the [complete
example](../tests/mpfr.cpp) and [build instructions](../CONTRIBUTING.md).
