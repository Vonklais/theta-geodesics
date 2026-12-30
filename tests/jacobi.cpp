#include <theta_geodesics/jacobi.hpp>
#include <theta_geodesics/jacobi_ode.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace jacobi;
constexpr double eps = std::numeric_limits<double>::epsilon();

void require(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

double distance(const Vec& a, const Vec& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

// Solve the inverse problem and follow the geodesic from x to y again.
void round_trip(const Ellipsoid& E, const Vec& x, const Vec& y, double tol) {
    Inverse back(E, x, y);
    require(back.ok, "no answer to the inverse problem");
    auto end = Line(E, x, back.vx).position(back.s);
    require(end.ok && distance(end.X, y) <= tol * E.a[2], "the geodesic missed the second point");
    require(distance(end.V, back.vy) <= tol, "wrong direction at the second point");
}

void open_arc() {
    // E01_A01, first query. Reference from independent separated quadratures.
    const Ellipsoid E(1, 1.001, 1.003);
    const Vec x{0.017051636843154397, 0.98945213866789928, -0.15094668452514668};
    const Vec v{-0.14350005432262850, -0.14624648001670894, -0.97878480857240782};
    const Vec X{0.01370581442671586216, 0.98578024871561968361, -0.17369593026490202770};
    const Vec V{-0.14385686655068279959, -0.16911509404901492859, -0.97504117190558259819};
    auto p = Line(E, x, v).position(0.023285827360126135929);
    require(p.ok && distance(p.X, X) <= 16 * eps && distance(p.V, V) <= 16 * eps, "reference mismatch");
}

void umbilic_start() {
    // Every geodesic from an umbilic point passes through the opposite one after the same length,
    // half the perimeter of the ellipse with semiaxes 1 and 3.
    const Ellipsoid E(1, 2, 3);
    const Vec x{std::sqrt(3. / 8), 0, 3 * std::sqrt(5. / 8)}, y{-x[0], 0, -x[2]};
    const double half = 6.682446610277629115;
    for (double angle : {0.3, 1.0, 2.5}) {
        const double r = std::hypot(x[2] / 9, x[0]);
        const Vec v{std::cos(angle) * x[2] / 9 / r, std::sin(angle), -std::cos(angle) * x[0] / r};
        auto p = Line(E, x, v).position(half);
        require(p.ok && distance(p.X, y) <= 256 * eps, "missed the opposite umbilic point");
    }
}

void middle_value() {
    // The first trial value of the caustic parameter equals D2, where both integrals diverge.
    const Ellipsoid E(1, 2, 3);
    const Vec x{0.6100549035184951, 0.13465249361023268, 2.3684808888098687}, y{-x[0], -x[1], x[2]};
    Inverse g(E, x, y, true);
    require(g.ok && std::abs(g.s - 1.8688540546089047) <= 8 * eps, "wrong length");
    // The direct problem gives the reduced length by a different formula.
    auto p = Line(E, x, g.vx, 0, true).position(g.s, true);
    require(p.ok && std::abs(g.m - p.m) <= 256 * eps, "the two reduced lengths differ");
    round_trip(E, x, y, 64 * eps);
}

void reduced_length() {
    const Ellipsoid E(1, 2, 3);
    const double u = std::sqrt(0.5);
    const Vec x{1./3, 4./3, 2}, v{u, -u, 0};
    for (double s : {1., 0., -3., 10.}) {
        const auto ref = integrate_jacobi(E, x, v, s);
        for (int force : {0, 1, 2}) {
            const auto a = Line(E, x, v, force).position(s, true);
            const auto b = Line(E, x, v, force, true).position(s, true);
            require(a.ok && b.ok && a.m == b.m, "one-off request for m failed");
            require(distance(a.X, ref.X) < 2e-13 && distance(a.V, ref.V) < 2e-13
                    && std::abs(a.m - ref.m) < 2e-12, "Taylor check failed");
        }
    }

    // Section 6.2, extra-3. The regular reduced-length formula is singular
    // here, even though its position and arc-length residual are accurate.
    const auto exact = integrate_jacobi({1, 5, 7}, {u, 0, 7*u},
        {0.10816501943328263, 0.644217687237691, -0.7571551360329785}, 35);
    require(std::abs(exact.m - 0.48433585470219604) < 5e-13, "umbilic Jacobi field");
    const auto p = integrate_jacobi({2, 2, 2}, {2, 0, 0}, {0, 1, 0}, -7);
    require(std::abs(p.m - 2*std::sin(-3.5)) < 8*eps &&
            std::abs(p.dm - std::cos(-3.5)) < 8*eps, "Jacobi field on a sphere");
    bool stopped = false;
    try { integrate_jacobi(E, x, v, 10, 1); }
    catch (const std::runtime_error&) { stopped = true; }
    require(stopped, "Taylor step limit ignored");
}

void special_points() {
    const double q = std::sqrt(1. / 3);
    round_trip({1, 2, 3}, {q, 2 * q, 3 * q}, {-q, 2 * q, -3 * q}, 64 * eps);
    // A quarter of the middle ellipse, along which the motion is unstable.
    round_trip({1, 2, 3}, {1, 0, 0}, {0, 0, 3}, 2048 * eps);
    round_trip({1, 1, 2}, {q, q, 2 * q}, {-q, q, -2 * q}, 64 * eps);
    // On the unit sphere the length is the angle between the points.
    const Vec x{q, q, q}, y{0.6, 0, -0.8};
    Inverse g({1, 1, 1}, x, y);
    require(g.ok && std::abs(g.s - std::acos(dot(x, y))) <= 8 * eps, "wrong length on the sphere");
}
} // namespace

int main() {
    try {
        open_arc();
        umbilic_start();
        middle_value();
        reduced_length();
        special_points();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
