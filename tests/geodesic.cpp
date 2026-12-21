#include <theta_geodesics/geodesic.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>

namespace {
using Line = jacobi5::Geodesic<double>;
using jacobi5::Method;
constexpr double eps = std::numeric_limits<double>::epsilon();

void require(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <class Call> void rejects(const char* parameter, Call call) {
    try {
        call();
    } catch (const std::invalid_argument& e) {
        require(std::string(e.what()).find(parameter) != std::string::npos, "missing input diagnostic");
        return;
    }
    throw std::runtime_error(std::string("accepted invalid ") + parameter);
}

void compare(const Line::State& got, const Line::State& ref, double axis, double tol) {
    for (int i = 0; i < 6; i++) {
        if (!(std::abs(got[i] - ref[i]) <= tol * (i < 3 ? axis : 1))) {
            std::cerr.precision(17);
            std::cerr << "component " << i << ": " << got[i] << " vs " << ref[i] << '\n';
            throw std::runtime_error("reference mismatch");
        }
    }
}

void open_arc() {
    // E01_A01, first query. Reference from independent separated quadratures.
    const Line::Axes axes{1, 1.001, 1.003};
    const Line::State y{0.017051636843154397, 0.98945213866789928,  -0.15094668452514668,
                        -0.14350005432262850, -0.14624648001670894, -0.97878480857240782};
    const double s = 0.023285827360126135929;
    const Line::State ref{0.01370581442671586216,  0.98578024871561968361,  -0.17369593026490202770,
                          -0.14385686655068279959, -0.16911509404901492859, -0.97504117190558259819};
    jacobi5::Rule<double> rule(53);
    for (auto method : {Method::Theta, Method::Hybrid}) {
        Line line(rule, axes, y, method);
        require(line(0) == y, "s=0 must return the supplied state");
        const auto first = line(s);
        compare(first, ref, axes[2], 128 * eps);
        line(29.0);
        require(line(s) == first, "query depended on previous length");
    }
}

void closed_arc() {
    // E3_2_1_near. The period is supplied to the test only.
    const Line::State y{
        1. / 3, 4. / 3, 2, 0.262928114220786589, 0.339216548966046879, -0.903216994780250202};
    const double period = 15.7543760869706464;
    auto half = y;
    for (int i : {1, 2, 4, 5})
        half[i] = -half[i];
    for (auto method : {Method::Theta, Method::Hybrid}) {
        Line line({1, 2, 3}, y, method);
        compare(line(period), y, 3, 512 * eps);
        compare(line(1.5 * period), half, 3, 512 * eps);
        compare(line(-period), y, 3, 512 * eps);
    }
}

void invariants_and_reversal() {
    const double u = 1 / std::sqrt(2.);
    const Line::Axes axes{1, 2, 3};
    const Line::State y{1. / 3, 4. / 3, 2, u, -u, 0};
    for (auto method : {Method::Theta, Method::Hybrid}) {
        Line line(axes, y, method);
        auto reversed = y;
        for (int i = 3; i < 6; i++)
            reversed[i] = -reversed[i];
        Line back(axes, reversed, method);
        for (double s : {0.001, 0.5, 1.0, 12.0, 64.0}) {
            auto z = line(s);
            auto w = back(-s);
            double f = 0, h = 0, n = 0;
            for (int i = 0; i < 3; i++) {
                double x = z[i] / axes[i];
                f += x * x;
                h += z[i + 3] * z[i + 3];
                n += x * z[i + 3] / axes[i];
                w[i + 3] = -w[i + 3];
            }
            require(std::abs(f - 1) <= 128 * eps, "point left ellipsoid");
            require(std::abs(h - 1) <= 128 * eps, "speed changed");
            require(std::abs(n) <= 128 * eps, "velocity lost tangency");
            compare(w, z, 3, 1024 * eps);
        }
    }
}

void near_separatrix() {
    // S01_A14. At this distance H uses a local series. T can exhaust its iterations.
    const Line::State y{0.47725666920205451303, 1.3647883532320123011,   1.6610473607951440477,
                        0.33701642296700437688, -0.76686325251693546204, 0.54620571453406827342};
    const Line::State ref{0.56235960697013030128, 1.1245458176164846317,   1.8189028660757196581,
                          0.23245482006877376840, -0.82975146395148068569, 0.50742217600058500030};
    Line hybrid({1, 2, 3}, y, Method::Hybrid);
    compare(hybrid(0.3), ref, 3, 128 * eps);
}

void invalid_input() {
    const double u = 1 / std::sqrt(2.);
    const Line::State y{1. / 3, 4. / 3, 2, u, -u, 0};
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    rejects("semiaxes", [&] { Line({-1, 2, 3}, y, Method::Hybrid); });
    rejects("semiaxes", [&] { Line({1, 2, 2}, y); });
    rejects("semiaxes", [&] { Line({1, inf, 3}, y); });
    rejects("precision", [] { jacobi5::Rule<double> rule(143); });
    rejects("coordinate plane", [] { Line({1, 2, 3}, {1, 0, 0, 0, 1, 0}); });
    rejects("ellipsoid", [&] { Line({1, 2, 3}, {.5, 4. / 3, 2, u, -u, 0}); });
    rejects("finite", [&] { Line({1, 2, 3}, {nan, 4. / 3, 2, u, -u, 0}); });
    rejects("unit length", [] { Line({1, 2, 3}, {1. / 3, 4. / 3, 2, 1, -1, 0}); });
    rejects("tangent", [] { Line({1, 2, 3}, {1. / 3, 4. / 3, 2, 1, 0, 0}); });
    Line line({1, 2, 3}, y);
    rejects("arc length", [&] { line(inf); });
    rejects("arc length", [&] { line(nan); });
}
} // namespace

int main() {
    try {
        open_arc();
        closed_arc();
        invariants_and_reversal();
        near_separatrix();
        invalid_input();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
