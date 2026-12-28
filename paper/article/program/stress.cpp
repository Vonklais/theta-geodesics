// closure and symmetry of the inverse problem on many random pairs.  usage: stress seed pairs
#include "jacobi.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace jacobi;
int main(int argc, char** argv) {
    std::mt19937_64 g(std::atoi(argv[1])); const int n = std::atoi(argv[2]);
    std::normal_distribution<double> N; std::uniform_real_distribution<double> U(0, 1);
    const char* name[5] = {"random", "close", "antipodal", "planes", "umbilic"};
    for (int kind = 0; kind < 5; ++kind) {
        std::vector<double> cl, sy; int bad = 0, shown = 0; long ev = 0; int mx = 0;
        for (int i = 0; i < n; ++i) {
            const double a2 = 1 + (i % 3 == 0 ? std::pow(10, -4 * U(g)) : 3 * U(g)), a3 = a2 + (i % 5 == 0 ? std::pow(10, -4 * U(g)) : 3 * U(g));
            const double a[3] = {1, a2, a3}; Ellipsoid E(1, a2, a3);
            auto fix = [&](Vec& p) { double s = 0; for (int k = 0; k < 3; ++k) s += sq(p[k] / a[k]); s = 1 / std::sqrt(s); for (int k = 0; k < 3; ++k) p[k] *= s; };
            Vec x, y; for (int k = 0; k < 3; ++k) { x[k] = a[k] * N(g); y[k] = a[k] * N(g); } fix(x); fix(y);
            if (kind == 1 || kind == 2) { const double h = std::pow(10, kind == 1 ? -1 - 6 * U(g) : -1 - 5 * U(g)); for (int k = 0; k < 3; ++k) y[k] = (kind == 1 ? x[k] : -x[k]) + h * a[k] * N(g); fix(y); }
            if (kind == 3) { x[g() % 3] *= std::pow(10, -1 - 14 * U(g)); y[g() % 3] *= std::pow(10, -1 - 14 * U(g)); fix(x); fix(y); }
            if (kind == 4) { const double h = std::pow(10, -1 - 12 * U(g)); x = {std::sqrt(E.al / (E.al + E.be)) * (g() % 2 ? 1. : -1.) + h * N(g), h * N(g), a3 * std::sqrt(E.be / (E.al + E.be)) * (g() % 2 ? 1. : -1.) + h * N(g)}; fix(x); }
            Inverse I(E, x, y), J(E, y, x); ev += I.evals; mx = std::max(mx, I.evals);
            if (!I.ok || !(I.s == I.s)) { ++bad; if (shown++ < 3) std::printf("   bad %.17g %.17g  %.17g %.17g %.17g  %.17g %.17g %.17g s=%g\n", a2, a3, x[0], x[1], x[2], y[0], y[1], y[2], I.s); continue; }
            sy.push_back(std::fabs(I.s - J.s) / a3);
            Line L(E, x, I.vx); auto o = L.position(I.s); double d = 0; for (int k = 0; k < 3; ++k) d += sq(o.X[k] - y[k]); d = std::sqrt(d) / a3; if (!(d == d)) d = 9;
            cl.push_back(d);
            if (d > 1e-9 && shown++ < 3) std::printf("   closure %.2e  I 1 %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g  dc=%.3g ev=%d s-s'=%.2g\n", d, a2, a3, x[0], x[1], x[2], y[0], y[1], y[2], I.dc, I.evals, I.s - J.s);
        }
        std::sort(cl.begin(), cl.end()); std::sort(sy.begin(), sy.end()); const size_t m = cl.size();
        std::printf("%-10s pairs %zu failed %d | closure median %.1e 99%% %.1e 99.99%% %.1e max %.1e | symmetry 99.99%% %.1e max %.1e | evaluations %.2f max %d\n", name[kind], m, bad,
                    cl[m / 2], cl[size_t(.99 * m)], cl[size_t(.9999 * m)], cl[m - 1], sy[size_t(.9999 * m)], sy[m - 1], double(ev) / n, mx);
    }
}
