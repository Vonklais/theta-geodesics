// The reduced length found in the inverse problem against the numerical solution of the Jacobi equation m''+Km=0 along the same geodesic
// (Runge-Kutta method, 6000 steps).  Bodies: triaxial, nearly biaxial, nearly spherical, of revolution, sphere.  Pairs of points: any; on one
// half of a meridian or on opposite halves, exactly or almost, also in the coordinate planes; the first point at a pole.
// usage: reduced body pairs     (body: 0..13)
#include "jacobi.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace jacobi;
struct State { double y[8]; };                          // x, v, m, m'
static State rhs(const Ellipsoid& E, const State& s) {
    double a = 0, b = 0; State r;
    for (int i = 0; i < 3; ++i) { a += sq(s.y[i + 3]) / E.D[i]; b += sq(s.y[i] / E.D[i]); r.y[i] = s.y[i + 3]; }
    for (int i = 0; i < 3; ++i) r.y[i + 3] = -a / b * s.y[i] / E.D[i];
    r.y[6] = s.y[7]; r.y[7] = -s.y[6] / (E.D[0] * E.D[1] * E.D[2] * b * b); return r;
}
static State add(const State& s, const State& d, double h) { State r; for (int i = 0; i < 8; ++i) r.y[i] = s.y[i] + h * d.y[i]; return r; }
int main(int, char** argv) {
    const int body = std::atoi(argv[1]), pairs = std::atoi(argv[2]), steps = 6000;
    const double ax[][3] = {{1, 2, 3}, {1, 1.5, 2}, {1, 1.4, 4}, {1, 1 + 1e-3, 2}, {1, 1 + 1e-6, 2}, {1, 1 + 1e-10, 2}, {1, 1 + 1e-14, 2}, {1, 2 - 1e-4, 2}, {1, 2 - 1e-8, 2}, {1, 1 + 1e-7, 1 + 3e-7}, {1, 1, 2}, {1, 2, 2}, {1, 1, 1.01}, {1, 1, 1}};
    const double* a = ax[body]; const Ellipsoid E(a[0], a[1], a[2]); const int p = a[1] - a[0] < a[2] - a[1] ? 0 : 1, q = p + 1, r = 3 - p - q;       // r: the axis
    std::mt19937_64 g(5); std::uniform_real_distribution<double> U(0, 1);
    std::vector<double> e; int none = 0, mx = 0; double miss = 0;
    for (int k = 0; k < 10; ++k) for (int i = 0; i < pairs; ++i) {
        const bool plane = k > 2 && k < 7;              // 3,4: one coordinate plane through the axis, 5,6: the other one
        const double ph = !plane ? 2 * pi * U(g) : (k < 5 ? 0 : 0.5 * pi) + (U(g) < .5 ? 0 : pi);
        const double dphi = k == 0 || k == 7 ? 2 * pi * U(g) : (k == 2 || k == 4 || k == 6 || k == 9 ? pi : 0) + (k > 7 ? (U(g) - .5) * std::pow(10, -16 * U(g)) : 0);
        auto at = [&](double f, double z) {
            Vec w; const double R = std::sqrt(1 - z * z); w[p] = a[p] * R * std::cos(f); w[q] = a[q] * R * std::sin(f); w[r] = a[r] * z;
            if (plane) w[k < 5 ? q : p] = 0;
            return w;
        };
        Vec x = at(ph, k == 7 ? (U(g) < .5 ? 1. : -1.) : 2 * U(g) - 1); const Vec y = at(ph + dphi, 2 * U(g) - 1); if (k == 7) x[p] = x[q] = 0;
        const Inverse I(E, x, y, true); if (!I.ok) { ++none; continue; } mx = std::max(mx, I.evals - 1);
        State s; for (int j = 0; j < 3; ++j) { s.y[j] = x[j]; s.y[j + 3] = I.vx[j]; } s.y[6] = 0; s.y[7] = 1; const double h = I.s / steps;
        for (int j = 0; j < steps; ++j) {
            const State k1 = rhs(E, s), k2 = rhs(E, add(s, k1, h / 2)), k3 = rhs(E, add(s, k2, h / 2)), k4 = rhs(E, add(s, k3, h));
            for (int n = 0; n < 8; ++n) s.y[n] += h / 6 * (k1.y[n] + 2 * k2.y[n] + 2 * k3.y[n] + k4.y[n]);
        }
        double d = 0; for (int j = 0; j < 3; ++j) d += sq(s.y[j] - y[j]); miss = std::max(miss, std::sqrt(d) / a[2]);
        const double t = std::fabs(std::fabs(s.y[6]) - I.m) / a[2]; e.push_back(t < 9 ? t : 9);
    }
    std::sort(e.begin(), e.end());
    std::printf("axes %.15g %.15g %.15g pairs %zu no answer %d | reduced length: median difference %.1e, largest %.1e | end point: largest %.1e | evaluations up to %d\n", a[0], a[1], a[2], e.size(), none, e[e.size() / 2], e.back(), miss, mx);
}
