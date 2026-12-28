// The direct problem on many random arcs: is the equation for the correction u always solved, and does the motion backwards from the end
// point return to the start?   usage: arcs seed geodesics
#include "jacobi.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace jacobi;
int main(int, char** argv) {
    std::mt19937_64 g(std::atoi(argv[1])); const int n = std::atoi(argv[2]);
    std::normal_distribution<double> N; std::uniform_real_distribution<double> U(0, 1);
    std::vector<double> back[3]; long arcs = 0, none = 0; int mx = 0;
    for (int i = 0; i < n; ++i) {
        const double a2 = 1 + (i % 3 == 0 ? std::pow(10, -4 * U(g)) : 3 * U(g)), a3 = a2 + (i % 5 == 0 ? std::pow(10, -4 * U(g)) : 3 * U(g)); const double a[3] = {1, a2, a3}; const Ellipsoid E(1, a2, a3);
        auto start = [&](const Vec& x, Vec v) { double k = 0, q = 0; for (int j = 0; j < 3; ++j) { k += v[j] * x[j] / E.D[j]; q += sq(x[j] / E.D[j]); } for (int j = 0; j < 3; ++j) v[j] -= k / q * x[j] / E.D[j]; const double r = std::sqrt(dot(v, v)); for (int j = 0; j < 3; ++j) v[j] /= r; return v; };
        Vec x, v; double s = 0; for (int j = 0; j < 3; ++j) { x[j] = a[j] * N(g); v[j] = N(g); s += sq(x[j] / a[j]); } for (int j = 0; j < 3; ++j) x[j] /= std::sqrt(s); v = start(x, v);
        const Line L(E, x, v);
        for (int d = 0; d < 3; ++d) for (int j = 0; j < 4; ++j) {
            const double t = a3 * std::pow(10, -1 + d + U(g)); const auto o = L.position(t); ++arcs; mx = std::max(mx, o.it); if (!o.ok) { ++none; continue; }
            if (j) continue;
            const auto b = Line(E, o.X, start(o.X, Vec{-o.V[0], -o.V[1], -o.V[2]})).position(t); double e = 0; for (int k = 0; k < 3; ++k) e += sq(b.X[k] - x[k]); back[d].push_back(std::sqrt(e) / a3); none += !b.ok; ++arcs; mx = std::max(mx, b.it);
        }
    }
    std::printf("arcs %ld, not solved %ld, iterations up to %d; return to the start, median and 99.9%%:", arcs, none, mx);
    for (int d = 0; d < 3; ++d) { std::sort(back[d].begin(), back[d].end()); const size_t m = back[d].size(); std::printf("  s/a3 %g..%g %.1e %.1e", std::pow(10, d - 1), std::pow(10, d), back[d][m / 2], back[d][size_t(.999 * m)]); } std::printf("\n");
}
