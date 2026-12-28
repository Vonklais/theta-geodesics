// The inverse problem on a grid of simple points, where exact coincidences are frequent.  Points: rays (i,j,k), |i|,|j|,|k|<=N, on ellipsoids with
// simple semi-axes; the answer is substituted into the direct problem, the pair is solved in both directions.   usage: grid N
#include "jacobi.hpp"
#include <cstdio>
#include <cstdlib>
#include <numeric>
using namespace jacobi;
int main(int argc, char** argv) {
    const int N = argc > 1 ? std::atoi(argv[1]) : 2, part = argc > 2 ? std::atoi(argv[2]) : -1;
    const double ax[][3] = {{1, 2, 3}, {1, 1.5, 2}, {1, 1.25, 1.5}, {std::sqrt(1.), std::sqrt(2.), std::sqrt(3.)}, {1, 1.1, 1.2}, {2, 3, 4}, {std::sqrt(.5), 1, std::sqrt(2.)}, {1, 1, 2}, {1, 2, 2}, {1, 1, 1}};
    int e = -1;
    for (auto& a : ax) {
        if (++e, part >= 0 && e != part) continue;
        const Ellipsoid E(a[0], a[1], a[2]);
        for (int scaled = 0; scaled < 2; ++scaled) {
            std::vector<Vec> p;
            for (int i = -N; i <= N; ++i) for (int j = -N; j <= N; ++j) for (int k = -N; k <= N; ++k) {
                if (std::gcd(std::gcd(i, j), k) != 1) continue;
                Vec x{double(i), double(j), double(k)};
                if (scaled) for (int q = 0; q < 3; ++q) x[q] *= a[q];
                double s = 0; for (int q = 0; q < 3; ++q) s += sq(x[q] / a[q]);
                for (int q = 0; q < 3; ++q) x[q] /= std::sqrt(s);
                p.push_back(x);
            }
            long n = 0, none = 0, miss = 0, asym = 0; int mx = 0, shown = 0; double worst = 0, ws = 0; std::vector<double> cl;
            for (auto& x : p) for (auto& y : p) {
                if (&x == &y) continue;
                ++n; Inverse I(E, x, y), J(E, y, x); mx = std::max(mx, I.evals);
                if (!I.ok) { ++none; if (shown++ < 3) std::printf("   none: I %.17g %.17g %.17g  %.17g %.17g %.17g  %.17g %.17g %.17g\n", a[0], a[1], a[2], x[0], x[1], x[2], y[0], y[1], y[2]); continue; }
                Line L(E, x, I.vx); auto o = L.position(I.s); double d = 0; for (int q = 0; q < 3; ++q) d += sq(o.X[q] - y[q]); d = std::sqrt(d) / a[2]; if (!(d < 9)) d = 9;
                cl.push_back(d); worst = std::max(worst, d); const double z = std::fabs(I.s - J.s) / a[2]; ws = std::max(ws, z); asym += !(z < 1e-13);
                if (d > 1e-9) { ++miss; if (shown++ < 3) std::printf("   miss %.2g: I %.17g %.17g %.17g  %.17g %.17g %.17g  %.17g %.17g %.17g  s %.17g back %.17g dc %.3g\n", d, a[0], a[1], a[2], x[0], x[1], x[2], y[0], y[1], y[2], I.s, J.s, I.dc); }
            }
            std::sort(cl.begin(), cl.end());
            std::printf("axes %.4g %.4g %.4g %s pairs %ld: no answer %ld, miss above 1e-9: %ld, median miss %.1e, largest %.2e; lengths there and back differ by %.1e (%ld above 1e-13); evaluations up to %d\n", a[0], a[1], a[2], scaled ? "scaled" : "rays  ", n, none, miss, cl[cl.size() / 2], worst, ws, asym, mx);
        }
    }
}
