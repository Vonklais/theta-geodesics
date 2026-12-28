// timing: reads lines "a1 a2 a3 x1 x2 x3 v1 v2 v3 y1 y2 y3"; prints medians over lines (microseconds)
#include "jacobi.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
using namespace jacobi;
using clk = std::chrono::steady_clock;
static double med(std::vector<double> v) { std::sort(v.begin(), v.end()); size_t n = v.size(); return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]); }
int main(int argc, char** argv) {
    const int force = argc > 1 ? std::atoi(argv[1]) : 0;
    struct R { double a[3]; Vec x, v, y; }; std::vector<R> r; double z[12];
    for (;;) { int i = 0; for (; i < 12; ++i) if (std::scanf("%lf", z + i) != 1) break; if (i < 12) break; r.push_back({{z[0], z[1], z[2]}, {z[3], z[4], z[5]}, {z[6], z[7], z[8]}, {z[9], z[10], z[11]}}); }
    std::vector<double> ts, tp, tm, ti; double sink = 0;
    for (auto& q : r) {
        Ellipsoid E(q.a[0], q.a[1], q.a[2]);
        std::vector<double> a, b, c, d;
        for (int rep = 0; rep < 7; ++rep) {
            auto t0 = clk::now(); const int n = 200;
            for (int i = 0; i < n; ++i) { Line L(E, q.x, q.v, force); sink += L.a; }
            auto t1 = clk::now();
            Line L(E, q.x, q.v, force, true);
            auto t2 = clk::now();
            const int np = 1000; for (int i = 0; i < np; ++i) { auto o = L.position((0.01 + 0.0317 * i) * q.a[2]); sink += o.X[0]; }
            auto t3 = clk::now();
            for (int i = 0; i < np; ++i) { auto o = L.position((0.01 + 0.0317 * i) * q.a[2], true); sink += o.m; }
            auto t4 = clk::now();
            for (int i = 0; i < n; ++i) { Inverse I(E, q.x, q.y); sink += I.s; }
            auto t5 = clk::now();
            auto us = [](clk::time_point p, clk::time_point q) { return std::chrono::duration<double, std::micro>(q - p).count(); };
            a.push_back(us(t0, t1) / n); b.push_back(us(t2, t3) / np); c.push_back(us(t3, t4) / np); d.push_back(us(t4, t5) / n);
        }
        ts.push_back(med(a)); tp.push_back(med(b)); tm.push_back(med(c)); ti.push_back(med(d));
    }
    std::printf("lines %zu  setup %.3f  point %.3f  point with m %.3f  inverse %.3f us   (%g)\n", r.size(), med(ts), med(tp), med(tm), med(ti), sink);
}
