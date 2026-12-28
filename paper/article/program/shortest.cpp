// Is the geodesic found from the equation S'(c)=0 really the shortest?  A fan of 4000 geodesics is issued from x and the distance to y is
// followed along each of them up to the length S-delta, delta=0.03S.  If a shorter geodesic existed, some of them would come to y much closer
// than delta.  Kinds of pairs: random; middle: lambda1(x)+lambda_*=2 D2 and different signs of X2, so that the first trial value of c is D2.
// usage: shortest seed pairs
#include "jacobi.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace jacobi;
struct State { double y[6]; };
static State rhs(const Ellipsoid& E, const State& s) {
    double a = 0, b = 0; State r;
    for (int i = 0; i < 3; ++i) { a += sq(s.y[i + 3]) / E.D[i]; b += sq(s.y[i] / E.D[i]); r.y[i] = s.y[i + 3]; }
    for (int i = 0; i < 3; ++i) r.y[i + 3] = -a / b * s.y[i] / E.D[i];
    return r;
}
static State add(const State& s, const State& d, double h) { State r; for (int i = 0; i < 6; ++i) r.y[i] = s.y[i] + h * d.y[i]; return r; }
int main(int argc, char** argv) {
    const int seed = std::atoi(argv[1]), pairs = std::atoi(argv[2]), N = 4000;
    const double ax[7][3] = {{1, 2, 3}, {1, 1.5, 2}, {std::sqrt(.5), 1, std::sqrt(2.)}, {1, 1.4, 4}, {std::sqrt(2.), std::sqrt(3.), std::sqrt(7.)}, {1, 3.8, 4}, {1, 1.01, 2}};
    std::mt19937_64 g(seed); std::normal_distribution<double> G0; std::uniform_real_distribution<double> U(0, 1);
    for (int kind = 0; kind < 2; ++kind) {
        double low = 9; int bad = 0, none = 0;
        for (int p = 0; p < pairs; ++p) {
            const double* a = ax[p % 7]; const Ellipsoid E(a[0], a[1], a[2]); Vec x, y;
            auto fix = [&](Vec& q) { double s = 0; for (int i = 0; i < 3; ++i) s += sq(q[i] / a[i]); for (int i = 0; i < 3; ++i) q[i] /= std::sqrt(s); };
            auto cart = [&](double l1, double l2, int s2) {
                Vec q; for (int i = 0; i < 3; ++i) q[i] = (g() % 2 ? 1 : -1) * std::sqrt(std::fabs(E.D[i] * (l1 - E.D[i]) * (l2 - E.D[i]) / ((E.D[(i + 1) % 3] - E.D[i]) * (E.D[(i + 2) % 3] - E.D[i]))));
                q[1] = s2 * std::fabs(q[1]); return q;
            };
            if (kind == 0) { for (int i = 0; i < 3; ++i) { x[i] = a[i] * G0(g); y[i] = a[i] * G0(g); } fix(x); fix(y); }
            else {
                const double t = std::min(E.al, E.be) * U(g), l1 = E.D[1] - t, l2 = E.D[1] + t; const int s = g() % 2 ? 1 : -1;
                x = cart(l1, p % 2 ? l2 : l2 + (E.D[2] - l2) * U(g), s); y = cart(p % 4 < 2 ? l1 : E.D[0] + (l1 - E.D[0]) * U(g), l2, -s);
            }
            const Inverse I(E, x, y); if (!I.ok) { ++none; continue; }
            Vec n, e1, e2; double q = 0; for (int i = 0; i < 3; ++i) { n[i] = x[i] / E.D[i]; q += n[i] * n[i]; } for (int i = 0; i < 3; ++i) n[i] /= std::sqrt(q);
            auto cross = [](const Vec& u, const Vec& v) { return Vec{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; };
            e1 = cross(n, std::fabs(n[2]) < .9 ? Vec{0, 0, 1} : Vec{1, 0, 0}); q = std::sqrt(dot(e1, e1)); for (int i = 0; i < 3; ++i) e1[i] /= q; e2 = cross(n, e1);
            const double delta = .03 * I.s, L = I.s - delta; const int steps = (int)std::ceil(L / .02); const double h = L / steps; double best = 1e9;
            for (int k = 0; k < N; ++k) {
                const double al = 2 * pi * k / N; State s;
                for (int i = 0; i < 3; ++i) { s.y[i] = x[i]; s.y[i + 3] = std::cos(al) * e1[i] + std::sin(al) * e2[i]; }
                for (int j = 0; j < steps; ++j) {            // the classical Runge-Kutta method is sufficient here
                    const State k1 = rhs(E, s), k2 = rhs(E, add(s, k1, h / 2)), k3 = rhs(E, add(s, k2, h / 2)), k4 = rhs(E, add(s, k3, h));
                    for (int i = 0; i < 6; ++i) s.y[i] += h / 6 * (k1.y[i] + 2 * k2.y[i] + 2 * k3.y[i] + k4.y[i]);
                    best = std::min(best, sq(s.y[0] - y[0]) + sq(s.y[1] - y[1]) + sq(s.y[2] - y[2]));
                }
            }
            const double r = std::sqrt(best) / delta; low = std::min(low, r); bad += r < .8;
        }
        std::printf("%s seed %d pairs %d no answer %d shorter geodesics found %d smallest distance / delta %.3f\n", kind ? "middle" : "random", seed, pairs, none, bad, low);
    }
}
