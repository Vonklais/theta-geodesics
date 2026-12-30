// Copyright (c) 2026 Vyacheslav Ionkin, Viktor Chertopolokhov.  MIT License, see the file LICENSE.
//
// Geodesics on a triaxial ellipsoid, double precision.
//   Line     direct problem: point, velocity and reduced length for a given arc length (theta functions)
//   Inverse  shortest geodesic between two given points
// Notation follows the article.  D_i are the squares of the semi-axes, D1<D2<D3; lambda_1, lambda_2 are the
// elliptic coordinates, D1<=lambda_1<=D2<=lambda_2<=D3; c is the caustic parameter.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace jacobi {

constexpr double pi = 3.141592653589793238462643;
constexpr int NG = 16;                                  // Gauss-Legendre nodes per subinterval

struct Rule {                                           // nodes and weights on [0,1], rounded from 60 digits
    double x[NG] = {0.0052995325041750333, 0.02771248846338371, 0.067184398806084122, 0.12229779582249849,
                                0.19106187779867811, 0.27099161117138632, 0.35919822461037054, 0.45249374508118129,
                                0.54750625491881877, 0.64080177538962946, 0.72900838882861374, 0.80893812220132189,
                                0.87770220417750155, 0.93281560119391582, 0.9722875115366163, 0.99470046749582497};
    double w[NG] = {0.013576229705877048, 0.031126761969323947, 0.047579255841246393, 0.062314485627766938,
                                0.074797994408288368, 0.084578259697501268, 0.091301707522461792, 0.094725305227534251,
                                0.094725305227534251, 0.091301707522461792, 0.084578259697501268, 0.074797994408288368,
                                0.062314485627766938, 0.047579255841246393, 0.031126761969323947, 0.013576229705877048};
};
inline const Rule G;

struct Vec {
    double x[3];
    double& operator[](int i) { return x[i]; }
    double operator[](int i) const { return x[i]; }
};
inline double dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline int sg(double t) { return t >= 0 ? 1 : -1; }
inline double sq(double t) { return t * t; }
struct Acc {                                            // compensated sum of terms
    double s = 0, e = 0;
    void operator+=(double t) { const double n = s + t, z = n - s; e += (s - (n - z)) + (t - z); s = n; }
    operator double() const { return s + e; }
};

struct Ellipsoid {
    double a[3], D[3], al, be;                          // al = D2-D1, be = D3-D2
    Ellipsoid(double a1, double a2, double a3)
        : a{a1, a2, a3}, D{a1 * a1, a2 * a2, a3 * a3}, al((a2 - a1) * (a2 + a1)), be((a3 - a2) * (a3 + a2)) {
        // an ellipsoid of revolution is taken as the limit: the solution depends on al, be continuously
        // (for a sphere the ratio of al and be is arbitrary; 0.7 keeps the "umbilics" away from points with simple coordinates)
        if (al == 0) al = (be == 0 ? 0.7e-40 : 1e-40) * D[1];
        if (be == 0) be = 1e-40 * D[1];
    }
};

struct Coord {                                          // elliptic coordinates through small differences
    double l1, d1, d2, u2;                              // lambda1-D1, D2-lambda1, lambda2-D2, D3-lambda2
    double lam1, lam2;
    Coord() = default;
    Coord(const Ellipsoid& E, const Vec& x) {
        double b[3], s = 0;
        for (int i = 0; i < 3; ++i) s += b[i] = sq(x[i] / E.a[i]);
        for (double& t : b) t /= s;
        const double al = E.al, be = E.be, q = be * (b[0] + b[1]) - al * (b[1] + b[2]), r = al * be * b[1];
        const double h = std::sqrt(q * q + 4 * r);
        if (q >= 0) { d2 = 0.5 * (q + h); d1 = d2 > 0 ? r / d2 : 0; }
        else        { d1 = 0.5 * (h - q); d2 = r / d1; }
        l1 = al * (al + be) * b[0] / (al + d2);
        u2 = be * (al + be) * b[2] / (be + d1);
        lam1 = d1 < l1 ? E.D[1] - d1 : E.D[0] + l1;
        lam2 = d2 < u2 ? E.D[1] + d2 : E.D[2] - u2;
    }
};

// Quadrature on [ta,tb]: the part next to zero is halved until it is shorter than `scale`.  width: tb-ta, if it is known more
// accurately than from the difference
template <class F> inline void quad(double ta, double tb, double scale, F f, double width = -1) {
    const double stop = std::max(scale, 2 * ta);
    if (width >= 0 && tb <= stop) { for (int k = 0; k < NG; ++k) f(ta + width * G.x[k], width * G.w[k]); return; }
    if (!(tb > ta)) return;
    for (double hi = tb;;) {
        const double lo = hi > stop ? 0.5 * hi : ta, h = hi - lo;
        for (int k = 0; k < NG; ++k) f(lo + h * G.x[k], h * G.w[k]);
        if (lo == ta) return;
        hi = lo;
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Theta series T_i, i=0..4, in one of the two forms:
//   direct  sum over n in Z^2+alpha of exp(-pi n.Yn) cos(2 pi n.(p+beta))
//   dual    the same function after Poisson summation, common factor omitted
struct Theta {
    bool dual = false;
    double Y[3], Yi[3];                                 // 11, 12, 22
    struct Item { double w; int k1, k2; };              // k = 2n
    std::vector<Item> it[5];
    int K1 = 0, K2 = 0;
    double ch[5][4];

    static double small(const double* M) {              // smaller eigenvalue
        return 2 * (M[0] * M[2] - M[1] * M[1]) / (M[0] + M[2] + std::sqrt(sq(M[0] - M[2]) + 4 * M[1] * M[1]));
    }
    void build(bool fam1, int force) {
        static const double t1[5][4] = {{0, 0, 0, .5}, {0, .5, .5, 0}, {.5, 0, .5, .5}, {.5, 0, 0, .5}, {0, .5, .5, .5}};
        static const double t2[5][4] = {{0, 0, 0, .5}, {0, .5, .5, 0}, {0, .5, .5, .5}, {.5, 0, 0, .5}, {.5, 0, .5, .5}};
        for (int i = 0; i < 5; ++i) for (int j = 0; j < 4; ++j) ch[i][j] = fam1 ? t1[i][j] : t2[i][j];
        dual = force ? force == 2 : small(Yi) > 5 * small(Y);         // the direct form is a little more accurate
        const double* M = dual ? Yi : Y;
        // terms below 2^-79 of the largest one are dropped; in the dual form the largest term is at a distance
        // up to rmax from the origin of the index lattice
        const double r11 = M[0] + 2 * M[1] + M[2];
        const double rmax = !dual ? 0 : 0.25 * (M[1] > 0 ? r11 : r11 + 2 * std::fabs(M[1] + M[2]) + M[2]);
        const double cut0 = sq(std::sqrt(55 / pi) + std::sqrt(rmax)), det = M[0] * M[2] - M[1] * M[1];
        const double cut1 = cut0 + 0.25 * std::max(M[0] + M[2], M[0] + M[2] + 2 * M[1]);        // the largest term may be small
        const int m1 = (int)std::ceil(std::sqrt(cut1 * M[2] / det)) + 1, m2 = (int)std::ceil(std::sqrt(cut1 * M[0] / det)) + 1;
        auto form = [&](int k1, int k2) { return 0.25 * (M[0] * k1 * k1 + 2 * M[1] * k1 * k2 + M[2] * k2 * k2); };
        K1 = 2 * m1 + 1; K2 = dual ? 0 : 2 * m2 + 1;
        for (int i = 0; i < 5; ++i) {
            const double* c = ch[i];
            const int o1 = (int)(2 * c[dual ? 2 : 0]), o2 = (int)(2 * c[dual ? 3 : 1]);
            std::vector<Item>& v = it[i];
            v.clear();
            double least = 1e300;
            for (int p = -1; p <= 1; ++p) for (int q = -1; q <= 1; ++q) least = std::min(least, form(2 * p + o1, 2 * q + o2));
            const double cut = cut0 + least;
            for (int p = -m1; p <= m1; ++p) for (int q = -m2; q <= m2; ++q) {
                const int k1 = 2 * p + o1, k2 = 2 * q + o2;
                if (!dual && (k1 < 0 || (k1 == 0 && k2 < 0))) continue;          // n and -n are taken together
                const double n1 = 0.5 * k1, n2 = 0.5 * k2, e = form(k1, k2);
                if (e > cut) continue;
                double w = std::exp(-pi * e);
                if (dual) { if ((int)std::lround(2 * c[0] * (n1 + c[2]) + 2 * c[1] * (n2 + c[3])) & 1) w = -w; }
                else if (k1 || k2) w *= 2;
                if (dual) K2 = std::max(K2, std::abs(k2 - k1));
                v.push_back({w, k1, k2});
            }
            std::sort(v.begin(), v.end(), [](const Item& a, const Item& b) { return std::fabs(a.w) < std::fabs(b.w); });
        }
    }
    struct Point {                                      // tables of exponentials for one phase
        double r[2]; int m[2];                          // p = m/2 + r (direct), p = m + r (dual)
        std::vector<double> c1, s1, c2, s2;
        double z[2];
    };
    // the phase is h/2+p with an integer h and |p|<=1/4
    void tables(const int* h, const double* p, Point& P) const {
        P.c1.resize(K1 + 1); P.c2.resize(K2 + 1); P.s1.resize(K1 + 1); P.s2.resize(K2 + 1);
        if (dual) {
            const double q[2] = {0.5 * h[0] + p[0], 0.5 * h[1] + p[1]};
            P.m[0] = (int)std::nearbyint(q[0]);
            P.m[1] = Yi[1] > 0 ? (int)std::nearbyint(q[1]) : P.m[0] + (int)std::nearbyint(q[1] - q[0]);     // |r1-r2|<=1/2
            for (int i = 0; i < 2; ++i) P.r[i] = 0.5 * (h[i] - 2 * P.m[i]) + p[i];
            P.z[0] = Yi[0] * P.r[0] + Yi[1] * P.r[1]; P.z[1] = Yi[1] * P.r[0] + Yi[2] * P.r[1];
            const double e1 = std::exp(pi * (P.z[0] + P.z[1])), e2 = std::exp(pi * P.z[1]);   // k1(z1+z2)+(k2-k1)z2
            P.c1[0] = P.s1[0] = P.c2[0] = P.s2[0] = 1;                            // c: k>=0, s: k<=0
            for (int k = 1; k <= K1; ++k) { P.c1[k] = P.c1[k - 1] * e1; P.s1[k] = P.s1[k - 1] / e1; }
            for (int k = 1; k <= K2; ++k) { P.c2[k] = P.c2[k - 1] * e2; P.s2[k] = P.s2[k - 1] / e2; }
        } else {
            P.m[0] = h[0]; P.m[1] = h[1];
            const double x1 = std::cos(pi * p[0]), y1 = std::sin(pi * p[0]), x2 = std::cos(pi * p[1]), y2 = std::sin(pi * p[1]);
            P.c1[0] = P.c2[0] = 1; P.s1[0] = P.s2[0] = 0;
            for (int k = 1; k <= K1; ++k) { P.c1[k] = P.c1[k - 1] * x1 - P.s1[k - 1] * y1; P.s1[k] = P.s1[k - 1] * x1 + P.c1[k - 1] * y1; }
            for (int k = 1; k <= K2; ++k) { P.c2[k] = P.c2[k - 1] * x2 - P.s2[k - 1] * y2; P.s2[k] = P.s2[k - 1] * x2 + P.c2[k - 1] * y2; }
        }
    }
    // sums: value, along d, along f, along d and f (n>=2 and n>=4 terms requested); dual: d,f are Y^{-1}d, Y^{-1}f
    void sum(int i, const Point& P, const double* d, const double* f, int n, double* T) const {
        double t0 = 0, t1 = 0, t2 = 0, t3 = 0;
        const double* c = ch[i];
        if (dual) {
            for (const Item& q : it[i]) {
                const int j = q.k2 - q.k1;
                const double e = q.w * (q.k1 >= 0 ? P.c1[q.k1] : P.s1[-q.k1]) * (j >= 0 ? P.c2[j] : P.s2[-j]);
                t0 += e;
                if (n > 1) {
                    const double u = q.k1 * d[0] + q.k2 * d[1]; t1 += e * u;
                    if (n > 2) { const double v = q.k1 * f[0] + q.k2 * f[1]; t2 += e * v; t3 += e * u * v; }
                }
            }
            const int s = (int)(2 * c[0]) * P.m[0] + (int)(2 * c[1]) * P.m[1];
            if (s & 1) { t0 = -t0; t1 = -t1; t2 = -t2; t3 = -t3; }
            T[0] = t0; T[1] = pi * t1; T[2] = pi * t2; T[3] = pi * pi * t3;
        } else {
            const int b1 = (int)(2 * c[2]) + P.m[0], b2 = (int)(2 * c[3]) + P.m[1];
            for (const Item& q : it[i]) {
                const int k2 = std::abs(q.k2);
                const double sn2 = q.k2 < 0 ? -P.s2[k2] : P.s2[k2];
                double x = P.c1[q.k1] * P.c2[k2] - P.s1[q.k1] * sn2, y = P.s1[q.k1] * P.c2[k2] + P.c1[q.k1] * sn2;
                const int s = (q.k1 * b1 + q.k2 * b2) & 3;                       // multiplication by i^s
                if (s == 1) { const double z = x; x = -y; y = z; } else if (s == 2) { x = -x; y = -y; }
                else if (s == 3) { const double z = x; x = y; y = -z; }
                t0 += q.w * x;
                if (n > 1) {
                    const double u = q.k1 * d[0] + q.k2 * d[1]; t1 -= q.w * u * y;
                    if (n > 2) { const double v = q.k1 * f[0] + q.k2 * f[1]; t2 -= q.w * v * y; t3 -= q.w * u * v * x; }
                }
            }
            T[0] = t0; T[1] = pi * t1; T[2] = pi * t2; T[3] = pi * pi * t3;
        }
    }
};

// ---------------------------------------------------------------------------------------------------------------
class Line {
public:
    struct Out { Vec X, V; double m, rho; int it; bool ok; };

    Ellipsoid E;
    Vec x0, v0;
    double c, dc;                                       // caustic parameter and c-D2
    bool fam1, umb = false;                             // c<D2; the starting point is an umbilic
    Theta th;
    double U[2], V[2], Ud[2], Vd[2], W[2], Wd[2];       // directions; *d = Y^{-1}*;  W = U-cV
    double p0r[2]; int p0h[2];                          // p0 = p0h/2+p0r
    double om[2], a, P0, k[5], Pi, kap = 0;
    double F0, T00, T40 = 0, T4W0 = 0;

    // force: 0 choose the series automatically, 1 direct, 2 dual
    // Set reduced=true to prepare the additional constants for repeated queries of m.
    Line(const Ellipsoid& e, const Vec& x, const Vec& v, int force = 0, bool reduced = false)
        : E(e), x0(x), v0(v), prepared_m(reduced) {
        const double *D = E.D, al = E.al, be = E.be;
        Coord C(E, x);
        if (!(C.d1 + C.d2 > 1e-20 * std::min(al, be))) { // an umbilic point: take the next point of the geodesic
            const double h = 1e-20 * E.a[1], q = 2 * h * (x[0] * v[0] * al / D[0] - x[2] * v[2] * be / D[2]);      // -2h(x,v)
            const double r = al * be * sq(v[1] * h) / D[1], z = std::sqrt(q * q + 4 * r);
            if (q >= 0) { C.d2 = 0.5 * (q + z); C.d1 = C.d2 > 0 ? r / C.d2 : 0; } else { C.d1 = 0.5 * (z - q); C.d2 = r / C.d1; }
            C.l1 = al; C.u2 = be; C.lam1 = C.lam2 = D[1]; umb = true;
        }
        const double e0 = x[0] * v[0], e1 = x[1] * v[1], e2 = x[2] * v[2];
        const double w1 = -(e0 * C.d1 * (C.d1 + be) - e1 * C.l1 * (C.d1 + be) - e2 * C.l1 * C.d1);
        const double w2 = -(-e0 * C.d2 * C.u2 - e1 * (al + C.d2) * C.u2 + e2 * (al + C.d2) * C.d2);
        const double q1 = C.lam1 * C.l1 * C.d1 * (C.d1 + be), q2 = C.lam2 * (al + C.d2) * C.d2 * C.u2, sum = C.d1 + C.d2;
        // c-lambda1 and lambda2-c;  in a coordinate plane one of the curvature lines is normal to the plane
        double t1 = C.d1, t2 = C.d2;
        if (!umb) {
            t1 = C.l1 == 0 ? sum * sq(v[0]) : C.d1 == 0 ? sum * sq(v[1]) : w1 * w1 / q1;
            t2 = C.u2 == 0 ? sum * sq(v[2]) : C.d2 == 0 ? sum * sq(v[1]) : w2 * w2 / q2;
            const double f = sum / (t1 + t2);
            t1 *= f; t2 *= f;
        }
        dc = (C.d2 * t1 - C.d1 * t2) / sum;
        fam1 = dc < 0; c = D[1] + dc;
        double g[4] = {D[0], fam1 ? C.l1 + t1 : al, std::fabs(dc), fam1 ? be : C.u2 + t2};         // gaps between roots
        // principal ellipses are limits, too; the bound is far below the difference of the axes assumed for a body of revolution
        for (double& t : g) t = std::max(t, 1e-70 * D[1]);
        int s1 = sg(w1), s2 = sg(w2);
        if (umb) s1 = s2 = 1;                           // both coordinates move away from D2
        if (w1 == 0) s1 = C.l1 <= (fam1 ? t1 : C.d1) ? -1 : 1;
        if (w2 == 0) s2 = (fam1 ? C.d2 : t2) <= C.u2 ? 1 : -1;

        // complete integrals of (1, D2-lambda, lambda, lambda(lambda-D2)) over the four intervals
        Acc J1[4], J2[4], J3[4], J4[4], L1[4], L2[4];
        const Half h3l(g, 3, true, fam1), h3u(g, 3, false, fam1), h1l(g, 1, true, fam1), h1u(g, 1, false, fam1);
        h3l.add(1, J1, true); h3u.add(1, J1, true); h1l.add(1, J3, true); h1u.add(1, J3, true);
        Half(g, 2, true, fam1).add(1, J2, false); Half(g, 2, false, fam1).add(1, J2, false);
        Half(g, 0, true, fam1).add(1, J4, false); Half(g, 0, false, fam1).add(1, J4, false);
        // incomplete ones from the nearer end of the interval
        int n1, n2;
        double dn = C.l1, up = fam1 ? t1 : C.d1;
        if (up <= dn) { h1u.add(dn > 0 ? std::sqrt(up / dn) : 0, L1, false); n1 = 0; } else { h1l.add(std::sqrt(dn / up), L1, false); n1 = 1; }
        dn = fam1 ? C.d2 : t2; up = C.u2;
        if (up <= dn) { h3u.add(dn > 0 ? std::sqrt(up / dn) : 0, L2, false); n2 = 0; } else { h3l.add(std::sqrt(dn / up), L2, false); n2 = 1; }

        // period matrices in the basis (1, z+D2); J1[1]<0<J3[1], so nothing cancels in det
        const double A[4] = {2 * J1[0], -2 * J3[0], 2 * J1[1], -2 * J3[1]}, da = A[0] * A[3] - A[1] * A[2];
        const double Ai[4] = {A[3] / da, -A[1] / da, -A[2] / da, A[0] / da};
        const double B[4] = {2 * (J2[0] - J4[0]), -2 * J4[0], 2 * (J2[1] - J4[1]), -2 * J4[1]}, db = B[0] * B[3] - B[1] * B[2];
        th.Y[0] = Ai[0] * B[0] + Ai[1] * B[2]; th.Y[2] = Ai[2] * B[1] + Ai[3] * B[3];
        th.Y[1] = 0.5 * (Ai[0] * B[1] + Ai[1] * B[3] + Ai[2] * B[0] + Ai[3] * B[2]);
        th.Yi[0] = (B[3] * A[0] - B[1] * A[2]) / db; th.Yi[2] = (B[0] * A[3] - B[2] * A[1]) / db;
        th.Yi[1] = 0.5 * (B[3] * A[1] - B[1] * A[3] + B[0] * A[2] - B[2] * A[0]) / db;
        th.build(fam1, force);
        const double u[2] = {2 * Ai[0], 2 * Ai[2]}, ud[2] = {2 * B[3] / db, -2 * B[2] / db};         // U-D2 V
        V[0] = 2 * Ai[1]; V[1] = 2 * Ai[3]; Vd[0] = -2 * B[1] / db; Vd[1] = 2 * B[0] / db;
        for (int i = 0; i < 2; ++i) {
            U[i] = u[i] + D[1] * V[i]; Ud[i] = ud[i] + D[1] * Vd[i];
            W[i] = u[i] - dc * V[i]; Wd[i] = ud[i] - dc * Vd[i];
        }
        p0h[0] = s2 * n2 - s1; p0h[1] = -s1 * n1;
        const double R0 = s2 * (1 - 2 * n2) * L2[0] + s1 * (1 - 2 * n1) * L1[0], R1 = s2 * (1 - 2 * n2) * L2[1] + s1 * (1 - 2 * n1) * L1[1];
        p0r[0] = Ai[0] * R0 + Ai[1] * R1; p0r[1] = Ai[2] * R0 + Ai[3] * R1;
        const double r = J1[2] / J3[2], C1 = J3[3], C2 = J1[3];
        om[0] = -1 / (C2 - r * C1); om[1] = 1 / (C1 - C2 / r);
        a = D[1] * (C2 - r * C1) / (r * J3[1] - J1[1]);     // both terms of the denominator are positive
        P0 = C.lam1 * C.lam2;

        const double c1 = fam1 ? g[1] : al + g[2], c3 = fam1 ? be + g[2] : g[3];                       // |c-D1|, |D3-c|
        auto sx = [&](int i) { return x[i] != 0 ? sg(x[i]) : sg(v[i]); };
        auto r4 = [](double t) { return std::sqrt(std::sqrt(t)); };
        k[1] = sx(0) * E.a[0] * r4(D[0] * c1 / (al * (al + be)));
        k[2] = sx(1) * s1 * E.a[1] * r4(D[1] * g[2] / (al * be));
        k[3] = sx(2) * s1 * s2 * E.a[2] * r4(D[2] * c3 / ((al + be) * be));
        k[4] = r4(c * c1 * g[2] * c3);
        Pi = (fam1 ? -1 : 1) * c1 * g[2] * c3;

        double T[4], p[2]; Theta::Point P; int h[2];
        phase(0, 0, h, p); th.tables(h, p, P);
        th.sum(0, P, dir(V, Vd), nullptr, 2, T);
        T00 = T[0]; F0 = T[1] / T[0] + gauss(P, V);
        if (reduced) {
            th.sum(4, P, dir(W, Wd), nullptr, 2, T);
            T40 = T[0]; T4W0 = T[1] + gauss(P, W) * T[0];
            // kap does not depend on the point; take the one of five where |T4/T0| is largest
            double best = -1;
            for (int j = 0; j < 5; ++j) {
                double e_[4], q[2]; int hq[2];
                for (int i = 0; i < 2; ++i) {
                    q[i] = p[i] + U[i] * j * 0.37 / std::hypot(U[0], U[1]);
                    const double n = std::nearbyint(2 * q[i]); q[i] -= 0.5 * n; hq[i] = h[i] + (int)n;
                }
                th.tables(hq, q, P);
                th.sum(0, P, dir(U, Ud), dir(V, Vd), 4, e_);
                const double Pp = a + e_[3] / e_[0] - e_[1] * e_[2] / sq(e_[0]) + gg(U, Vd);
                th.sum(4, P, dir(U, Ud), dir(W, Wd), 4, T);
                const double ps = sq(k[4] * T[0] / e_[0]);
                if (ps > best) { best = ps; kap = Pi * Pp / ps - (T[3] / T[0] - T[1] * T[2] / sq(T[0]) + gg(U, Wd)); }
            }
        }
    }

    // ok tests the phase residual. The formula for m is for regular arcs.
    // Near c=D2, at umbilics and on spheroid meridians it can lose all
    // accuracy or return NaN. Use integrate_jacobi in jacobi_ode.hpp there.
    Out position(double s, bool reduced = false) const {
        Out o; o.ok = false; o.m = 0;
        if (s == 0) { o.X = x0; o.V = v0; o.rho = 0; o.it = 0; o.ok = true; return o; }
        // A one-off request must not use uninitialized reduced-length constants.
        // Keep the original line immutable and retain the series selected at setup.
        if (reduced && !prepared_m)
            return Line(E, x0, v0, th.dual ? 2 : 1, true).position(s, true);
        thread_local Theta::Point P;
        double p[2], T[4], u = 0, lo = 0, hi = 0, rho = 0, FU = 0; int h[2];
        bool hl = false, hh = false;
        double e1 = 1e300, e2 = 1e300;                  // the last two steps
        const double tol = 48 * 2.220446049250313e-16 * 0.5 * E.a[2];
        int it = 0;
        for (;; ++it) {
            phase(s, u, h, p); th.tables(h, p, P);
            th.sum(0, P, dir(U, Ud), dir(V, Vd), 4, T);
            FU = T[3] / T[0] - T[1] * T[2] / sq(T[0]) + gg(U, Vd);
            rho = u + (T[2] / T[0] + gauss(P, V) - F0);
            if (std::fabs(rho) <= tol || it > 100) break;
            if (rho < 0) { lo = u; hl = true; } else { hi = u; hh = true; }
            double nu = u - rho / (1 + FU / a);
            // inside the bracket Newton's method may run in a cycle, therefore the steps are required to decrease
            if (hl && hh && (!(nu > lo && nu < hi) || 2 * std::fabs(nu - u) > e2)) nu = 0.5 * (lo + hi);
            if (nu == u) break;
            e2 = e1; e1 = std::fabs(nu - u);
            u = nu;
        }
        const double T0 = T[0], TU = T[1], Pp = a + FU;
        Vec y, w;
        double q[4];
        for (int i = 1; i <= 3; ++i) {
            th.sum(i, P, dir(U, Ud), nullptr, 2, q);
            y[i - 1] = k[i] * q[0] / T0;
            w[i - 1] = k[i] * (q[1] - q[0] * TU / T0) / (T0 * Pp);
        }
        if (reduced) {
            th.sum(4, P, dir(W, Wd), nullptr, 2, q);
            const double t4w = q[1] + gauss(P, W) * q[0], eta = (s + u) / a;
            o.m = sq(k[4]) / Pi * (T40 * t4w - q[0] * T4W0 + kap * eta * T40 * q[0]) / (T00 * T0);
        }
        // shift along the tangent, then along the normal
        double f = 0, n2 = 0;
        for (int i = 0; i < 3; ++i) { f += w[i] * w[i] / E.D[i]; n2 += sq(y[i] / E.D[i]); }
        f = -f / n2;
        for (int i = 0; i < 3; ++i) { const double yi = y[i]; y[i] -= rho * w[i]; w[i] -= rho * f * yi / E.D[i]; }
        double e = -1, gg_ = 0, wg = 0;
        for (int i = 0; i < 3; ++i) { e += sq(y[i] / E.a[i]); gg_ += sq(y[i] / E.D[i]); }
        for (int i = 0; i < 3; ++i) y[i] -= y[i] / E.D[i] * e / (2 * gg_);
        for (int i = 0; i < 3; ++i) wg += w[i] * y[i] / E.D[i];
        for (int i = 0; i < 3; ++i) w[i] -= y[i] / E.D[i] * wg / gg_;
        const double nn = 1 - 0.5 * (dot(w, w) - 1);
        for (int i = 0; i < 3; ++i) w[i] *= nn;
        o.X = y; o.V = w; o.rho = rho; o.it = it; o.ok = std::fabs(rho) <= tol;
        return o;
    }

private:
    bool prepared_m;
    struct Half {                                       // half of the interval no. n, lambda=(l+b t^2)/(1+t^2)
        double l, b, li[3], bi[3], sl, sb, scale;       // sl=D2-l, sb=D2-b
        Half(const double* g, int n, bool lower, bool fam1) {
            double R[5] = {0, g[0], g[0] + g[1], g[0] + g[1] + g[2], g[0] + g[1] + g[2] + g[3]};
            auto dist = [&](int i, int j) { if (i > j) std::swap(i, j); double s = 0; for (; i < j; ++i) s += g[i]; return s; };
            const int il = lower ? n : n + 1, ib = lower ? n + 1 : n, i2 = fam1 ? 3 : 2;
            l = R[il]; b = R[ib]; scale = 1;
            for (int r = 0, q = 0; r < 5; ++r) if (r != il && r != ib) {
                li[q] = dist(il, r); bi[q] = dist(ib, r);
                if (li[q] < bi[q]) scale = std::min(scale, std::sqrt(li[q] / bi[q]));
                ++q;
            }
            sl = il < i2 ? dist(il, i2) : -dist(il, i2); sb = ib < i2 ? dist(ib, i2) : -dist(ib, i2);
        }
        void add(double tmax, Acc* r, bool more) const {
            quad(0, tmax, scale, [&](double t, double w) {
                const double t2 = t * t, q = 1 / (1 + t2);
                const double h = 2 * w * std::sqrt((1 + t2) / ((li[0] + bi[0] * t2) * (li[1] + bi[1] * t2) * (li[2] + bi[2] * t2)));
                const double s = (sl + sb * t2) * q;
                r[0] += h; r[1] += h * s;
                if (more) { const double lam = (l + b * t2) * q; r[2] += h * lam; r[3] += -h * lam * s; }
            });
        }
    };
    const double* dir(const double* d, const double* dd) const { return th.dual ? dd : d; }
    // derivative of the omitted factor exp(-pi r.Y^{-1}r) of the dual form
    double gauss(const Theta::Point& P, const double* d) const { return th.dual ? -2 * pi * (P.z[0] * d[0] + P.z[1] * d[1]) : 0; }
    double gg(const double* d, const double* fd) const { return th.dual ? -2 * pi * (d[0] * fd[0] + d[1] * fd[1]) : 0; }
    // p0+om*s+om*u as h/2+p, h modulo 4
    void phase(double s, double u, int* h, double* p) const {
        for (int i = 0; i < 2; ++i) {
            const double m = std::nearbyint(0.5 * om[i] * s), r = std::fma(om[i], s, -2 * m);
            const double n = std::nearbyint(2 * r);
            const double t = (r - 0.5 * n) + (p0r[i] + om[i] * u), q = std::nearbyint(2 * t);
            p[i] = t - 0.5 * q;
            h[i] = p0h[i] + (int)n + (int)q;
        }
    }
};

// ---------------------------------------------------------------------------------------------------------------
class Inverse {
public:
    double s, m, c, dc;                                 // length, reduced length, caustic parameter, c-D2
    Vec vx, vy;                                         // unit velocities at x and y on the way from x to y
    int evals = 0;
    bool swapped, turn1, turn2, ok = false;             // ok = false: no answer, s, m, vx, vy are NaN

    // reduced: one more evaluation, so that the reduced length m is as accurate as the length
    Inverse(const Ellipsoid& e, Vec x, Vec y, bool reduced = false) : E(e), full_m(reduced) {
        // a point of a coordinate plane is taken as a limit
        for (int i = 0; i < 3; ++i) { if (std::fabs(x[i]) < 1e-25 * E.a[i]) x[i] = 1e-25 * E.a[i]; if (std::fabs(y[i]) < 1e-25 * E.a[i]) y[i] = 1e-25 * E.a[i]; }
        X[0] = x; X[1] = y;
        C[0] = Coord(E, x); C[1] = Coord(E, y);
        // comparisons through the distance to the nearer end of the interval
        swapped = C[0].l1 < C[0].d1 ? C[0].l1 < C[1].l1 : C[0].d1 > C[1].d1;
        if (swapped) { std::swap(X[0], X[1]); std::swap(C[0], C[1]); }
        same1 = sg(X[0][0]) == sg(X[1][0]); same2 = sg(X[0][1]) == sg(X[1][1]); same3 = sg(X[0][2]) == sg(X[1][2]);
        near = (C[0].d2 < C[0].u2 ? C[0].d2 <= C[1].d2 : C[0].u2 >= C[1].u2) ? 0 : 1;
        len = C[0].d1 + C[near].d2;                                              // c changes between lambda1(x) and lambda_*
        dl1 = C[0].l1 < C[0].d1 ? C[0].l1 - C[1].l1 : C[1].d1 - C[0].d1;           // lambda1(x)-lambda1(y)>=0
        const Coord &N = C[near], &R = C[1 - near];
        dl2 = N.d2 < N.u2 ? R.d2 - N.d2 : N.u2 - R.u2;                           // distance between lambda2's
        if (dl1 < 0) dl1 = 0;
        if (dl2 < 0) dl2 = 0;
        solve();
    }

private:
    Ellipsoid E;
    Vec X[2];
    Coord C[2];
    bool same1, same2, same3, full_m;
    int near;
    double len, dl1, dl2, slope;                        // slope = dc/dchi
    double chi0, eps0;                                  // chi0+eps0 = pi/2
    double tx, ty1, t2n, t2f;                           // c-lambda1(x), c-lambda1(y), lambda2(near)-c, lambda2(far)-c
    static constexpr double inf = std::numeric_limits<double>::infinity();
    double least = 0;                                   // the halving of quad() stops here

    struct Sum { Acc f0, fc, f1; };                     // integrals of f0, df0/dc, f1
    // c = lambda1(x)+len*sin(chi)^2, -chi0<chi<pi-chi0.  chi is counted from the nearest of the points -chi0, 0, pi/2, pi-chi0
    // (b = -1, 0, 1, 2), so that the small ones of the distances c-lambda1(x), lambda_*-c, |c-D2| do not lose digits
    struct Angle {
        int b; double d;
        bool left() const { return b < 0 || (b == 0 && d < 0); }
        bool right() const { return b > 1 || (b == 1 && d > 0); }
    };
    double rel(Angle a, int base) const {               // the same angle counted from another point
        for (; a.b < base; ++a.b) a.d -= a.b == -1 ? chi0 : a.b == 0 ? 0.5 * pi : eps0;
        for (; a.b > base; --a.b) a.d += a.b == 0 ? chi0 : a.b == 1 ? 0.5 * pi : eps0;
        return a.d;
    }
    Angle make(int b, double d) const {
        if (b == -1 && d > 0.5 * chi0) { b = 0; d -= chi0; }
        if (b == 2 && d < -0.5 * eps0) { b = 1; d += eps0; }
        if (b == 0 && d > 0.25 * pi) { b = 1; d -= 0.5 * pi; }
        else if (b == 1 && d < -0.25 * pi) { b = 0; d += 0.5 * pi; }
        if (b == 0 && d < -0.5 * chi0) { b = -1; d += chi0; }
        if (b == 1 && d > 0.5 * eps0) { b = 2; d -= eps0; }
        return {b, d};
    }
    void place(Angle chi) {
        const double d1 = C[0].d1, d2 = C[near].d2;
        if (chi.b == 0)      { tx = len * sq(std::sin(chi.d)); t2n = len * sq(std::cos(chi.d)); dc = tx - d1; slope = len * std::sin(2 * chi.d); }
        else if (chi.b == 1) { tx = len * sq(std::cos(chi.d)); t2n = len * sq(std::sin(chi.d)); dc = d2 - t2n; slope = -len * std::sin(2 * chi.d); }
        else {                                          // sin(chi)^2-sin(chi0)^2 as a product
            auto sum = [&](double d) { return chi0 < eps0 ? std::sin(2 * chi0 - d) : std::sin(2 * eps0 + d); };
            dc = -len * sum(chi.d) * std::sin(chi.d); slope = -len * sum(2 * chi.d);
            tx = d1 + dc; t2n = d2 - dc;
        }
        ty1 = tx + dl1; t2f = t2n + dl2; c = E.D[1] + dc;
        turn1 = chi.left() == same2; turn2 = chi.right() == same2;
    }

    // One of the intervals: roots l (base) and b, the other two among D1,D2,D3,c
    struct Side { double l, b, li[2], bi[2], cl, cb, scale, sgn[2]; bool atc; };
    Side side[4];                                       // 0: lambda1 from D1, 1: from min(c,D2), 2: lambda2 from max(c,D2), 3: from D3

    void sides() {
        const double *D = E.D, al = E.al, be = E.be, ad = std::fabs(dc);
        const bool f1 = dc < 0;
        const double c1 = f1 ? (C[0].l1 + tx) : al + ad, c3 = f1 ? be + ad : (C[near].u2 + t2n);       // c-D1, D3-c
        auto set = [&](Side& S, double l, double b, double l0, double b0, double s0, double l1, double b1, double s1, double c_l, double c_b, bool atc) {
            S.l = l; S.b = b; S.li[0] = l0; S.bi[0] = b0; S.li[1] = l1; S.bi[1] = b1; S.cl = c_l; S.cb = c_b; S.atc = atc;
            S.sgn[0] = s0; S.sgn[1] = s1;
            S.scale = std::sqrt(std::min({1.0, l / b, l0 / b0, l1 / b1}));
        };
        const double top = f1 ? c : D[1], bot = f1 ? D[1] : c;
        // lambda1 in [D1,top]; the other roots are bot and D3
        const double w1 = f1 ? c1 : al, w2 = f1 ? be : c3;
        set(side[0], D[0], top, w1 + ad, ad, 0, al + be, f1 ? be + ad : be, 0, c1, f1 ? 0 : ad, false);
        set(side[1], top, D[0], ad, w1 + ad, f1 ? -1 : 0, f1 ? be + ad : be, al + be, f1 ? -1 : 0, f1 ? 0 : ad, c1, f1);
        // lambda2 in [bot,D3]; the other roots are top and D1
        set(side[2], bot, D[2], ad, w2 + ad, f1 ? 0 : 1, f1 ? al : al + ad, al + be, f1 ? 0 : 1, f1 ? ad : 0, c3, !f1);
        set(side[3], D[2], bot, w2 + ad, ad, 0, al + be, f1 ? al : al + ad, 0, c3, f1 ? ad : 0, false);
    }

    // integral between two points of the same interval given by their distances (lo,up) to its ends;  dl: the distance between the points,
    // if it is known independently (it may be much smaller than the distances to the ends, then point 1 must be the lower one)
    void piece(int which, double lo1, double up1, double lo2, double up2, double mult, Sum& R, double dl = -1) const {
        const Side &A = side[2 * which], &B = side[2 * which + 1];
        if (dl >= 0 && dl < 0.1 * (lo1 + up1)) {
            if (lo1 < up1) half(A, which, lo1, up1, lo2, up2, mult, R, dl); else half(B, which, up2, lo2, up1, lo1, mult, R, dl);
            return;
        }
        // point 1 is the lower one; the order is decided by the distances to the nearer end
        if (lo1 + lo2 < up1 + up2 ? lo1 > lo2 : up1 < up2) { std::swap(lo1, lo2); std::swap(up1, up2); }
        if (lo1 < up1) half(A, which, lo1, up1, lo2 < up2 ? lo2 : 1, lo2 < up2 ? up2 : 1, mult, R);
        if (lo2 >= up2) half(B, which, up2, lo2, lo1 < up1 ? 1 : up1, lo1 < up1 ? 1 : lo1, mult, R);
    }
    void half(const Side& S, int which, double n1, double f1_, double n2, double f2_, double mult, Sum& R, double dl = -1) const {
        const double ta = std::sqrt(n1 / f1_), tb = std::sqrt(n2 / f2_), width = dl >= 0 ? (n1 + f1_) / f1_ * (dl / f2_) / (ta + tb) : tb - ta;
        if (!(width > 0)) return;
        Acc s0, sc, s1;
        const double lamsgn = which == 0 ? -0.5 : 0.5;
        const bool moving = S.atc && !(ta > 0 && tb <= 2 * ta);                    // t is counted from c and depends on c
        quad(ta, tb, std::max(S.scale, least), [&](double t, double w) {
            const double t2 = t * t, q = 1 / (1 + t2), L = S.l + S.b * t2;
            const double q0 = S.li[0] + S.bi[0] * t2, q1 = S.li[1] + S.bi[1] * t2;
            const double g = 2 * w * std::sqrt(L * q / (q0 * q1)), dcl = (S.cl + S.cb * t2) * q;
            s0 += g; s1 += g * dcl;
            sc += moving ? 0.5 * g * (1 / L - S.sgn[0] / q0 - S.sgn[1] / q1) : lamsgn * g / dcl;
        }, width);
        if (moving) {                                   // the change of the limits
            auto edge = [&](double t) {
                const double t2 = t * t, L = S.l + S.b * t2;
                const double g = 2 * std::sqrt(L / ((1 + t2) * (S.li[0] + S.bi[0] * t2) * (S.li[1] + S.bi[1] * t2)));
                return g * (1 + t2) / (2 * t * (which == 0 ? -S.cb : S.cb));       // 1/(b-p)=(1+t^2)/(b-c)
            };
            sc += -edge(tb);
            if (ta > 0) sc += edge(ta);
        }
        R.f0 += mult * s0; R.fc += mult * sc; R.f1 += mult * s1;
    }
    // One half of a complete oscillation: adds the integrals of 2|lambda-c|/(sqrt(lambda)+sqrt(c)) and of
    // 2|lambda-c|/(sqrt(lambda)+sqrt(c))^2 with respect to dmu
    void whole(const Side& S, Acc& b0, Acc& b1) const {
        const double rc = std::sqrt(c);
        quad(0, 1, std::max(S.scale, 1e-17), [&](double t, double w) {
            const double t2 = t * t, q = 1 / (1 + t2);
            const double q0 = S.li[0] + S.bi[0] * t2, q1 = S.li[1] + S.bi[1] * t2;
            const double z = 1 / (std::sqrt((S.l + S.b * t2) * q) + rc), r = 2 * w * (S.cl + S.cb * t2) * q / std::sqrt(q0 * q1) * z;
            b0 += r; b1 += r * z;
        });
    }

    // Paths of lambda1 and lambda2.  turn: first to the end of the interval next to D2 and back; same: then directly to the final value,
    // otherwise through D1 (D3), where X1 (X3) changes its sign.  What completes a path to a whole oscillation is again such a path,
    // with both flags inverted
    void path1(bool turn, bool same, Sum& Z) const {
        const double full = 1e300, ux = dc < 0 ? tx : C[0].d1, uy = dc < 0 ? ty1 : C[1].d1;           // distances to min(c,D2)
        if (turn) piece(0, C[0].l1, ux, full, 0, 2, Z);
        if (same) piece(0, C[1].l1, uy, C[0].l1, ux, 1, Z, dl1);
        else { piece(0, 0, full, C[0].l1, ux, 1, Z); piece(0, 0, full, C[1].l1, uy, 1, Z); }
    }
    void path2(bool turn, bool same, Sum& Z) const {
        const Coord &N = C[near], &R = C[1 - near];
        const double full = 1e300, bn = dc < 0 ? N.d2 : t2n, bf = dc < 0 ? R.d2 : t2f;                // distances to max(c,D2)
        if (!turn) {
            if (same) piece(1, bn, N.u2, bf, R.u2, 1, Z, dl2);
            else { piece(1, bn, N.u2, full, 0, 1, Z); piece(1, bf, R.u2, full, 0, 1, Z); }
        } else {
            piece(1, 0, full, bn, N.u2, 1, Z);
            if (same) piece(1, 0, full, bf, R.u2, 1, Z);
            else { piece(1, 0, full, full, 0, 1, Z); piece(1, bf, R.u2, full, 0, 1, Z); }
        }
    }
    // 2 sqrt(c) times the integral of dmu over a complete oscillation (the same for both coordinates), by the arithmetic-geometric mean
    double oscillation() const {
        const double ad = std::fabs(dc), p = E.be + (dc < 0 ? ad : 0), q = E.al + (dc < 0 ? 0 : ad);
        double x = 1, y = std::sqrt(ad / p * ((E.al + E.be) / q));
        while (x - y > 1e-3 * x) { const double z = 0.5 * (x + y); y = std::sqrt(x * y); x = z; }
        return 2 * std::sqrt(c) * pi / (x * std::sqrt(p) * std::sqrt(q));
    }

    // S'(c) and S''(c), both multiplied by 4, and the length S(c); last: S'' is needed as accurately as possible
    void eval(Angle chi, double& Phi, double& Phic, double& S, bool last = false) {
        ++evals;
        place(chi);
        if (turn1 != turn2 && dc == 0) { Phi = turn1 ? inf : -inf; Phic = 0; S = 0; return; }        // an end of the interval
        sides();
        // S' is the difference of the integrals over the paths.  If they are large and almost equal, as near c=D2 when both paths turn
        // or on a body of revolution, both paths are completed to whole oscillations, and the difference of the two complete integrals
        // is taken from a formula without cancellation
        const bool close = turn1 && turn2 && std::fabs(dc) <= 0.1 * std::min(C[0].d1, C[near].d2);
        Sum A, B;
        least = close ? 1e-17 : 0;                                               // then only the length is taken from the paths
        path1(turn1, same1, A); path2(turn2, same3, B);
        least = 0;
        S = 0.5 * (A.f1 + B.f1); Phi = A.f0 - B.f0; Phic = A.fc - B.fc;
        const double rc = std::sqrt(c), unit = pi / rc, sum = A.f0 + B.f0;       // unit: the order of the difference of complete integrals
        const bool large = close || (sum > 4 * unit && sum > 4 * (unit + 2 * oscillation() - sum));
        // All terms of S'' have the same sign in the first representation, if no path passes through lambda_j=c, and in the second otherwise
        const bool through = dc < 0 ? turn1 : turn2;
        if (!large && !(last && through)) return;
        Sum P, Q;
        path1(!turn1, !same1, P); path2(!turn2, !same3, Q);
        Acc b0, b1;
        for (const Side& z : side) whole(z, b0, b1);
        Phi = (Q.f0 - P.f0) - 2 * b0;
        if (through) Phic = (Q.fc - P.fc) + b1 / (2 * rc);
    }

    void solve() {
        chi0 = std::asin(std::sqrt(std::min(1.0, C[0].d1 / len))); eps0 = std::asin(std::sqrt(std::min(1.0, C[near].d2 / len)));
        Angle lo{-1, 0}, hi{2, 0}, chi = make(0, 0.25 * pi);
        double Phi, Phic, S, last = 0, e1 = 4, e2 = 4;                             // e1, e2: the last two steps
        const int sn = same2 ? -1 : 1;
        for (int it = 0; it < 200; ++it) {
            eval(chi, Phi, Phic, S);
            const double f = sn * Phi, d = sn * Phic * slope;
            if (std::isnan(f)) break;                   // the sign is unknown, the bracket must not be changed
            if (f > 0) hi = chi; else lo = chi;
            const bool newton = d > 0 && std::isfinite(d) && std::isfinite(f), end = chi.b == -1 || chi.b == 2;
            const double L = rel(lo, chi.b), H = rel(hi, chi.b), dist = std::fabs(chi.d), st = newton ? f / d : 0;
            // near the ends S' depends on the logarithm of the distance to the end
            const double x = end && newton ? chi.d * std::exp(std::max(-7.0, std::min(7.0, -st / chi.d))) : chi.d - st, step = std::fabs(x - chi.d);
            const double tiny = 1e-16 * std::min(1.0, 4 * dist);
            // after this Newton step the error is about step^3/last^2; S is corrected to the third order in the step
            if (newton && (step <= tiny || (last > 0 && x >= L && x <= H && step < std::min(1e-5, 1e-3 * dist) && step * sq(step / last) < tiny))) {
                s = S - Phi * st * slope / 8; ok = true;
                return finish(make(chi.b, x), Phic);
            }
            if (std::isfinite(f) && H - L <= 4 * tiny + 1e-150) { s = S; ok = true; return finish(chi, Phic); }
            if (newton && x > L && x < H && 2 * step < e2) { last = step; e2 = e1; e1 = last; chi = make(chi.b, x); continue; }
            last = 0;                                   // the bracket is divided at one of the four points or in the geometric mean
            double y = 0.5 * (L + H);
            if (L < 0 && H > 0) y = 0;
            else if (L == 0) y = H * std::min(0.1, H);      // the root may be very close to one of these points
            else if (H == 0) y = L * std::min(0.1, -L);
            else if (L > 0 && H > 4 * L) y = std::sqrt(L) * std::sqrt(H);
            else if (H < 0 && L < 4 * H) y = -std::sqrt(-L) * std::sqrt(-H);
            e2 = e1; e1 = std::fabs(y - chi.d);
            chi = make(chi.b, y);
        }
        ok = false; s = m = std::numeric_limits<double>::quiet_NaN(); vx = vy = {s, s, s};
    }

    void finish(Angle chi, double Phic) {
        if (full_m) { double f, l; eval(chi, f, Phic, l, true); } else place(chi);
        const double t2x = near == 0 ? t2n : t2f, t2y = near == 0 ? t2f : t2n;
        m = std::sqrt(tx * t2x) * std::sqrt(ty1 * t2y) * std::fabs(Phic);
        // signs of the derivatives of lambda1, lambda2 at both ends
        const int a1 = turn1 ? 1 : -1, b1 = same1 ? -1 : 1;
        int a2, b2;
        if (!turn2) { if (same3) a2 = b2 = near == 0 ? 1 : -1; else { a2 = 1; b2 = -1; } }
        else { if (same3) { a2 = -1; b2 = 1; } else if (near == 0) a2 = b2 = -1; else a2 = b2 = 1; }
        Vec v[2] = {velocity(0, tx, t2x, a1, a2), velocity(1, ty1, t2y, b1, b2)};
        if (swapped) { for (int i = 0; i < 3; ++i) { vx[i] = -v[1][i]; vy[i] = -v[0][i]; } } else { vx = v[0]; vy = v[1]; }
    }

    // a1 e1 + a2 e2, where e_j is the unit vector of increasing lambda_j
    Vec velocity(int n, double t1, double t2, int s1, int s2) const {
        const Coord& K = C[n];
        const Vec& p = X[n];
        const double al = E.al, be = E.be, g = K.d1 + K.d2;
        const double q1 = s1 * std::sqrt(t1 / g), q2 = s2 * std::sqrt(t2 / g);
        const double e[3][2] = {{(al + K.d2) * K.d1 * (K.d1 + be) / (al * (al + be)), K.l1 * K.d2 * K.u2 / (al * (al + be))},
                                {K.d2 * K.l1 * (K.d1 + be) / (al * be), K.d1 * (al + K.d2) * K.u2 / (al * be)},
                                {K.u2 * K.l1 * K.d1 / (be * (al + be)), (K.d1 + be) * (al + K.d2) * K.d2 / (be * (al + be))}};
        const int z[3][2] = {{1, 1}, {-1, 1}, {-1, -1}};
        Vec v;
        for (int i = 0; i < 3; ++i)
            v[i] = sg(p[i]) * E.a[i] * (q1 * z[i][0] * std::sqrt(e[i][0] / (K.lam1 * g)) + q2 * z[i][1] * std::sqrt(e[i][1] / (K.lam2 * g)));
        return v;
    }
};

} // namespace jacobi
