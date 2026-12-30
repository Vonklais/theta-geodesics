// Cartesian Taylor reference used in Section 6, adapted for binary64 input.
// MIT License, see LICENSE. Compile without fast-math or reassociation.
#pragma once
#include "jacobi.hpp"
#include <stdexcept>

namespace jacobi {

struct OdeResult {
    Vec X, V;
    double m, dm;                // signed reduced length and its arc-length derivative
    int steps;
};

namespace taylor_detail {

// Double-double arithmetic. Preserve the error of the rounded product in mul.
struct DD {
    double hi, lo;
    DD(double x = 0, double y = 0) : hi(x), lo(y) {}
};

inline DD normalize(double x, double e) {
    double s = x + e;
    return {s, e - (s - x)};
}
inline DD operator+(DD a, DD b) {
    double s = a.hi + b.hi, q = s - a.hi;
    double e = (a.hi - (s - q)) + (b.hi - q);
    return normalize(s, e + (a.lo + b.lo));
}
inline DD operator-(DD a, DD b) { return a + DD(-b.hi, -b.lo); }
inline DD operator*(DD a, DD b) {
    const double p = a.hi * b.hi;
    return normalize(p, std::fma(a.hi, b.hi, -p) + (a.hi * b.lo + a.lo * b.hi));
}
inline DD operator/(DD a, DD b) {
    DD v(a.hi / b.hi);
    DD r = a - b * v;
    return v + DD(r.hi / b.hi);
}
inline DD root(DD x) {
    DD r(std::sqrt(x.hi));
    return r + (x - r*r) / (2*r);
}

constexpr int order = 36;
struct Series {
    DD c[order + 1];
    DD eval(DD h) const {
        DD r = c[order];
        for (int j = order - 1; j >= 0; --j) r = r*h + c[j];
        return r;
    }
    DD square(int n) const {
        DD sum;
        for (int j = 0; j < (n+1)/2; ++j) sum = sum + c[j]*c[n-j];
        return n % 2 ? sum + sum : sum + sum + c[n/2]*c[n/2];
    }
};

inline DD product(const Series& a, const Series& b, int n) {
    DD sum;
    for (int j = 0; j <= n; ++j) sum = sum + a.c[j]*b.c[n-j];
    return sum;
}
} // namespace taylor_detail

// Integrate X'' = -(H/G) D^-1 X and m'' = -K m, m(0)=0, m'(0)=1.
// A slower independent calculation for moderate signed lengths, especially
// useful near c = D2. Radially project the rounded point, project the velocity
// onto the tangent plane and normalize it, as for the paper's references.
inline OdeResult integrate_jacobi(const Ellipsoid& E, Vec X, Vec V, double s,
                                 int max_steps = 5000000) {
    using namespace taylor_detail;
    if (!std::isfinite(s)) throw std::invalid_argument("nonfinite distance");
    DD d[3], g[3], rad, gv, gg;
    for (int i = 0; i < 3; ++i) {
        if (!(E.a[i] > 0) || !std::isfinite(E.a[i]))
            throw std::invalid_argument("invalid semiaxis");
        d[i] = DD(1) / (DD(E.a[i])*E.a[i]);
        g[i] = d[i]*X[i];
        rad = rad + g[i]*X[i];
        gv = gv + g[i]*V[i];
        gg = gg + g[i]*g[i];
    }
    if (!(rad.hi > 0) || !std::isfinite(rad.hi))
        throw std::invalid_argument("invalid initial position");

    Series x[3], v[3], w[3], G, G2, k, K, m, u;
    DD vv, r = DD(1)/root(rad), normal = gv/gg;
    for (int i = 0; i < 3; ++i) {
        x[i].c[0] = r*X[i];
        v[i].c[0] = DD(V[i]) - normal*g[i];
        vv = vv + v[i].c[0]*v[i].c[0];
    }
    if (!(vv.hi > 0) || !std::isfinite(vv.hi))
        throw std::invalid_argument("invalid initial tangent");
    for (auto& vi : v) vi.c[0] = vi.c[0]/root(vv);
    m.c[0] = 0;
    u.c[0] = 1;
    const DD det = d[0]*d[1]*d[2];
    DD inv[order+1], rem(s);
    for (int j = 1; j <= order; ++j) inv[j] = DD(1)/j;

    int steps = 0;
    while (rem.hi != 0) {
        if (++steps > max_steps) throw std::runtime_error("Taylor step limit exceeded");
        for (int n = 0; n < order; ++n) {
            // Coefficients of G=|D^-1 X|^2, H=V.D^-1 V.
            G.c[n] = 0;
            DD H;
            for (int i = 0; i < 3; ++i) {
                w[i].c[n] = x[i].c[n]*d[i];
                G.c[n] = G.c[n] + w[i].square(n);
                H = H + d[i]*v[i].square(n);
                x[i].c[n+1] = v[i].c[n]*inv[n+1];
            }
            // Series division. Zero the unknown term before the convolution.
            k.c[n] = 0;
            k.c[n] = (H - product(k, G, n))/G.c[0];
            for (int i = 0; i < 3; ++i)
                v[i].c[n+1] = (DD(0) - product(k, w[i], n))*inv[n+1];
            G2.c[n] = G.square(n);
            K.c[n] = 0;
            K.c[n] = ((n == 0 ? det : DD(0)) - product(K, G2, n))/G2.c[0];
            m.c[n+1] = u.c[n]*inv[n+1];
            u.c[n+1] = (DD(0) - product(m, K, n))*inv[n+1];
        }
        // Control the last three terms, including odd/even symmetries.
        double step = std::numeric_limits<double>::infinity();
        for (int j = order - 2; j <= order; ++j) {
            double q = std::max(std::abs(m.c[j].hi), std::abs(u.c[j].hi));
            for (int i = 0; i < 3; ++i)
                q = std::max({q, std::abs(x[i].c[j].hi), std::abs(v[i].c[j].hi)});
            if (q > 0) step = std::min(step, std::pow(1e-32 / q, 1.0 / j));
        }
        step *= 0.91;
        if (!(step > 0) || !std::isfinite(step))
            throw std::runtime_error("Taylor step failure");
        const DD h = std::abs(rem.hi) <= step ? rem : DD(std::copysign(step, rem.hi));
        for (int i = 0; i < 3; ++i) {
            x[i].c[0] = x[i].eval(h);
            v[i].c[0] = v[i].eval(h);
        }
        m.c[0] = m.eval(h);
        u.c[0] = u.eval(h);
        rem = rem - h;
    }
    for (int i = 0; i < 3; ++i) {
        X[i] = x[i].c[0].hi;
        V[i] = v[i].c[0].hi;
    }
    if (!std::isfinite(dot(X, X)) || !std::isfinite(dot(V, V)) ||
        !std::isfinite(m.c[0].hi) || !std::isfinite(u.c[0].hi))
        throw std::runtime_error("nonfinite Taylor result");
    return {X, V, m.c[0].hi, u.c[0].hi, steps};
}

} // namespace jacobi
