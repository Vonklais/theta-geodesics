// Short arcs through a local Taylor solution with a nonuniform arc length rate.
// Two transitions at setup. Test use(s) before operator()(s).
#pragma once
#include "quadrature.hpp"

namespace jacobi5::detail {
template <class T> struct LocalBlock {
    using V = detail::Triple<T>;
    using State = detail::State<T>;
    static constexpr int N = std::is_same_v<T, double> ? 42 : 82;
    std::array<V, N + 1> x, v;
    std::array<T, N + 1> b{};
    T radius, pos, neg, tol;
    using Pair = detail::Pair<T>;

    static void sumprod(T& dest, const T& a, const T& b, T& tmp) {
        if constexpr (std::is_same_v<T, double>) {
            dest += a * b;
        } else {
            static const auto rnd = T::get_default_rnd();
            mpfr_mul(tmp.mpfr_ptr(), a.mpfr_srcptr(), b.mpfr_srcptr(), rnd);
            mpfr_add(dest.mpfr_ptr(), dest.mpfr_srcptr(), tmp.mpfr_srcptr(), rnd);
        }
    }

    static void divide(T& z, const T& a, int n) {
        if constexpr (std::is_same_v<T, double>) {
            z = a / n;
        } else
            mpfr_div_ui(z.mpfr_ptr(), a.mpfr_srcptr(), n, T::get_default_rnd());
    }

    static void horner(T& z, const T& t, const T& a) {
        if constexpr (std::is_same_v<T, double>) {
            z = a + t * z;
        } else {
            static const auto rnd = T::get_default_rnd();
            mpfr_mul(z.mpfr_ptr(), t.mpfr_srcptr(), z.mpfr_srcptr(), rnd);
            mpfr_add(z.mpfr_ptr(), z.mpfr_srcptr(), a.mpfr_srcptr(), rnd);
        }
    }

    Pair arc(const T& t) const {
        T a = b[N], r = 0;
        for (int j = N - 1; j >= 2; j--) {
            horner(r, t, a);
            horner(a, t, b[j]);
        }
        return {t * t * a, 1 + t * (2 * a + t * r)};
    }

    LocalBlock(const State& init, const V& axes, int bits) {
        using namespace std;
        array<T, N> r, q;
        T tmp;
        V beta, w, z;
        T R = 0, Q = 0;
        for (int i = 0; i < 3; i++) {
            beta[i] = 1 / (axes[i] * axes[i]);
            x[0][i] = init[i];
            v[0][i] = init[i + 3];
            T ni = beta[i] * init[i];
            R += ni * ni;
            Q += beta[i] * v[0][i] * v[0][i];
        }
        // ds/dt = R(t)/R(0), R(t) = x^T M^2 x, Q(t) = v^T M v
        // dx/dt = (R/R0) v, dv/dt = -(Q/R0) M x.
        for (int i = 0; i < 2; i++) {
            z[i] = (beta[i] - beta[2]) / R;
            w[i] = beta[i] * z[i];
        }
        r[0] = 1;
        q[0] = Q / R;
        for (int n = 0; n < N; n++) {
            if (n > 0) {
                T e = 0, f = 0;
                for (int i = 0; i < 2; i++) {
                    T h = 0, k = 0;
                    for (int j = 0; 2 * j < n; j++) {
                        sumprod(h, x[j][i], x[n - j][i], tmp);
                        sumprod(k, v[j][i], v[n - j][i], tmp);
                    }
                    h += h;
                    k += k;
                    if (!(n % 2)) {
                        h += x[n / 2][i] * x[n / 2][i];
                        k += v[n / 2][i] * v[n / 2][i];
                    }
                    e += w[i] * h;
                    f += z[i] * k;
                }
                r[n] = e;
                q[n] = f;
            }
            divide(b[n + 1], r[n], n + 1);
            for (int i = 0; i < 3; i++) {
                T X = v[n][i], Y = q[0] * x[n][i];
                for (int j = 1; j <= n; j++) {
                    sumprod(X, r[j], v[n - j][i], tmp);
                    sumprod(Y, q[j], x[n - j][i], tmp);
                }
                divide(x[n + 1][i], X, n + 1);
                Y *= -beta[i];
                divide(v[n + 1][i], Y, n + 1);
            }
        }
        radius = axes[2];
        tol = ldexp(T(1), -bits);
        for (int n = N - 5; n <= N; n++) {
            T m = abs(b[n]) / axes[0];
            for (int i = 0; i < 3; i++) {
                m = max(m, abs(v[n][i]));
                m = max(m, abs(x[n][i]) / axes[0]);
            }
            if (!isfinite(double(m))) {
                radius = 0;
                break;
            }
            if (m > 0)
                radius = min(radius, pow((tol / 8) / m, T(1) / n));
        }
        pos = radius + arc(radius)[0];
        neg = -radius + arc(-radius)[0];
    }

    bool use(const T& s) const { return s <= pos && s >= neg && radius > 0; }

    State operator()(const T& s) const {
        using namespace std;
        T hi = radius, lo = -radius;
        T t = min(max(s, lo), hi);
        for (int iter = 0; iter < 24; iter++) {
            auto a = arc(t);
            T e = (t - s) + a[0];
            T u = t - e / a[1];
            if (u == t || abs(e) <= tol * abs(s))
                break;
            if (iter == 23)
                throw runtime_error("local arc inversion");
            if (e > 0)
                hi = t;
            else
                lo = t;
            if (u <= lo || u >= hi) {
                if (abs(e) <= 4 * tol * abs(s))
                    break;
                u = (lo + hi) / 2;
            }
            t = u;
        }
        return from_t(t);
    }

    State from_t(const T& t) const {
        State ans;
        for (int i = 0; i < 3; i++) {
            T xi = x[N][i], vi = v[N][i];
            for (int n = N - 1; n >= 0; n--) {
                horner(xi, t, x[n][i]);
                horner(vi, t, v[n][i]);
            }
            ans[i] = xi;
            ans[i + 3] = vi;
        }
        return ans;
    }
};

template <class T> struct Forward {
    using V = detail::Triple<T>;
    using State = detail::State<T>;
    LocalBlock<T> a, b, c;

    Forward(const State& x, const V& axes, int bits)
        : a(x, axes, bits), b(a.from_t(a.radius), axes, bits), c(b.from_t(b.radius), axes, bits) {}

    bool use(const T& s) const {
        return a.use(s) || (s > a.pos && (b.use(s - a.pos) || c.use((s - a.pos) - b.pos)));
    }

    State operator()(const T& s) const {
        if (a.use(s))
            return a(s);
        T h = s - a.pos;
        return b.use(h) ? b(h) : c(h - b.pos);
    }
};

} // namespace jacobi5::detail
