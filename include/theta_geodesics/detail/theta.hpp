// Real theta series with doubled indices for half-characteristics.
#pragma once
#include "forward.hpp"
#include <optional>

namespace jacobi5::detail {
template <class T> struct Term {
    int i, j, odd;
    T g, gu, gv, guv;
};

template <class T> struct Wave {
    T c, s;
};

template <class T> T nearby(const T& x) {
    if constexpr (is_same_v<T, double>)
        return nearbyint(x);
    else
        return rint(x);
}

template <class T> T small(const T& x) {
    return x - 2 * nearby<T>(x / 2);
}

template <class T> int quarter_turns(const T& phase) {
    // Guard the float-to-integer conversion if the phase overflowed.
    double turns = double(nearby<T>(2 * phase));
    if (!(std::abs(turns) <= std::numeric_limits<int>::max() - 4))
        throw std::runtime_error("phase outside the representable range");
    return int(turns);
}

template <class T> struct Line {
    static constexpr int limit = 32;
    using Waves = array<Wave<T>, limit + 1>;
    vector<Term<T>> series[4];
    int xmax = 1, ymax = 1;
    T f0, a, tol;
    array<T, 3> k;
    Pair<T> om;

    struct Jet {
        T f, df;
        array<T, 3> l, r;
    };

    Triple<T> inv;
    Pair<T> p0;
    Pair<int> half = {0, 0};
    optional<Forward<T>> extended;
    State<T> start;

    void wave(const T& p, int n, Waves& w, int shift) const {
        int j = quarter_turns(p);
        T arg = pi<T>() * (p - T(j) / 2), c, s;
        if constexpr (is_same_v<T, double>) {
            s = sin(arg);
            c = cos(arg);
        } else
            sin_cos(s, c, arg);
        w[0] = {1, 0};
        switch (unsigned(j + shift) & 3U) {
        case 0:
            w[1] = {c, s};
            break;
        case 1:
            w[1] = {-s, c};
            break;
        case 2:
            w[1] = {-c, -s};
            break;
        default:
            w[1] = {s, -c};
            break;
        }
        for (int i = 2; i <= n; ++i) {
            const auto& b = w[i - 1];
            w[i] = {b.c * w[1].c - b.s * w[1].s, b.c * w[1].s + b.s * w[1].c};
        }
    }

    template <bool full> void evaluate(const Pair<T>& p, Jet& out, const Pair<int>& shift) const {
        Waves x, y;
        wave(p[0], xmax, x, shift[0]);
        wave(p[1], ymax, y, shift[1]);
        T den = 0, du = 0;
        for (int z = 0; z < (full ? 4 : 1); ++z) {
            T t = 0, u = 0, v = 0, uv = 0;
            for (const auto& b : series[z]) {
                const auto& X = x[b.i];
                const auto& Y = y[abs(b.j)];
                T ys = b.j < 0 ? -Y.s : Y.s;
                T cr = X.c * Y.c - X.s * ys, si = X.s * Y.c + X.c * ys;
                if (b.odd) {
                    T tmp = cr;
                    cr = -si;
                    si = tmp;
                }
                t += b.g * cr;
                u -= b.gu * si;
                if (!z) {
                    v -= b.gv * si;
                    uv -= b.guv * cr;
                }
            }
            if (!z) {
                den = t;
                du = u;
                out.f = v / t;
                out.df = (uv - out.f * u) / t;
            } else {
                out.l[z - 1] = t / den;
                out.r[z - 1] = (u - out.l[z - 1] * du) / den;
            }
        }
    }

    Line(const State<T>& x, const GaussLegendre<T>& rule, const Triple<T>& axes, int bits, bool hybrid)
        : start(x) {
        if (hybrid)
            extended.emplace(x, axes, bits);
        Bounds<T> b;
        auto g = reduced_geometry(x, rule, axes, half, b);
        p0 = g.p0;
        const int N = bits == 53 ? 8 : 10;
        const int ch[4][4] = {
            {0, 0, 0, 1}, {0, 1, 1, 0}, {g.first ? 1 : 0, g.first ? 0 : 1, 1, 1}, {1, 0, 0, 1}};
        T minw = eps<T>(bits) / 100000000;
        T threshold = -log(minw);
        for (int z = 0; z < 4; z++) {
            auto& seq = series[z];
            seq.reserve((size_t)bits + 20);
            for (int i = ch[z][0]; i <= 2 * N; i += 2)
                for (int j = ch[z][1] - 2 * N; j <= 2 * N; j += 2) {
                    if (!i && j < 0)
                        continue;
                    T q = pi<T>() * (i * i * g.Y00 + 2 * i * j * g.Y01 + j * j * g.Y11) / 4;
                    if (q > threshold)
                        continue;
                    T w = exp(-q);
                    if (i || j)
                        w *= 2;
                    int shift = ((i * ch[z][2] + j * ch[z][3]) % 4 + 4) % 4;
                    if (shift >= 2)
                        w = -w;
                    T u = pi<T>() * (i * g.U[0] + j * g.U[1]);
                    T v = pi<T>() * (i * g.V[0] + j * g.V[1]);
                    seq.push_back({i, j, shift % 2, w, w * u, w * v, w * u * v});
                    xmax = max(xmax, i);
                    ymax = max(ymax, abs(j));
                }
        }
        a = g.ap;
        om = g.omega;
        tol = 48 * eps<T>(bits);
        for (int j = 0; j < 3; j++)
            inv[j] = 1 / (axes[j] * axes[j]);
        // Preserve the summation order used for T and H in the paper.
        for (auto& seq : series)
            sort(seq.begin(), seq.end(),
                 [](const auto& a, const auto& b) { return abs(a.g) < abs(b.g); });
        Jet jet;
        evaluate<false>(p0, jet, half);
        f0 = jet.f;
        int point[] = {3, g.first ? 1 : 2, 0}, ic = g.first ? 2 : 1;
        for (int j = 0; j < 3; j++) {
            int m = point[j];
            T r = b.distance(m, ic) /
                  (b.distance(m, point[(j + 1) % 3]) * b.distance(m, point[(j + 2) % 3]));
            T mag = axes[j] * sqrt(axes[j] * sqrt(r));
            int factor = j == 0 ? 1 : j == 1 ? b.sign1 : b.sign1 * b.sign2;
            k[j] = ((x[j] < 0) != (factor < 0)) ? -mag : mag;
        }
    }

    void project(State<T>& y) const {
        T d = -1, n = 0;
        Triple<T> g;
        int j0 = 0;
        for (int i = 0; i < 3; i++) {
            g[i] = y[i] * inv[i];
            n += g[i] * g[i];
            if (y[i] * g[i] > y[j0] * g[j0])
                j0 = i;
        }
        for (int j = 0; j < 3; j++) {
            int i = (j0 + j) % 3;
            d = fma(y[i], g[i], d);
        }
        T t = d / (2 * n), u = 0;
        for (int i = 0; i < 3; i++) {
            y[i] = fma(-t, g[i], y[i]);
            g[i] = y[i] * inv[i];
            u = fma(y[3 + i], g[i], u);
        }
        // n is the squared normal length before the position update.
        u /= n;
        T h = -1;
        for (int j = 0; j < 3; j++) {
            int i = (j0 + j) % 3;
            y[i + 3] = fma(-u, g[i], y[i + 3]);
            h = fma(y[i + 3], y[i + 3], h);
        }
        for (int i = 3; i < 6; i++)
            y[i] = fma(-h / 2, y[i], y[i]);
    }

    State<T> operator()(const T& s) const {
        if (s == 0)
            return start;
        if (extended && extended->use(s)) {
            try {
                return (*extended)(s);
            } catch (const runtime_error&) {
                // If local arc inversion fails, use the direct theta equation below (Sec. 8.4).
            }
        }
        Pair<T> p, z;
        Pair<int> shift = half;
        for (int j = 0; j < 2; j++) {
            T h = fma(om[j], s, -2 * nearby<T>(om[j] * s / 2));
            h = small(h);
            int w = quarter_turns(h);
            shift[j] += w;
            T rem = h - T(w) / 2;
            if (w == 0 && abs(om[j] * s) < T(0.25))
                p[j] = fma(om[j], s, p0[j]);
            else
                p[j] = p0[j] + rem;
        }
        Jet jet;
        auto G = [&](const T& q) {
            for (int i = 0; i < 2; i++)
                z[i] = small<T>(fma(om[i], q, p[i]));
            evaluate<false>(z, jet, shift);
            return q + (jet.f - f0);
        };
        T q = 0, r = 0, lo = 0, hi = 0;
        bool lower = false, upper = false;
        for (int i = 0; i < 120; i++) {
            r = G(q);
            if (abs(r) <= tol)
                break;
            if (r > 0) {
                hi = q;
                upper = true;
            } else {
                lo = q;
                lower = true;
            }
            T h = q - r / (1 + jet.df / a);
            if ((lower && h <= lo) || (upper && h >= hi) || (i >= 9 && !(lower && upper))) {
                T step = max(T(1), abs(q));
                if (!lower) {
                    lo = q - step;
                    for (int t = 0; G(lo) > 0; t++) {
                        if (t == 48)
                            throw runtime_error("failed to bracket the arc length correction");
                        step *= 2;
                        lo = q - step;
                    }
                    lower = true;
                }
                if (!upper) {
                    hi = q + step;
                    for (int t = 0; G(hi) < 0; t++) {
                        if (t == 48)
                            throw runtime_error("failed to bracket the arc length correction");
                        step *= 2;
                        hi = q + step;
                    }
                    upper = true;
                }
                h = (lo + hi) / 2;
            }
            q = h;
            if (i == 119)
                throw runtime_error("arc length correction did not converge in 120 iterations");
        }
        evaluate<true>(z, jet, shift);
        State<T> y;
        for (int i = 0; i < 3; i++) {
            y[i] = k[i] * jet.l[i];
            y[3 + i] = k[i] * jet.r[i] / (a + jet.df);
        }
        // The residual r is a signed distance along the arc (Sec. 8.3).
        {
            T d = 0, n = 0;
            for (int i = 0; i < 3; i++) {
                T g = y[i] * inv[i];
                d += g * g;
                n += y[3 + i] * y[3 + i] * inv[i];
            }
            T f = r * n / d;
            for (int i = 0; i < 3; i++) {
                T g = y[i] * inv[i];
                y[i] = fma(-r, y[i + 3], y[i]);
                y[i + 3] = fma(f, g, y[i + 3]);
            }
        }
        project(y);
        return y;
    }
};
} // namespace jacobi5::detail
