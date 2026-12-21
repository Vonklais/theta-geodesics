#pragma once
#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <limits>
#include <type_traits>

namespace jacobi5::detail {
using namespace std;
template <class T> using Pair = array<T, 2>;
template <class T> using State = array<T, 6>;

template <class T> T pi() {
    static const T p = acos(T(-1));
    return p;
}

template <class T> T eps(int p) {
    return ldexp(T(1), 1 - p);
}

// The same Gauss-Legendre rule is shared by all lines. Nodes and weights
// are computed in the requested arithmetic, never in the reference precision.
template <class T> struct GaussLegendre {
    vector<Pair<T>> nodes;

    GaussLegendre(int n, int bits) {
        nodes.resize(n);
        for (int i = 0; i < n / 2; ++i) {
            T x = cos(pi<T>() * (4 * i + 3) / (4 * n + 2)), der = 0;
            for (int j = 0; j < 40; ++j) {
                T a = 1, b = x;
                for (int k = 2; k <= n; ++k) {
                    T c = ((2 * k - 1) * x * b - (k - 1) * a) / k;
                    a = b;
                    b = c;
                }
                der = n * (a - x * b) / (1 - x * x);
                if (abs(b / der) <= eps<T>(bits))
                    break;
                x -= b / der;
            }
            T w = 1 / ((1 - x * x) * der * der);
            nodes[i] = {(1 - x) / 2, w};
            nodes[n - 1 - i] = {(1 + x) / 2, w};
        }
    }
};

template <class T> struct Geometry {
    bool first;
    T ap;
    Pair<T> omega;
    T Y00, Y01, Y11;
    Pair<T> U, V, p0;
};

template <class T> void normalize(GaussLegendre<T>& rule) {
    T a = 0, err = 0;
    for (const auto& w : rule.nodes) {
        T u = w[1] - err, b = a + u;
        err = (b - a) - u;
        a = b;
    }
    for (auto& w : rule.nodes)
        w[1] /= a;
}
template <class T> using Triple = array<T, 3>;

// Gaps between consecutive sorted branch points. e contains the points
// themselves, shifted by D2, and ends are the two partial arcs.
template <class T> struct Bounds {
    array<T, 5> e;
    array<T, 4> gap;
    Pair<T> end1, end2;
    T center = 0;
    int sign1, sign2;

    T distance(int i, int j) const {
        if (i > j)
            swap(i, j);
        T v = gap[i]; // called only with i<j
        for (int k = i + 1; k < j; k++)
            v += gap[k];
        return v;
    }
};

template <class T> Bounds<T> initial(const State<T>& s, const Triple<T>& axes, Geometry<T>& g) {
    const T A = axes[0] * axes[0], B = axes[1] * axes[1];
    Bounds<T> b;
    // Compute lambda-D2 instead of subtracting close squares. For
    // y=lambda-D2 the two roots have opposite signs and product -p*q*w[1].
    const T p = (axes[1] - axes[0]) * (axes[1] + axes[0]);
    const T q = (axes[2] - axes[1]) * (axes[2] + axes[1]);
    if (!(p > 0 && q > 0 && A > 0))
        throw runtime_error("require increasing positive semiaxes");
    Triple<T> w;
    T sum = 0;
    for (int i = 0; i < 3; i++) {
        T n = s[i] / axes[i];
        w[i] = n * n;
        sum += w[i];
    }
    for (auto& wi : w)
        wi /= sum;
    T H = q * (w[0] + w[1]) - p * (w[1] + w[2]), prod = p * q * w[1];
    T large = (abs(H) + sqrt(H * H + 4 * prod)) / 2;
    if (!(large > 0))
        throw runtime_error("umbilic");
    T d1 = H > 0 ? prod / large : large, d2 = H > 0 ? large : prod / large;
    T left = p * (p + q) * w[0] / (p + d2), right = q * (p + q) * w[2] / (q + d1);
    if (!(left > 0 && right > 0 && d1 > 0 && d2 > 0))
        throw runtime_error("initial coordinate plane");
    auto W = [&](const T& d0, const T& dm, const T& de) {
        return -(s[0] * s[3] * (dm * de) + s[1] * s[4] * (d0 * de) + s[2] * s[5] * (d0 * dm));
    };
    T w1 = W(left, -d1, -(q + d1)), w2 = W(p + d2, d2, -right);
    if (w1 == 0 || w2 == 0)
        throw runtime_error("initial turning point");
    b.sign1 = w1 > 0 ? 1 : -1;
    b.sign2 = w2 > 0 ? 1 : -1;
    // w_j^2=P5(-lambda_j). Recover c-lambda1 and lambda2-c
    // as positive quantities and normalize their sum to lambda2-lambda1.
    T z1 = w1 * w1 / ((A + left) * left * d1 * (q + d1));
    T z2 = w2 * w2 / ((B + d2) * right * d2 * (p + d2));
    T offset = (d2 * z1 - d1 * z2) / (z1 + z2), rescale = (d1 + d2) / (z1 + z2);
    z1 *= rescale;
    z2 *= rescale;
    if (offset == 0)
        throw runtime_error("singular caustic");
    g.first = offset < 0;
    b.center = B;
    b.e = {-q, g.first ? T(0) : -offset, g.first ? -offset : T(0), p, B};
    b.gap = {g.first ? q : right + z2, abs(offset), g.first ? left + z1 : p, A};
    b.end1 = {g.first ? z1 : d1, left};
    b.end2 = {right, g.first ? d2 : z2};
    for (const auto& z : b.gap)
        if (!(z > 0))
            throw runtime_error("singular branch point");
    return b;
}

// Substitute tan(theta)=x and reflect x>1 to 1/x. On each half,
// z=(L+H*x^2)/(1+x^2), weight=2 sqrt((1+x^2)/prod(a_i+b_i*x^2)).
// a_i,b_i are distances from the near and far endpoints to exterior roots.
// This positive form avoids reconstructing tiny root gaps by subtraction.
template <class T> struct ReducedQuad {
    const Bounds<T>& b;
    const GaussLegendre<T>& rule;

    struct Sum {
        Triple<T> v = {0, 0, 0}, err = {0, 0, 0};
        T sum = 0, c = 0;

        void add(int k, const T& value) {
            T y = value - err[k], total = v[k] + y;
            err[k] = (total - v[k]) - y;
            v[k] = total;
        }
    };

    void half(int j, bool reverse, T stop, bool second, Sum& out) const {
        const int from = j + int(reverse), to = j + int(!reverse);
        const T& L = b.e[from];
        const T& H = b.e[to];
        Triple<T> a, d;
        int k = 0;
        T radius2 = 1;
        for (int i = 0; i < 5; i++)
            if (i != from && i != to) {
                a[k] = b.distance(from, i);
                d[k] = b.distance(to, i);
                if (a[k] < radius2 * d[k])
                    radius2 = a[k] / d[k];
                ++k;
            }
        // Split only the panel next to zero until its width <= distance
        // to the nearest imaginary singularity. Subsequent panels [h,2h]
        // have a uniformly separated, analytically regular integrand.
        int depth = 0;
        while (stop * stop > radius2) {
            stop /= 2;
            if (++depth > 128)
                throw runtime_error("adaptive depth limit");
        }
        T start = 0;
        for (int piece = 0; piece <= depth; piece++) {
            T width = stop - start;
            for (const auto& node : rule.nodes) {
                T x = start + width * node[0], y = x * x, r = 1 + y;
                T z = (L + H * y) / r;
                T weight = (2 * width * node[1]) *
                           sqrt(r / ((a[0] + d[0] * y) * (a[1] + d[1] * y) * (a[2] + d[2] * y)));
                T m1 = z * weight;
                out.add(0, weight);
                out.add(1, m1);
                if (second) {
                    T u = weight * (z - b.center);
                    out.add(2, z * u);
                    T f = u - out.c, t = out.sum + f;
                    out.c = (t - out.sum) - f;
                    out.sum = t;
                }
            }
            start = stop;
            stop *= 2;
        }
    }

    Triple<T> full(int j, T& t) const {
        Sum s;
        half(j, false, 1, j % 2 == 0, s);
        half(j, true, 1, j % 2 == 0, s);
        t = s.sum;
        return s.v;
    }

    Pair<T> partial(int j, const Pair<T>& ends) const {
        if (!(ends[0] > 0 && ends[1] > 0))
            throw runtime_error("invalid partial bounds");
        bool rev = ends[0] > ends[1];
        Sum s;
        half(j, rev, sqrt(ends[int(rev)] / ends[int(!rev)]), false, s);
        return Pair<T>{s.v[0], s.v[1]};
    }
};

// Shifted moments are J0=integral(1), J1=integral(z), J2=integral(z*(z-D2)).
// Accumulate the unshifted first moments t1,t3 directly for the frequencies.
template <class T>
Geometry<T> reduced_geometry(const State<T>& s, const GaussLegendre<T>& rule, const Triple<T>& axes,
                             Pair<int>& half, Bounds<T>& b) {
    Geometry<T> g;
    b = initial<T>(s, axes, g);
    ReducedQuad<T> quad{b, rule};
    T t1, t3, dummy;
    auto j1 = quad.full(0, t1), j2 = quad.full(1, dummy), j3 = quad.full(2, t3),
         j4 = quad.full(3, dummy);
    auto i2 = quad.partial(0, b.end2), i1 = quad.partial(2, b.end1);
    T det = j1[1] * j3[0] - j1[0] * j3[1];
    if (!(det < 0))
        throw runtime_error("invalid period determinant");

    g.U = {-t3 / det, -t1 / det};
    g.V = {j3[0] / det, j1[0] / det};
    T ratio = t1 / t3, scale = fma(-ratio, j3[2], j1[2]);
    if (!(scale > 0))
        throw runtime_error("invalid scale");
    g.omega = {-1 / scale, 1 / fma(-t3 / t1, j1[2], j3[2])};
    g.ap = -g.U[0] * scale;
    Pair<T> Uc = {-j3[1] / det, -j1[1] / det};
    g.Y00 = Uc[0] * (j2[0] - j4[0]) + g.V[0] * (j2[1] - j4[1]);
    g.Y01 = -Uc[0] * j4[0] - g.V[0] * j4[1];
    g.Y11 = -Uc[1] * j4[0] - g.V[1] * j4[1];
    if (!(g.Y00 > 0 && g.Y11 > 0 && g.Y00 * g.Y11 > g.Y01 * g.Y01))
        throw runtime_error("invalid period matrix");
    // Integrate from the closer endpoint. Store whole half-periods as integers.
    Pair<T> v;
    int h1 = b.end1[0] > b.end1[1], h2 = b.end2[0] > b.end2[1];
    half = {b.sign2 * h2 - b.sign1, -b.sign1 * h1};
    for (int i = 0; i < 2; ++i)
        v[i] = b.sign2 * (1 - 2 * h2) * i2[i] + b.sign1 * (1 - 2 * h1) * i1[i];
    for (int i = 0; i < 2; ++i)
        g.p0[i] = fma(Uc[i], v[0], g.V[i] * v[1]) / 2;
    return g;
}
} // namespace jacobi5::detail
