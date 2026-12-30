// Section 6.3. The first inverse trial lies at the separating value c = D2.
#include <theta_geodesics/jacobi.hpp>
#include <iostream>

int main() {
    using namespace jacobi;
    const Ellipsoid e(1, 2, 3);
    const int n = 4096;
    double worst = 0;
    int count = 0;
    for (int k = 0; k < n; ++k) {
        const double t = 3 * (k + 0.5) / n;
        const double l1 = 4 - t, l2 = 4 + t;
        Vec x;
        for (int i = 0; i < 3; ++i) {
            const double d = e.D[i];
            x[i] = std::sqrt(d * std::abs((l1-d)*(l2-d)) /
                             (std::abs(e.D[(i+1)%3]-d)*std::abs(e.D[(i+2)%3]-d)));
        }
        for (int a : {-1,1}) for (int b : {-1,1}) {
            const Vec y{a*x[0], -x[1], b*x[2]};
            for (bool reverse : {false,true}) {
                const Vec from = reverse ? y : x, to = reverse ? x : y;
                const Inverse inv(e, from, to, true);
                if (!inv.ok || !(inv.s > 0) || !std::isfinite(inv.m)) {
                    std::cerr << "Inverse failure at start " << k << '\n';
                    return 1;
                }
                const auto p = Line(e, from, inv.vx).position(inv.s);
                const double err = std::hypot(p.X[0]-to[0], p.X[1]-to[1], p.X[2]-to[2]) / e.a[2];
                if (!p.ok || !(err <= 1e-10)) {
                    std::cerr << "Closure failure at start " << k << ", error " << err << '\n';
                    return 1;
                }
                worst = std::max(worst, err);
                ++count;
            }
        }
    }
    std::cout << count << " directed arcs, maximum normalized endpoint residual " << worst << '\n';
}
