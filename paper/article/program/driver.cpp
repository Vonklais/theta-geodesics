// driver: reads "D a1 a2 a3 x1 x2 x3 v1 v2 v3 s force" or "I a1 a2 a3 x1 x2 x3 y1 y2 y3"
#include "jacobi.hpp"
#include <cstdio>
#include <cstring>
using namespace jacobi;
int main() {
    char t[8]; double z[11];
    while (std::scanf("%7s", t) == 1) {
        const int n = t[0] == 'D' ? 11 : 9;
        for (int i = 0; i < n; ++i) if (std::scanf("%lf", z + i) != 1) return 1;
        Ellipsoid E(z[0], z[1], z[2]);
        Vec x{z[3], z[4], z[5]}, v{z[6], z[7], z[8]};
        if (t[0] == 'D') {
            Line L(E, x, v, (int)z[10], true);
            auto o = L.position(z[9], true);
            std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %d %d %d %.17g %.3g\n", o.X[0], o.X[1], o.X[2], o.V[0], o.V[1], o.V[2], o.m, o.it, (int)o.ok,
                        (int)L.th.dual, (int)L.th.it[1].size(), L.dc, o.rho);
        } else {
            Inverse I(E, x, v, true);
            std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %d\n", I.s, I.m, I.dc, I.vx[0], I.vx[1], I.vx[2], I.vy[0], I.vy[1], I.vy[2], I.evals, (int)I.ok);
        }
    }
}
