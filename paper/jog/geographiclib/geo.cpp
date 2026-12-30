// Optional adapter for the GeographicLib 2.8 comparisons in Sections 6.2-6.3.
#include <GeographicLib/Angle.hpp>
#include <GeographicLib/Triaxial/Geodesic3.hpp>
#include <GeographicLib/Triaxial/GeodesicLine3.hpp>
#include <cstdio>
#include <exception>
#include <string>

static_assert(GEOGRAPHICLIB_VERSION_MAJOR == 2 && GEOGRAPHICLIB_VERSION_MINOR == 8
              && GEOGRAPHICLIB_PRECISION == 2, "Use GeographicLib 2.8 in double precision");

int main() {
    using GeographicLib::Angle;
    using GeographicLib::Triaxial::Geodesic3;
    char kind;
    double a, b, c, z[8];
    while (std::scanf(" %c", &kind) == 1) {
        if ((kind != 'D' && kind != 'I') || std::scanf("%lf%lf%lf", &a, &b, &c) != 3)
            return 2;
        const int count = kind == 'D' ? 7 : 8;
        for (int j = 0; j < count; ++j)
            if (std::scanf("%lf", &z[j]) != 1) return 2;
        try {
            Geodesic3 geod(c, b, a);  // GeographicLib starts with the longest axis.
            Angle beta(z[0], z[1]), omega(z[2], z[3]), u, v, w;
            if (kind == 'D') {
                auto line = geod.Line(beta, omega, Angle(z[4], z[5]));
                line.Position(z[6], u, v, w);
                std::printf("%.17g %.17g %.17g %.17g %.17g %.17g\n",
                            u.s(), u.c(), v.s(), v.c(), w.s(), w.c());
            } else {
                double s;
                geod.Inverse(beta, omega, Angle(z[4], z[5]), Angle(z[6], z[7]), s, u, v);
                std::printf("%.17g %.17g %.17g %.17g %.17g\n", s, u.s(), u.c(), v.s(), v.c());
            }
        } catch (const std::exception& e) {
            if (kind == 'D' && std::string(e.what()) == "Convergence failure GeodesicLine3::newt2") {
                std::puts("iteration_limit");
            } else {
                std::fprintf(stderr, "%s\n", e.what());
                return 1;
            }
        }
    }
    return std::ferror(stdin) ? 2 : 0;
}
