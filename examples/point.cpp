#include <theta_geodesics/jacobi.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    using namespace jacobi;
    const double u = 1 / std::sqrt(2.0);
    const Ellipsoid E(1, 2, 3);
    const Vec x{1.0 / 3, 4.0 / 3, 2}, v{u, -u, 0};

    const Line line(E, x, v);
    std::cout << std::fixed << std::setprecision(8);
    for (double s : {0.5, 1.0}) {
        auto p = line.position(s);
        std::cout << s << "  " << p.X[0] << "  " << p.X[1] << "  " << p.X[2] << '\n';
    }

    const Inverse back(E, x, line.position(1.0).X);
    std::cout << back.s << '\n';
}
