#include <theta_geodesics/geodesic.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    using Line = jacobi5::Geodesic<double>;
    double u = 1 / std::sqrt(2.0);
    Line line({1, 2, 3}, {1.0 / 3, 4.0 / 3, 2, u, -u, 0});

    for (double s : {0.5, 1.0}) {
        auto y = line(s);
        std::cout << std::fixed << std::setprecision(8) << s << "  " << y[0] << "  " << y[1] << "  "
                  << y[2] << '\n';
    }
}
