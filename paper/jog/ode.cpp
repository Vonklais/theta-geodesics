// One Cartesian reference per input line: a1 a2 a3 X(3) V(3) s.
#include <theta_geodesics/jacobi_ode.hpp>
#include "bulirsch_stoer.hpp"
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

int main(int argc, char** argv) {
    using namespace jacobi;
    const std::string mode = argc > 1 ? argv[1] : "";
    if (argc > 2 || (argc == 2 && mode != "--bs" && mode != "--project")) {
        std::cerr << "usage: jog_ode [--bs | --project]\n";
        return 2;
    }
    std::cout << std::setprecision(17);
    std::string row;
    int number = 0;
    while (std::getline(std::cin, row)) {
        ++number;
        std::istringstream input(row);
        double a, b, c, s;
        Vec x, v;
        std::string extra;
        if (!(input >> a >> b >> c >> x[0] >> x[1] >> x[2] >> v[0] >> v[1] >> v[2] >> s)
            || input >> extra) {
            std::cerr << "Expected ten numbers on line " << number << '\n';
            return 1;
        }
        if (!mode.empty()) {
            const auto o = ode::solve(mode == "--project", {a,b,c},
                {x[0],x[1],x[2]}, {v[0],v[1],v[2]}, s, 1e-15);
            if (!o.ok) {
                std::cerr << "Extrapolation failed on line " << number << '\n';
                return 1;
            }
            for (double t : o.x) std::cout << t << ' ';
            for (double t : o.v) std::cout << t << ' ';
            std::cout << o.steps << '\n';
            continue;
        }
        try {
            const auto o = integrate_jacobi({a, b, c}, x, v, s);
            for (double t : o.X.x) std::cout << t << ' ';
            for (double t : o.V.x) std::cout << t << ' ';
            std::cout << o.m << ' ' << o.dm << ' ' << o.steps << '\n';
        } catch (const std::exception& e) {
            std::cerr << "Line " << number << ": " << e.what() << '\n';
            return 1;
        }
    }
}
