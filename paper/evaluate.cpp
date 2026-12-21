#ifdef USE_MPFR
#include <mpreal.h>
using Real = mpfr::mpreal;
#else
using Real = double;
#endif
#include <theta_geodesics/geodesic.hpp>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>

Real number() {
    std::string s;
    if (!(std::cin >> s))
        throw std::runtime_error("incomplete input");
#ifdef USE_MPFR
    return Real(s.c_str());
#else
    std::size_t n = 0;
    auto value = std::stod(s, &n);
    if (n != s.size())
        throw std::runtime_error("invalid decimal input");
    return value;
#endif
}

int main() try {
    using namespace jacobi5;
    constexpr int bits = std::is_same_v<Real, double> ? 53 : 143;
#ifdef USE_MPFR
    Real::set_default_prec(bits);
#endif
    Rule<Real> rule(bits);
    std::cout << std::scientific << std::setprecision(int(bits * 0.302) + 6);
    std::string name;
    int count;
    while (std::cin >> name) {
        if (!(std::cin >> count) || count <= 0)
            throw std::runtime_error("invalid query count");
        Geodesic<Real>::Axes axes;
        Geodesic<Real>::State state;
        for (auto& d : axes)
            d = number();
        for (auto& x : state)
            x = number();
        std::vector<Real> lengths(count);
        for (auto& s : lengths)
            s = number();
        for (auto method : {Method::Theta, Method::Hybrid}) {
            Geodesic<Real> line(rule, axes, state, method);
            for (int j = 0; j < count; ++j) {
                std::cout << "value," << bits << "," << name << ","
                          << (method == Method::Theta ? 1727 : 3775) << "," << j;
                try {
                    auto y = line(lengths[j]);
                    for (const auto& z : y)
                        std::cout << "," << z;
                } catch (const std::runtime_error& e) {
                    std::cout << ",ERROR " << e.what();
                }
                std::cout << "\n";
            }
        }
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
