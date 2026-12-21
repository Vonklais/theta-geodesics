#include <mpreal.h>
#include <theta_geodesics/geodesic.hpp>
#include <iostream>

int main() {
    using R = mpfr::mpreal;
    using Line = jacobi5::Geodesic<R>;
    R::set_default_prec(143);
    const Line::State y{R(1) / 3,
                        R(4) / 3,
                        2,
                        R("0.2629281142207865890250152290379267147559866991323246546"),
                        R("0.33921654896604687911982587094388294010182249713011080565858"),
                        R("-0.9032169947802502022172616499727144822867137943936531904")};
    const R period("15.754376086970646398340046780727373230121969983621852");
    for (auto method : {jacobi5::Method::Theta, jacobi5::Method::Hybrid}) {
        Line line({1, 2, 3}, y, method);
        auto end = line(period);
        for (int i = 0; i < 6; i++) {
            if (!(end[i].get_prec() == 143 && abs(end[i] - y[i]) <= ldexp(R(1), -132))) {
                std::cerr << "143-bit return failed on component " << i << '\n';
                return 1;
            }
        }
        try {
            line(R(0.5, 53));
            return 1;
        } catch (const std::invalid_argument&) {
        }
    }
}
