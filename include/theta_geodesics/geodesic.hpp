#pragma once
#include "detail/theta.hpp"

namespace mpfr {
class mpreal;
}

namespace jacobi5 {
enum class Method { Theta, Hybrid };

/// Gauss-Legendre nodes and normalized weights. Can be reused across ellipsoids.
template <class T = double> class Rule {
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, mpfr::mpreal>,
                  "use double or mpfr::mpreal");
    static constexpr int bits = std::is_same_v<T, double> ? 53 : 143;

    static int order(int precision) {
        if (precision != bits)
            throw std::invalid_argument("precision must be double/53 or MPFR/143");
        if constexpr (!std::is_same_v<T, double>) {
            if (T::get_default_prec() != 143)
                throw std::invalid_argument("set MPFR precision to 143 before setup");
        }
        return bits == 53 ? 16 : 40;
    }

    detail::GaussLegendre<T> gl;
    template <class> friend class Geodesic;

  public:
    explicit Rule(int precision = bits) : gl(order(precision), bits) { detail::normalize(gl); }
};

/// One regular geodesic, parametrized by signed arc length.
template <class T = double> class Geodesic {
  public:
    using Axes = std::array<T, 3>;
    using State = std::array<T, 6>;

    /// Axes are increasing lengths. The state is (x,y,z,vx,vy,vz) with unit tangent v.
    Geodesic(const Axes& axes, const State& state, Method method = Method::Theta)
        : Geodesic(Rule<T>{}, axes, state, method) {}

    /// The line owns its coefficients. It does not retain the quadrature rule.
    Geodesic(const Rule<T>& rule, const Axes& axes, const State& state, Method method = Method::Theta)
        : line(checked(axes, state, method), rule.gl, axes, Rule<T>::bits, method == Method::Hybrid) {}

    /// Return position and dX/ds at s, measured from the initial point in the axes' units.
    State operator()(const T& s) const {
        using std::isfinite;
        if (!isfinite(s))
            throw std::invalid_argument("arc length must be finite");
        check_precision(s);
        State y = line(s);
        for (const auto& z : y)
            if (!isfinite(z))
                throw std::runtime_error("nonfinite geodesic state");
        return y;
    }

  private:
    detail::Line<T> line;

    static void check_precision(const T& value) {
        if constexpr (!std::is_same_v<T, double>) {
            if (value.get_prec() != 143 || T::get_default_prec() != 143)
                throw std::invalid_argument("MPFR inputs and default precision must be 143 bits");
        }
    }

    static const State& checked(const Axes& axes, const State& y, Method method) {
        using std::abs;
        using std::isfinite;
        if (method != Method::Theta && method != Method::Hybrid)
            throw std::invalid_argument("unknown geodesic method");
        for (const auto& a : axes) {
            check_precision(a);
            if (!isfinite(a))
                throw std::invalid_argument("semiaxes must be finite");
        }
        if (!(0 < axes[0] && axes[0] < axes[1] && axes[1] < axes[2]))
            throw std::invalid_argument("semiaxes must satisfy 0 < a1 < a2 < a3");
        for (const auto& z : y) {
            check_precision(z);
            if (!isfinite(z))
                throw std::invalid_argument("initial state must be finite");
        }
        T surface = 0, speed = 0, normal = 0;
        for (int i = 0; i < 3; i++) {
            if (y[i] == 0)
                throw std::invalid_argument("initial point lies in a coordinate plane");
            T x = y[i] / axes[i];
            surface += x * x;
            speed += y[3 + i] * y[3 + i];
            normal += x * (axes[0] / axes[i]) * y[3 + i];
        }
        // Dimensionless consistency check for rounded input. Do not project or rescale it.
        const T tol = 128 * detail::eps<T>(Rule<T>::bits);
        if (!(abs(surface - 1) <= tol))
            throw std::invalid_argument("initial point must lie on the ellipsoid");
        if (!(abs(speed - 1) <= tol))
            throw std::invalid_argument("initial velocity must have unit length");
        if (!(abs(normal) <= tol))
            throw std::invalid_argument("initial velocity must be tangent to the ellipsoid");
        return y;
    }
};
} // namespace jacobi5
