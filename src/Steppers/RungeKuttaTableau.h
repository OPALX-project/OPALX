#ifndef OPALX_RUNGE_KUTTA_TABLEAU_H
#define OPALX_RUNGE_KUTTA_TABLEAU_H

#include <array>

/// Butcher tableaus of explicit Runge-Kutta formulas: stage i is evaluated at t + c[i] h with
/// the state y0 + h sum_{j<i} a[i][j] k_j, and the step ends at y0 + h sum_i b[i] k_i.
namespace runge_kutta {
    template <unsigned Stages>
    struct Tableau {
        std::array<double, Stages> c;
        std::array<std::array<double, Stages>, Stages> a;
        std::array<double, Stages> b;
    };

    inline constexpr Tableau<4> rk4{
            {0.0, 0.5, 0.5, 1.0},
            {{{}, {0.5}, {0.0, 0.5}, {0.0, 0.0, 1.0}}},
            {1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0}};
}  // namespace runge_kutta
#endif
