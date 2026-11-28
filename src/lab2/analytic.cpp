#include <array>
#include <cmath>
#include <print>
#include <utility>
#include <variant>

#include "analytic.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)
namespace {

using model_task1::BoundaryConditions;
using model_task1::DirichletBoundary;
using model_task1::FluxBoundary;
using model_task1::overloaded;
using model_task1::RobinBoundary;

// the condition at an end, written for the piece that touches it: alpha*A + beta*B = delta
// (t = 0 at that end; du/dx = du/dt on the left end, du/dx = -du/dt on the right end)
struct EndEquation
{
  double alpha;
  double beta;
  double delta;
};

EndEquation
end_equation(const BoundaryConditions& condition, const Branch& piece, bool left)
{
  const double p0 = piece.P(0);
  const double dp0 = piece.dP(0);
  const double ds0 = piece.dS(0);
  return std::visit(
    overloaded{
      // u = mu: P(0) + A = mu
      [&](const DirichletBoundary& bc) -> EndEquation { return { 1.0, 0.0, bc.mu - p0 }; },
      // w = M: left -k du/dt = M, right +k du/dt = M
      [&](const FluxBoundary& bc) -> EndEquation {
        const double slope = (left ? -bc.M : bc.M) / piece.k;
        return { 0.0, ds0, slope - dp0 };
      },
      // left w = -gamma (u - theta), right w = -gamma (theta - u):
      // in both cases k du/dt = gamma (u - theta)
      [&](const RobinBoundary& bc) -> EndEquation {
        return { -bc.gamma, piece.k * ds0, bc.gamma * (p0 - bc.theta) - piece.k * dp0 };
      },
    },
    condition);
}

// Gauss elimination with partial pivoting for the 4x4 system (last column = right-hand side)
std::array<double, 4>
solve4(std::array<std::array<double, 5>, 4> m)
{
  for (std::size_t col = 0; col < 4; ++col) {
    std::size_t pivot = col;
    for (std::size_t row = col + 1; row < 4; ++row)
      if (std::fabs(m.at(row).at(col)) > std::fabs(m.at(pivot).at(col)))
        pivot = row;
    std::swap(m.at(col), m.at(pivot));
    for (std::size_t row = col + 1; row < 4; ++row) {
      const double factor = m.at(row).at(col) / m.at(col).at(col);
      for (std::size_t k = col; k < 5; ++k)
        m.at(row).at(k) -= factor * m.at(col).at(k);
    }
  }
  std::array<double, 4> x{};
  for (std::size_t row = 4; row-- > 0;) {
    double s = m.at(row).at(4);
    for (std::size_t k = row + 1; k < 4; ++k)
      s -= m.at(row).at(k) * x.at(k);
    x.at(row) = s / m.at(row).at(row);
  }
  return x;
}

} // namespace

Analytic::Analytic(double xi_, const model_task1::Boundaries& boundaries, const TestConstants& c)
  : xi(xi_)
  , L(c.k1, c.q1, c.f1)
  , R(c.k2, c.q2, c.f2)
{
  const double tL = xi;
  const double tR = 1 - xi;
  const EndEquation left = end_equation(boundaries.left, L, true);
  const EndEquation right = end_equation(boundaries.right, R, false);
  // unknowns: A_L, B_L, A_R, B_R
  //   end conditions: alpha A + beta B = delta on each side
  //   u continuous:   P_L + A_L C_L + B_L S_L = P_R + A_R C_R + B_R S_R         (at xi)
  //   w continuous:   k1 (P_L' + A_L C_L' + B_L S_L') + k2 (P_R' + A_R C_R' + B_R S_R') = 0
  //                   (w = -k du/dx, and du/dx = -du/dt on the right piece)
  const auto sol = solve4({
    {
      { left.alpha, left.beta, 0.0, 0.0, left.delta },
      { 0.0, 0.0, right.alpha, right.beta, right.delta },
      { L.C(tL), L.S(tL), -R.C(tR), -R.S(tR), R.P(tR) - L.P(tL) },
      {
        c.k1 * L.dC(tL),
        c.k1 * L.dS(tL),
        c.k2 * R.dC(tR),
        c.k2 * R.dS(tR),
        -(c.k1 * L.dP(tL) + c.k2 * R.dP(tR)),
      },
    },
  });
  L.A = sol.at(0);
  L.B = sol.at(1);
  R.A = sol.at(2);
  R.B = sol.at(3);
}

void
Analytic::describe() const
{
  std::println("Аналитическое решение тестовой задачи (коэффициенты в double):");
  if (L.pos) {
    std::println("  x in [0, xi):  u = C1*exp(a1*x) + C2*exp(-a1*x) + f1/q1\n"
                 "      a1 = sqrt(q1/k1) = {:.15g}\n      C1 = {:.15g}\n      C2 = {:.15g}\n"
                 "      f1/q1 = {:.15g}",
                 L.al,
                 (L.A + L.B) / 2,
                 (L.A - L.B) / 2,
                 L.f / L.q);
  } else {
    std::println("  x in [0, xi):  u = -f1/(2 k1) x^2 + C1 x + C2   (q1 = 0)\n"
                 "      -f1/(2k1) = {:.15g}\n      C1 = {:.15g}\n      C2 = {:.15g}",
                 -L.f / (2 * L.k),
                 L.B,
                 L.A);
  }
  if (R.pos) {
    std::println("  x in (xi, 1]:  u = C3*exp(a2*x) + C4*exp(-a2*x) + f2/q2\n"
                 "      a2 = sqrt(q2/k2) = {:.15g}\n      C3 = {:.15g}\n      C4 = {:.15g}\n"
                 "      f2/q2 = {:.15g}",
                 R.al,
                 (R.A - R.B) / 2 * std::exp(-R.al),
                 (R.A + R.B) / 2 * std::exp(R.al),
                 R.f / R.q);
  } else {
    // t = 1-x:  -f/(2k)(1-x)^2 + A + B(1-x)
    const double c = -R.f / (2 * R.k);
    std::println("  x in (xi, 1]:  u = c*x^2 + C3 x + C4   (q2 = 0)\n"
                 "      c = {:.15g}\n      C3 = {:.15g}\n      C4 = {:.15g}",
                 c,
                 -2 * c - R.B,
                 c + R.A + R.B);
  }
  std::println("  проверка сопряжения: u(xi-0)-u(xi+0) = {:.3e},  w(xi-0)-w(xi+0) = {:.3e}",
               u_left() - u_right(),
               flux_left() - flux_right());
  std::println(
    "  значения на концах: u(0) = {:.15g}, w(0) = {:.15g}, u(1) = {:.15g}, w(1) = {:.15g}",
    L.val(0),
    -L.k * L.dval(0),
    R.val(0),
    R.k * R.dval(0));
}

Analytic
analytic_solution(const Variant& variant)
{
  return { variant.xi, variant.test_boundaries, testConstants(variant) };
}

// NOLINTEND(*-identifier-length)
} // namespace lab2
