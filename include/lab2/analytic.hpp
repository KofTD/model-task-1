#pragma once

#include <cmath>

#include "variants.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

// One piece (constant k, q, f) of the analytic solution of the test problem:
//   u = P(t) + A*C(t) + B*S(t)
//   q > 0 : P = f/q,          C = cosh(al t), S = sinh(al t), al = sqrt(q/k)
//   q = 0 : P = -f t^2/(2k),  C = 1,          S = t
struct Branch
{
  double k, q, f, al = 0, A = 0, B = 0;
  bool pos;
  Branch(double k_, double q_, double f_)
    : k(k_)
    , q(q_)
    , f(f_)
    , pos(q_ > 0)
  {
    if (pos)
      al = std::sqrt(q / k);
  }
  [[nodiscard]] double P(double t) const { return pos ? f / q : -f * t * t / (2 * k); }
  [[nodiscard]] double dP(double t) const { return pos ? 0.0 : -f * t / k; }
  [[nodiscard]] double C(double t) const { return pos ? std::cosh(al * t) : 1.0; }
  [[nodiscard]] double dC(double t) const { return pos ? al * std::sinh(al * t) : 0.0; }
  [[nodiscard]] double S(double t) const { return pos ? std::sinh(al * t) : t; }
  [[nodiscard]] double dS(double t) const { return pos ? al * std::cosh(al * t) : 1.0; }
  [[nodiscard]] double val(double t) const { return P(t) + A * C(t) + B * S(t); }
  [[nodiscard]] double dval(double t) const { return dP(t) + A * dC(t) + B * dS(t); }
};

// Analytic solution of the test problem. t = x on [0, xi), t = 1 - x on (xi, 1].
// The four constants (A, B of both pieces) come from one condition at each end of
// [0, 1] (u = mu, w = M or the Robin condition of `boundaries`) and from the
// conjugation conditions: u and w = -k u' are continuous at xi.
struct Analytic
{
  double xi;
  Branch Left;
  Branch Right;

  Analytic(double xi_, const model_task1::Boundaries& boundaries, const TestConstants& c);

  double operator()(double x) const { return x < xi ? Left.val(x) : Right.val(1 - x); }
  [[nodiscard]] double flux_left() const { return -Left.k * Left.dval(xi); }       // w(xi-0)
  [[nodiscard]] double flux_right() const { return Right.k * Right.dval(1 - xi); } // w(xi+0)
  [[nodiscard]] double u_left() const { return Left.val(xi); }
  [[nodiscard]] double u_right() const { return Right.val(1 - xi); }

  // report section 2: the formulas with their coefficients and the checks
  void describe() const;
};

Analytic
analytic_solution(const Variant& variant);

// NOLINTEND(*-identifier-length)
} // namespace lab2
