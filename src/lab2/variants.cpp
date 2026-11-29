#include <algorithm>
#include <cmath>
#include <numbers>

#include "variants.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

using model_task1::Boundaries;
using model_task1::DirichletBoundary;
using model_task1::FluxBoundary;
using model_task1::RobinBoundary;

double
Piecewise::at_node(double x) const
{
  double constexpr tolerance = 1e-12;
  double constexpr half = 0.5;
  if (std::fabs(x - xi) < tolerance)
    return half * (left.value(xi) + right.value(xi));
  return (*this)(x);
}

double
Piecewise::integral(double x0, double x1) const
{
  if (x1 <= xi)
    return left.primitive(x1) - left.primitive(x0);
  if (x0 >= xi)
    return right.primitive(x1) - right.primitive(x0);
  return (left.primitive(xi) - left.primitive(x0)) + (right.primitive(x1) - right.primitive(xi));
}

const std::vector<Variant>&
variants()
{
  static constexpr double PI = std::numbers::pi;
  static constexpr double XI = 0.5;
  static constexpr double half = 0.5;
  static constexpr double two = 2.0;

#define FN(expression) []([[maybe_unused]] double x) { return (expression); }

  // Variant 6 (table 1). Every integral that the schemes need is hardcoded here:
  //   k1 = e^{-x} sqrt(e) = e^{1/2 - x}   int dx/k1 = e^{x - 1/2}
  //   k2 = 1                              int dx/k2 = x
  //   q1 = 2                              int q1 dx = 2x
  //   q2 = sin(pi x)                      int q2 dx = -cos(pi x) / pi
  //   f1 = cos(pi x)                      int f1 dx = sin(pi x) / pi
  //   f2 = e^x / sqrt(e) = e^{x - 1/2}    int f2 dx = e^{x - 1/2}
  // Boundary conditions (w = -k u'):
  //   main : w(0) = -2 (u(0) - 1)  [Robin, k(0) = sqrt(e)],   u(1) = 2
  //   test : w(0) = 1              [flux,  k(0) = 1],         u(1) = 1

  static const std::vector<Variant> table = {
    {
      .id = 6,
      .xi = XI,
      .k = Piecewise(XI,
                     {
                       .value = FN(std::exp(half - x)),
                       .primitive = FN(std::exp(x - half)), // integral -1/k(x)
                     },
                     {
                       .value = FN(1.0),
                       .primitive = FN(x),
                     }),
      .q = Piecewise(XI,
                     {
                       .value = FN(two),
                       .primitive = FN(two * x),
                     },
                     {
                       .value = FN(std::sin(PI * x)),
                       .primitive = FN(-std::cos(PI * x) / PI),
                     }),
      .f = Piecewise(XI,
                     {
                       .value = FN(std::cos(PI * x)),
                       .primitive = FN(std::sin(PI * x) / PI),
                     },
                     {
                       .value = FN(std::exp(x - half)),
                       .primitive = FN(std::exp(x - half)),
                     }),
      // limits at xi = 1/2: k1 = e^0, q2 = sin(pi/2), f1 = cos(pi/2), f2 = e^0
      .test = { .k1 = 1.0, .k2 = 1.0, .q1 = 2.0, .q2 = 1.0, .f1 = 0.0, .f2 = 1.0 },
      .main_boundaries =
        Boundaries::make(RobinBoundary::make(2.0, 1.0), DirichletBoundary::make(2.0)),
      .test_boundaries = Boundaries::make(FluxBoundary::make(0.0), DirichletBoundary::make(1.0)),
    },
  };
#undef FN
  return table;
}

std::optional<Variant>
findVariant(int id)
{
  const auto& table = variants();
  const auto found = std::ranges::find(table, id, &Variant::id);
  return found == table.end() ? std::nullopt : std::make_optional(*found);
}

Problem
mainProblem(const Variant& variant)
{
  return {
    .k = variant.k,
    .q = variant.q,
    .f = variant.f,
    .boundaries = variant.main_boundaries,
    .approximation = Approximation::Balance,
  };
}

TestConstants
testConstants(const Variant& variant)
{
  return variant.test;
}

namespace {
// constant c on one side; for k the primitive is that of 1/k
Piece
constantPiece(double c, bool for_conductivity)
{
  return {
    .value = [c](double) { return c; },
    .primitive = for_conductivity ? Func([c](double x) { return x / c; })
                                  : Func([c](double x) { return c * x; }),
  };
}
} // namespace

Problem
testProblem(const Variant& variant)
{
  const TestConstants& c = variant.test;
  const double xi = variant.xi;
  return {
    .k = Piecewise(xi, constantPiece(c.k1, true), constantPiece(c.k2, true)),
    .q = Piecewise(xi, constantPiece(c.q1, false), constantPiece(c.q2, false)),
    .f = Piecewise(xi, constantPiece(c.f1, false), constantPiece(c.f2, false)),
    .boundaries = variant.test_boundaries,
    .approximation = Approximation::Classical,
  };
}

// NOLINTEND(*-identifier-length)
} // namespace lab2
