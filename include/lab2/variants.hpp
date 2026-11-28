#pragma once

#include <cstdint>
#include <functional>
#include <optional>
#include <utility>
#include <vector>

#include "boundaries.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

using Func = std::function<double(double)>;

// One formula g(x) together with its hardcoded antiderivative G(x).
struct Piece
{
  Func value;
  Func primitive;
};

// g(x) = left(x) on [0, xi),  right(x) on (xi, 1].
// primitive: G' = g for q and f, but G' = 1 / g for k (that is what a_i needs).
class Piecewise
{
  double xi{};
  Piece left;
  Piece right;

public:
  Piecewise(double xi, Piece left, Piece right)
    : xi(xi)
    , left(std::move(left))
    , right(std::move(right))
  {
  }

  double operator()(double x) const { return x < xi ? left.value(x) : right.value(x); }
  // value at a grid node: at x = xi itself the half-sum of the one-sided limits
  [[nodiscard]] double at_node(double x) const;
  // exact integral of g (of 1/g for k) over [x0, x1], split at xi: no quadrature
  [[nodiscard]] double integral(double x0, double x1) const;
};

// Constants of the test problem: one-sided limits of the coefficients at xi.
struct TestConstants
{
  double k1;
  double k2;
  double q1;
  double q2;
  double f1;
  double f2;
};

// d/dx( k du/dx ) - q u = -f on (0, 1), w = -k du/dx, conditions of the variant.
struct Variant
{
  int id{};
  double xi{};
  Piecewise k;
  Piecewise q;
  Piecewise f;
  TestConstants test{};
  model_task1::Boundaries main_boundaries;
  model_task1::Boundaries test_boundaries;
};

enum class Approximation : std::int8_t
{
  Classical, // a_i = k(x_{i-1/2}), d_i = q(x_i), phi_i = f(x_i)
  Balance,   // a_i, d_i, phi_i from exact integrals over the cells
};

// The coefficients are already glued together at xi.
struct Problem
{
  Piecewise k;
  Piecewise q;
  Piecewise f;
  model_task1::Boundaries boundaries;
  Approximation approximation = Approximation::Classical;
};

const std::vector<Variant>&
variants();

// nullptr when there is no such variant
std::optional<Variant>
findVariant(int id);

// balance method
Problem
mainProblem(const Variant& variant);

// piecewise-constant coefficients (the test constants), classical approximation
Problem
testProblem(const Variant& variant);

TestConstants
testConstants(const Variant& variant);

// NOLINTEND(*-identifier-length)
} // namespace lab2
