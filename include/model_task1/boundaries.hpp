#pragma once

#include <variant>
namespace model_task1 {

struct DirichletBoundary
{
  double mu = 0;
  // NOLINTNEXTLINE(*-identifier-length)
  static DirichletBoundary make(double mu);
};

struct FluxBoundary
{
  double M = 0;
  // NOLINTNEXTLINE(*-identifier-length)
  static FluxBoundary make(double M);
};

struct RobinBoundary
{
  double gamma = 0;
  double theta = 0;
  static RobinBoundary make(double gamma, double theta);
};

using BoundaryConditions = std::variant<DirichletBoundary, FluxBoundary, RobinBoundary>;

template<class... Ts>
struct overloaded : Ts...
{
  using Ts::operator()...;
};

struct Boundaries
{
  BoundaryConditions left;
  BoundaryConditions right;

  static Boundaries make(BoundaryConditions left, BoundaryConditions right);
};

} // namespace model_task1
