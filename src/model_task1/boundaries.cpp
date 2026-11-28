#include "boundaries.hpp"

namespace model_task1 {
DirichletBoundary
// NOLINTNEXTLINE(*-identifier-length)
DirichletBoundary::make(double mu)
{
  return { .mu = mu };
}

FluxBoundary
// NOLINTNEXTLINE(*-identifier-length)
FluxBoundary::make(double M)
{
  return { .M = M };
}

RobinBoundary
RobinBoundary::make(double gamma, double theta)
{
  return { .gamma = gamma, .theta = theta };
}

Boundaries
Boundaries::make(BoundaryConditions left, BoundaryConditions right)
{
  return {
    .left = left,
    .right = right,
  };
}
} // namespace model_task1
