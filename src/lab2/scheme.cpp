#include <cmath>

#include <thomas.hpp>

#include "scheme.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

Grid
makeGrid(int n)
{
  return Grid::fromSteps(0.0, 1.0, n);
}

namespace {

using model_task1::BoundaryConditions;
using model_task1::DirichletBoundary;
using model_task1::FluxBoundary;
using model_task1::overloaded;
using model_task1::RobinBoundary;

// kappa, mu of  y_end = kappa * y_neighbour + mu  for a half-cell row.
//   a_edge  : a_1 (left) or a_n (right);  Q = h*d_end/2;  F = h*phi_end/2
// balance of the half cell:  (a/h)(y_end - y_nb) + Q y_end -+ w = F
struct EndRow
{
  double kappa;
  double mu;
};

EndRow
end_row(const BoundaryConditions& condition, double a_edge, double h, double Q, double F, bool left)
{
  const double flow = a_edge / h;
  return std::visit(
    overloaded{
      [](const DirichletBoundary& bc) -> EndRow { return { .kappa = 0.0, .mu = bc.mu }; },
      [&](const FluxBoundary& bc) -> EndRow {
        const double c = flow + Q;
        return { .kappa = flow / c, .mu = (F + (left ? bc.M : -bc.M)) / c };
      },
      [&](const RobinBoundary& bc) -> EndRow {
        const double c = flow + Q + bc.gamma;
        return { .kappa = flow / c, .mu = (F + bc.gamma * bc.theta) / c };
      },
    },
    condition);
}

} // namespace

std::vector<double>
solve(const Problem& problem, const Grid& grid)
{
  const std::size_t steps = grid.steps();
  const std::size_t inner = steps - 1; // unknown nodes 1 .. n-1
  const double h = grid.step();
  const bool balance = problem.approximation == Approximation::Balance;

  // a_i, i = 1..n, on the cell [x_{i-1}, x_i]
  //   balance  : a_i = h / int dx/k   (hardcoded antiderivative, cell with xi is split)
  //   classical: a_i = k(x_{i-1/2})
  std::vector<double> a(steps + 1, 0.0);
  for (std::size_t i = 1; i <= steps; ++i) {
    if (balance) {
      const auto [x0, x1] = grid.region(i - 1);
      a.at(i) = h / problem.k.integral(x0, x1);
    } else {
      a.at(i) = problem.k(grid.supNode(i - 1));
    }
  }

  // d, phi at node i over its balance cell [xl, xr]
  //   balance  : (1/h) int over the cell (exact antiderivatives)
  //   classical: q(x_i), f(x_i); at xi itself the half-sum of the one-sided limits
  const auto coefficient = [&](const Piecewise& g, std::size_t i, double xl, double xr) {
    return balance ? g.integral(xl, xr) / h : g.at_node(grid.node(i));
  };

  // thomas::thomas: A_i y_{i-1} - C_i y_i + B_i y_{i+1} = -phi_i, i = 1..n-1;
  // y_0 = kappa1 y_1 + mu1, y_n = kappa2 y_{n-1} + mu2
  std::vector<double> lower(inner); // A_i
  std::vector<double> upper(inner); // B_i
  std::vector<double> diag(inner);  // C_i
  std::vector<double> phis(inner + 2);
  for (std::size_t i = 1; i <= inner; ++i) {
    const auto [xl, xr] = grid.supRegion(i - 1); // [x_{i-1/2}, x_{i+1/2}]
    const double d = coefficient(problem.q, i, xl, xr);
    phis.at(i) = coefficient(problem.f, i, xl, xr);
    lower.at(i - 1) = a.at(i) / (h * h);
    upper.at(i - 1) = a.at(i + 1) / (h * h);
    diag.at(i - 1) = lower.at(i - 1) + upper.at(i - 1) + d;
  }

  // end rows: half cells [x_0, x_{1/2}] and [x_{n-1/2}, x_n]
  const auto half = [&](const Piecewise& g, std::size_t i, double x0, double x1) {
    return balance ? g.integral(x0, x1) : 0.5 * h * g.at_node(grid.node(i));
  };
  const double xa = grid.node(0);
  const double xb = grid.node(steps);
  const double xa_half = grid.supNode(0);
  const double xb_half = grid.supNode(steps - 1);
  const EndRow left = end_row(problem.boundaries.left,
                              a.at(1),
                              h,
                              half(problem.q, 0, xa, xa_half),
                              half(problem.f, 0, xa, xa_half),
                              true);
  const EndRow right = end_row(problem.boundaries.right,
                               a.at(steps),
                               h,
                               half(problem.q, steps, xb_half, xb),
                               half(problem.f, steps, xb_half, xb),
                               false);
  phis.front() = left.mu;
  phis.back() = right.mu;
  return thomas::thomas(lower, upper, diag, phis, left.kappa, right.kappa);
}

std::vector<double>
sample(const std::function<double(double)>& u, const Grid& grid)
{
  std::vector<double> values(grid.nodes());
  for (std::size_t i = 0; i < values.size(); ++i)
    values.at(i) = u(grid.node(i));
  return values;
}

MaxDiff
testError(const Problem& test, const Analytic& exact, int n, std::vector<double>* numeric)
{
  const Grid grid = makeGrid(n);
  std::vector<double> v = solve(test, grid);
  MaxDiff worst;
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double diff = std::fabs(exact(grid.node(i)) - v.at(i));
    if (diff > worst.value)
      worst = { .value = diff, .node = i };
  }
  if (numeric != nullptr)
    *numeric = std::move(v);
  return worst;
}

MaxDiff
mainError(const Problem& problem, int n, std::vector<double>* coarse, std::vector<double>* fine)
{
  const Grid grid = makeGrid(n);
  std::vector<double> v = solve(problem, grid);
  const std::vector<double> v2 = solve(problem, grid.refined(2));
  MaxDiff worst;
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double diff = std::fabs(v.at(i) - v2.at(2 * i));
    if (diff > worst.value)
      worst = { .value = diff, .node = i };
  }
  if (coarse != nullptr)
    *coarse = std::move(v);
  if (fine != nullptr) {
    fine->resize(grid.nodes());
    for (std::size_t i = 0; i < fine->size(); ++i)
      fine->at(i) = v2.at(2 * i);
  }
  return worst;
}

// NOLINTEND(*-identifier-length)
} // namespace lab2
