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
endRow(const BoundaryConditions& condition, double edge, double h, double Q, double F, bool left)
{
  const double flow = edge / h;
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

// Classical approximation of the boundary condition (first order, no half cell):
//   left : u'(a) ~ (v_1 - v_0)/h,  k = k(a)
//   right: u'(b) ~ (v_n - v_{n-1})/h,  k = k(b)
// with w = -k u':  flux   w = M              Robin  w = -gamma (u - theta) on the left,
//                                                   w = -gamma (theta - u) on the right.
EndRow
endRowClassic(const BoundaryConditions& condition, double k_end, double h, bool left)
{
  const double flow = k_end / h;
  return std::visit(
    overloaded{
      [](const DirichletBoundary& bc) -> EndRow { return { .kappa = 0.0, .mu = bc.mu }; },
      // left: -k (v_1 - v_0)/h = M -> v_0 = v_1 + M h / k;  right: v_n = v_{n-1} - M h / k
      [&](const FluxBoundary& bc) -> EndRow {
        return { .kappa = 1.0, .mu = (left ? bc.M : -bc.M) / flow };
      },
      // k (v_1 - v_0)/h = gamma (v_0 - theta)  (and the mirrored one on the right)
      [&](const RobinBoundary& bc) -> EndRow {
        const double c = flow + bc.gamma;
        return { .kappa = flow / c, .mu = bc.gamma * bc.theta / c };
      },
    },
    condition);
}

} // namespace

// Interior of the scheme is always the balance one, with exact (hardcoded) integrals:
//   a_i   = h / int_{x_{i-1}}^{x_i} dx/k
//   d_i   = (1/h) int_{x_{i-1/2}}^{x_{i+1/2}} q dx,  phi_i = (1/h) int ... f dx
// Only the boundary rows depend on problem.approximation:
//   Balance   : half cell [x_0, x_{1/2}] (or [x_{n-1/2}, x_n]) with exact integrals
//   Classical : finite-difference approximation of the boundary condition
std::vector<double>
solve(const Problem& problem, const Grid& grid)
{
  const std::size_t steps = grid.steps();
  const std::size_t inner = steps - 1; // unknown nodes 1 .. n-1
  const double h = grid.step();

  std::vector<double> a(steps + 1, 0.0);
  for (std::size_t i = 1; i <= steps; ++i) {
    const auto [x0, x1] = grid.region(i - 1);
    a.at(i) = h / problem.k.integral(x0, x1);
  }

  // thomas::thomas: A_i y_{i-1} - C_i y_i + B_i y_{i+1} = -phi_i, i = 1..n-1;
  // y_0 = kappa1 y_1 + mu1, y_n = kappa2 y_{n-1} + mu2
  std::vector<double> lower(inner); // A_i
  std::vector<double> upper(inner); // B_i
  std::vector<double> diag(inner);  // C_i
  std::vector<double> phis(inner + 2);
  for (std::size_t i = 1; i <= inner; ++i) {
    const auto [xl, xr] = grid.supRegion(i - 1); // [x_{i-1/2}, x_{i+1/2}]
    const double d = problem.q.integral(xl, xr) / h;
    phis.at(i) = problem.f.integral(xl, xr) / h;
    lower.at(i - 1) = a.at(i) / (h * h);
    upper.at(i - 1) = a.at(i + 1) / (h * h);
    diag.at(i - 1) = lower.at(i - 1) + upper.at(i - 1) + d;
  }

  EndRow left{};
  EndRow right{};
  if (problem.approximation == Approximation::Balance) {
    const double xa = grid.node(0);
    const double xb = grid.node(steps);
    const double xa_half = grid.supNode(0);
    const double xb_half = grid.supNode(steps - 1);
    left = endRow(problem.boundaries.left,
                  a.at(1),
                  h,
                  problem.q.integral(xa, xa_half),
                  problem.f.integral(xa, xa_half),
                  true);
    right = endRow(problem.boundaries.right,
                   a.at(steps),
                   h,
                   problem.q.integral(xb_half, xb),
                   problem.f.integral(xb_half, xb),
                   false);
  } else {
    left = endRowClassic(problem.boundaries.left, problem.k(grid.node(0)), h, true);
    right = endRowClassic(problem.boundaries.right, problem.k(grid.node(steps)), h, false);
  }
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
