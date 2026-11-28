#pragma once

#include <cstddef>
#include <functional>
#include <vector>

#include <grid.hpp>

#include "analytic.hpp"
#include "variants.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

using Grid = grid::UniformGrid<double>;

// Uniform grid on [0, 1] with n steps (n + 1 nodes).
Grid
makeGrid(int n);

// Balance-method scheme with the Thomas algorithm: values v_i at the nodes of `grid`.
//   a_i   = [ (1/h) int_{x_{i-1}}^{x_i} dx/k ]^{-1}
//   d_i   = (1/h) int_{x_{i-1/2}}^{x_{i+1/2}} q dx
//   phi_i = (1/h) int_{x_{i-1/2}}^{x_{i+1/2}} f dx
//   A_i v_{i-1} - C_i v_i + B_i v_{i+1} = -phi_i,
//   A_i = a_i/h^2,  B_i = a_{i+1}/h^2,  C_i = A_i + B_i + d_i
std::vector<double>
solve(const Problem& problem, const Grid& grid);

// u(x_i) at the nodes
std::vector<double>
sample(const std::function<double(double)>& u, const Grid& grid);

// max_i |a_i - b_i| and the node where it is attained
struct MaxDiff
{
  double value = 0;
  std::size_t node = 0;
};

// eps1 = max |u(x_i) - v(x_i)| for the test problem on n steps; `numeric` gets v.
MaxDiff
testError(const Problem& test,
          const Analytic& exact,
          int n,
          std::vector<double>* numeric = nullptr);

// eps2 = max |v(x_i) - v2(x_2i)| for the main problem: v on n steps, v2 on 2n steps
// (every node of the first grid is a node of the second one).
// `coarse` gets v, `fine` gets v2 at the common nodes.
MaxDiff
mainError(const Problem& problem,
          int n,
          std::vector<double>* coarse = nullptr,
          std::vector<double>* fine = nullptr);

// NOLINTEND(*-identifier-length)
} // namespace lab2
