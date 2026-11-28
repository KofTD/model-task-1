#pragma once

#include "boundaries.hpp"
#include <functional>

namespace model_task1 {
// NOLINTBEGIN(*-identifier-length)
struct Functions
{
  std::function<double(double)> k;
  std::function<double(double)> q;
  std::function<double(double)> f;

  static Functions make(std::function<double(double)>&& k,
                        std::function<double(double)>&& q,
                        std::function<double(double)>&& f);
  static Functions make(std::function<double(double)> const& k,
                        std::function<double(double)> const& q,
                        std::function<double(double)> const& f);
};

std::vector<double>
solve_bvp(const Functions& functions, double a, double b, int N, const Boundaries& boundaries);
// NOLINTEND(*-identifier-length)
} // namespace model_task1
