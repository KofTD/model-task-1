#include <utility>

#include "study.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

Found
findN(const std::function<double(int)>& error, double eps, int n0)
{
  for (int n = n0;; n *= 2) {
    const double current = error(n);
    if (current <= eps || std::cmp_greater_equal(n, MAX_N))
      return { .n = n, .reached = current <= eps };
  }
}

const std::vector<int>&
wide_range_grids()
{
  static const std::vector<int> ns = {
    10,   20,    50,    80,    100,   200,    500,    800,    1000,   2000,    5000,
    8000, 10000, 20000, 50000, 80000, 100000, 200000, 500000, 800000, 1000000,
  };
  return ns;
}

// NOLINTEND(*-identifier-length)
} // namespace lab2
