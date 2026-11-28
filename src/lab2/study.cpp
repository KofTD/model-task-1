#include <algorithm>
#include <cmath>
#include <cstdlib>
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

std::vector<int>
orderCheckGrids(double xi)
{
  const auto frac = [](double t) { return t - std::floor(t); };
  const auto cdist = [](double a, double b) {
    const double d = std::fabs(a - b);
    return std::min(d, 1 - d);
  };
  std::vector<int> ns{ 40 };
  for (unsigned k = 1; k < 5; ++k) {
    const unsigned nominal = 40U << k;
    double best_score = 1e9;
    unsigned best = nominal;
    // closest xi-position first, then closest to the nominal n
    for (int d = -static_cast<int>(nominal) / 4; std::cmp_less_equal(d, nominal / 4); ++d) {
      const double score =
        cdist(frac((nominal + d) * xi), frac(40 * xi)) + 0.02 * std::abs(d) / nominal;
      if (score < best_score) {
        best_score = score;
        best = nominal + d;
      }
    }
    ns.push_back(best);
  }
  return ns;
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
