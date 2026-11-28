#pragma once

#include <functional>
#include <vector>

namespace lab2 {

inline constexpr double EPS = 0.5e-6;        // required error / accuracy
inline constexpr unsigned MAX_N = 1U << 20U; // the doubling search never goes beyond this

struct Found
{
  int n;
  bool reached; // error(n) <= eps
};

// First n in n0, 2 n0, 4 n0, ... with error(n) <= eps (or MAX_N if there is none).
Found
findN(const std::function<double(int)>& error, double eps = EPS, int n0 = 10);

// n for the order check (tables 4, 5): 5 grids, about doubling from n = 40. If xi
// is not a node, the error constant depends on where xi sits inside its cell, so
// n is tuned to keep frac(n * xi) fixed; for a nodal xi this is exactly 40, 80, ...
std::vector<int>
orderCheckGrids(double xi);

// n of table 6
const std::vector<int>&
wide_range_grids();

} // namespace lab2
