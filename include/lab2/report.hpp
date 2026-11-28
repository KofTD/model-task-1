#pragma once

#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "variants.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

struct Options
{
  Variant variant;
  std::string out_dir;
  bool fast; // table 6 only up to n = 1e5
};

// usage: part-N <variant 1..10> [out_dir = out] [fast]
// Prints the usage and returns nothing on bad arguments; creates out_dir.
std::optional<Options>
parseOptions(std::span<char*> argv);

// variant, test constants, warning when k(x) vanishes at an end of [0, 1]
void
printVariantHeader(const Variant& variant);

// Tables 2 and 3 on the screen: about 10 rows, both boundary nodes always shown.
// Columns: node, x_i, a_i, b_i, a_i - b_i.
void
printTable(std::string_view col_a,
           std::string_view col_b,
           std::string_view col_diff,
           const std::vector<double>& a,
           const std::vector<double>& b);

// i, x_i, a_i, b_i, a_i - b_i for every node
void
writeCsv(const std::string& path,
         std::string_view header,
         const std::vector<double>& a,
         const std::vector<double>& b);

// where xi sits relative to the grid (for report sections 4 and 5)
void
describeDiscontinuity(std::string_view tag, int n, double xi);

// NOLINTEND(*-identifier-length)
} // namespace lab2
