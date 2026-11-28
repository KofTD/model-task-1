// Part 4 (assignment V; report section 10): error and accuracy in a wide range of n.
// Table 6: eps1, eps2, lg n, -lg eps1, -lg eps2 for n = 10 ... 1 000 000
// (+ wide.csv for plot.py). The error falls like h^2 until round-off takes over.
//
// usage: part-4 <variant 1..10> [out_dir = out] [fast]     ("fast": n only up to 1e5)
#include <cmath>
#include <cstdio>
#include <fstream>
#include <print>

#include "analytic.hpp"
#include "report.hpp"
#include "scheme.hpp"
#include "study.hpp"

int
main(int argc, char** argv)
{
  std::span<char*> const args(argv, argc);
  const auto options = lab2::parseOptions(args);
  if (!options)
    return 1;
  const lab2::Variant& var = options->variant;
  const lab2::Problem test = lab2::testProblem(var);
  const lab2::Problem problem = lab2::mainProblem(var);
  const lab2::Analytic exact = lab2::analytic_solution(var);

  lab2::printVariantHeader(var);
  std::println("---- Таблица 6: широкий диапазон n ----");
  std::println(
    "{:>9} {:>14} {:>14} {:>7} {:>10} {:>10}", "n", "eps1", "eps2", "lg n", "-lg eps1", "-lg eps2");

  std::ofstream csv(options->out_dir + "/wide.csv");
  std::println(csv, "n,eps1,eps2,lgn,mlg_eps1,mlg_eps2");
  for (const int n : lab2::wide_range_grids()) {
    if (options->fast && n > 100000)
      break;
    const double eps1 = lab2::testError(test, exact, n).value;
    const double eps2 = lab2::mainError(problem, n).value;
    std::println("{:9} {:14.6e} {:14.6e} {:7.3f} {:10.4f} {:10.4f}",
                 n,
                 eps1,
                 eps2,
                 std::log10(n),
                 -std::log10(eps1),
                 -std::log10(eps2));
    std::fflush(stdout); // the largest n take a while; show the rows as they come
    std::println(csv,
                 "{},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g}",
                 n,
                 eps1,
                 eps2,
                 std::log10(n),
                 -std::log10(eps1),
                 -std::log10(eps2));
  }
  std::println("\nCSV для графиков: {}/{{test_table,main_table,wide}}.csv  (python3 plot.py {})",
               options->out_dir,
               options->out_dir);
  return 0;
}
