// Part 3 (assignment IV; report section 9): order check, tables 4 and 5.
// For 5 grids prints eps1 (test problem) and eps2 (main problem), the ratio of
// consecutive values, and the observed order p = log(eps_prev/eps) / log(n/n_prev).
// For a second-order scheme p should be about 2.
//
// usage: part-3 <variant 1..10>
#include <functional>
#include <print>
#include <string_view>
#include <vector>

#include "analytic.hpp"
#include "report.hpp"
#include "scheme.hpp"
#include "study.hpp"

namespace {

void
printOrderTable(int table,
                std::string_view title,
                std::string_view column,
                const std::vector<int>& ns,
                const std::function<double(int)>& error)
{
  std::println("\n---- {}: проверка порядка (таблица {}) ----", title, table);
  std::println(
    "{:>8} {:>14} {:>12} {:>12} {:>9}", "n", column, "eps_prev/eps", "(n/n_prev)^2", "порядок");
  double prev = 0;
  double sum_p = 0;
  int prev_n = 0;
  int count = 0;
  for (const int n : ns) {
    const double e = error(n);
    if (count == 0 && prev == 0) {
      std::println("{:8} {:14.6e} {:>12} {:>12} {:>9}", n, e, "---", "---", "---");
    } else {
      const double growth = static_cast<double>(n) / prev_n;
      const double p = std::log(prev / e) / std::log(growth);
      std::println("{:8} {:14.6e} {:12.4f} {:12.4f} {:9.4f}", n, e, prev / e, growth * growth, p);
      sum_p += p;
      ++count;
    }
    prev = e;
    prev_n = n;
  }
  std::println("Порядок (среднее по строкам) = {:.4f}", sum_p / count);
}

} // namespace

int
main(int argc, char* argv[])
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
  const std::vector<int> ns = lab2::orderCheckGrids(var.xi);
  printOrderTable(
    4, "Тестовая задача", "eps1", ns, [&](int n) { return lab2::testError(test, exact, n).value; });
  printOrderTable(
    5, "Основная задача", "eps2", ns, [&](int n) { return lab2::mainError(problem, n).value; });
  return 0;
}
