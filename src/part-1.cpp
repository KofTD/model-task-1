// Part 1 (assignment I; report sections 2, 4, 7): the test problem.
//   - analytic solution (u and w continuous at xi),
//   - balance scheme + Thomas algorithm,
//   - first n in 10, 20, 40, ... with eps1 = max |u(x_i) - v(x_i)| <= 0.5e-6,
//   - the inquiry and table 2 (+ test_table.csv for plot.py).
//
// usage: part-1 <variant 1..10> [out_dir = out]
#include <print>
#include <vector>

#include "analytic.hpp"
#include "report.hpp"
#include "scheme.hpp"
#include "study.hpp"

int
main(int argc, char* argv[])
{
  std::span<char*> const args(argv, argc);
  const auto options = lab2::parseOptions(args);
  if (!options)
    return 1;
  const lab2::Variant& var = options->variant;
  const lab2::Problem test = lab2::testProblem(var);
  const lab2::Analytic exact = lab2::analytic_solution(var);

  lab2::printVariantHeader(var);
  exact.describe();

  const auto [n, reached] =
    lab2::findN([&](int steps) { return lab2::testError(test, exact, steps).value; });
  std::vector<double> numeric;
  const lab2::MaxDiff worst = lab2::testError(test, exact, n, &numeric);
  const lab2::Grid grid = lab2::makeGrid(n);
  const std::vector<double> analytic = lab2::sample(exact, grid);

  std::println("\n---- Тестовая задача ----\n"
               "для решения задачи использована равномерная сетка с числом разбиений n = {};\n"
               "задача должна быть решена с погрешностью не более eps = 0.5e-6;\n"
               "задача решена с погрешностью eps1 = {:.6e}{};\n"
               "максимальное отклонение аналитического и численного решений наблюдается в точке "
               "x = {:.8f}\n",
               n,
               worst.value,
               reached ? "" : "  (!!! заданная погрешность НЕ достигнута)",
               grid.node(worst.node));
  lab2::printTable("u(x_i)", "v(x_i)", "u-v", analytic, numeric);
  lab2::writeCsv(options->out_dir + "/test_table.csv", "i,x,u,v,diff", analytic, numeric);
  lab2::describeDiscontinuity("тест", n, var.xi);
  return 0;
}
