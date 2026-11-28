// Part 2 (assignment II; report sections 5, 8): the main problem.
//   - balance scheme + Thomas algorithm on n and on 2n steps,
//   - first n in 10, 20, 40, ... with eps2 = max |v(x_i) - v2(x_2i)| <= 0.5e-6,
//   - the inquiry and table 3 (+ main_table.csv for plot.py).
//
// usage: part-2 <variant 1..10> [out_dir = out]
#include <print>
#include <vector>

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
  const lab2::Problem problem = lab2::mainProblem(var);

  lab2::printVariantHeader(var);

  const auto [n, reached] =
    lab2::findN([&](int steps) { return lab2::mainError(problem, steps).value; });
  std::vector<double> coarse;
  std::vector<double> fine;
  const lab2::MaxDiff worst = lab2::mainError(problem, n, &coarse, &fine);
  const lab2::Grid grid = lab2::makeGrid(n);

  std::println("---- Основная задача ----\n"
               "для решения задачи использована равномерная сетка с числом разбиений n = {};\n"
               "задача должна быть решена с заданной точностью eps = 0.5e-6;\n"
               "задача решена с точностью eps2 = {:.6e}{};\n"
               "максимальная разность численных решений в общих узлах сетки наблюдается в точке "
               "x = {:.8f}\n",
               n,
               worst.value,
               reached ? "" : "  (!!! заданная точность НЕ достигнута)",
               grid.node(worst.node));
  lab2::printTable("v(x_i)", "v2(x_2i)", "v-v2", coarse, fine);
  lab2::writeCsv(options->out_dir + "/main_table.csv", "i,x,v,v2,diff", coarse, fine);
  lab2::describeDiscontinuity("основная", n, var.xi);
  return 0;
}
