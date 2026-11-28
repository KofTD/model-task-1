#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <print>

#include "report.hpp"

namespace lab2 {
// NOLINTBEGIN(*-identifier-length)

std::optional<Options>
parseOptions(std::span<char*> argv)
{
  auto const argc = argv.size();
  const auto usage = [&] {
    std::println(stderr,
                 "usage: {} <variant 1..{}> [out_dir = out] [fast]",
                 argc > 0 ? argv.at(0) : "part",
                 variants().size());
  };
  int id = 6;
  if (argc > 1) {
    auto const argv1 = std::string(argv.at(1));
    try {
      id = std::stoi(argv1);
    } catch (...) {
      usage();
      return std::nullopt;
    }
  }
  auto variant = findVariant(id);
  if (!variant) {
    usage();
    return std::nullopt;
  }
  Options options{
    .variant = std::move(variant.value()),
    .out_dir = argc > 2 ? argv.at(2) : "out",
    .fast = argc > 3 && std::string_view(argv.at(3)) == "fast",
  };
  std::filesystem::create_directories(options.out_dir);
  return options;
}

void
printVariantHeader(const Variant& variant)
{
  const TestConstants c = testConstants(variant);
  std::println("==== Вариант {}: xi = {:.15g} ====", variant.id, variant.xi);
  std::println("Тестовая задача: k1*={:.15g} k2*={:.15g} q1*={:.15g} q2*={:.15g} f1*={:.15g} "
               "f2*={:.15g}\n",
               c.k1,
               c.k2,
               c.q1,
               c.q2,
               c.f1,
               c.f2);
}

void
printTable(std::string_view col_a,
           std::string_view col_b,
           std::string_view col_diff,
           const std::vector<double>& a,
           const std::vector<double>& b)
{
  const std::size_t n = a.size() - 1;
  const std::size_t stride = std::max<std::size_t>(1, n / 10);
  std::println("{:>6} {:>12} {:>16} {:>16} {:>13}", "node", "x_i", col_a, col_b, col_diff);
  const auto row = [&](std::size_t i) {
    std::println("{:6} {:12.8f} {:16.10f} {:16.10f} {:+13.3e}",
                 i,
                 static_cast<double>(i) / static_cast<double>(n),
                 a[i],
                 b[i],
                 a[i] - b[i]);
  };
  for (std::size_t i = 0; i <= n; i += stride)
    row(i);
  if (n % stride != 0)
    row(n);
  std::println("(выведен каждый {}-й узел; оба граничных узла показаны; полная таблица в CSV)",
               stride);
}

void
writeCsv(const std::string& path,
         std::string_view header,
         const std::vector<double>& a,
         const std::vector<double>& b)
{
  std::ofstream file(path);
  if (!file) {
    std::println(stderr, "cannot open {}", path);
    return;
  }
  const std::size_t n = a.size() - 1;
  std::println(file, "{}", header);
  for (std::size_t i = 0; i <= n; ++i)
    std::println(file,
                 "{},{:.17g},{:.17g},{:.17g},{:.17g}",
                 i,
                 static_cast<double>(i) / static_cast<double>(n),
                 a[i],
                 b[i],
                 a[i] - b[i]);
}

void
describeDiscontinuity(std::string_view tag, int n, double xi)
{
  const double h = 1.0 / n;
  const double s = xi / h;
  const int j = static_cast<int>(std::lround(s));    // nearest node
  const int m = static_cast<int>(std::floor(s)) + 1; // x_{m-1} <= xi < x_m
  if (std::fabs(s - j) < 1e-9)
    std::println(
      "\n[{}, n={}] xi = {:.10f} совпадает с узлом x_{}: a_{} (k1) и a_{} (k2) без "
      "расщепления;\n"
      "   d_{}, phi_{} считаются с разрывом: [x_{}-h/2, xi] -> q1,f1 и [xi, x_{}+h/2] -> "
      "q2,f2",
      tag,
      n,
      xi,
      j,
      j,
      j + 1,
      j,
      j,
      j,
      j);
  else if (std::fabs(s - std::floor(s) - 0.5) < 1e-9)
    std::println("\n[{}, n={}] xi = {:.10f} совпадает со вспомогательным узлом x_{}+1/2: a_{} "
                 "считается с разрывом;\n"
                 "   d_i, phi_i без разрыва внутри ячеек баланса (xi на их границе)",
                 tag,
                 n,
                 xi,
                 m - 1,
                 m);
  else
    std::println("\n[{}, n={}] xi лежит внутри ячейки [x_{}, x_{}] = [{:.8f}, {:.8f}]: a_{} "
                 "считается с разрывом;\n"
                 "   xi также внутри ячейки баланса узла j={}: d_{}, phi_{} считаются с разрывом",
                 tag,
                 n,
                 m - 1,
                 m,
                 (m - 1) * h,
                 m * h,
                 m,
                 j,
                 j,
                 j);
}

// NOLINTEND(*-identifier-length)
} // namespace lab2
