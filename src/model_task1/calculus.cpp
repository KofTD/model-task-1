#include <ranges>

#include "calculus.hpp"

namespace model_task1 {

// NOLINTBEGIN(*-identifier-length)
double
gauss3(const std::function<double(double)>& g, double x0, double x1)
{
  static constexpr std::array<double, 3> t = { -0.7745966692414834, 0.0, 0.7745966692414834 };
  static constexpr std::array<double, 3> w = { 5.0 / 9, 8.0 / 9, 5.0 / 9 };
  double const c = 0.5 * (x0 + x1);
  double const r = 0.5 * (x1 - x0);
  double s = 0;
  for (auto&& [w_val, t_val] : std::views::zip(w, t))
    s += w_val * g(c + r * t_val);
  return s * r;
}
// NOLINTEND(*-identifier-length)

} // namespace model_task1
