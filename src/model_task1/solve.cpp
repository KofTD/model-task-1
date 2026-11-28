#include <stdexcept>

#include <thomas.hpp>

#include "calculus.hpp"
#include "solve.hpp"

namespace model_task1 {
// NOLINTBEGIN(*-identifier-length)
Functions
Functions::make(std::function<double(double)>&& k,
                std::function<double(double)>&& q,
                std::function<double(double)>&& f)
{
  return {
    .k = std::move(k),
    .q = std::move(q),
    .f = std::move(f),
  };
}
Functions
Functions::make(std::function<double(double)> const& k,
                std::function<double(double)> const& q,
                std::function<double(double)> const& f)
{
  return {
    .k = k,
    .q = q,
    .f = f,
  };
}

std::vector<double>
solve_bvp(const Functions& functions, double a, double b, int N, const Boundaries& boundaries)
{
  if (N < 2)
    throw std::invalid_argument("N must be >= 2");
  const double h = (b - a) / N;
  auto const x = [&](int i) { return a + i * h; };

  // a_i = [ (1/h) * int_{x_{i-1}}^{x_i} dx/k ]^{-1},  i = 1..N
  std::vector<double> A(N + 1, 0.0);
  std::function<double(double)> const invk = [&](double s) { return 1.0 / functions.k(s); };
  for (int i = 1; i <= N; ++i)
    A.at(i) = h / gauss3(invk, x(i - 1), x(i));

  std::vector<double> lo(N + 1, 0);
  std::vector<double> di(N + 1, 0);
  std::vector<double> up(N + 1, 0);
  std::vector<double> rhs(N + 1, 0);

  // interior: -(A[i+1](u[i+1]-u[i]) - A[i](u[i]-u[i-1]))/h + h*d_i*u_i =
  // h*phi_i
  for (int i = 1; i < N; ++i) {
    double const Q = gauss3(functions.q, x(i) - h / 2, x(i) + h / 2); // = h * d_i
    double const F = gauss3(functions.f, x(i) - h / 2, x(i) + h / 2); // = h * phi_i
    lo.at(i) = -A.at(i) / h;
    up.at(i) = -A.at(i + 1) / h;
    di.at(i) = (A.at(i) + A.at(i + 1)) / h + Q;
    rhs.at(i) = F;
  }

  // left boundary, half cell [a, a+h/2]:
  //   A1/h*(u0-u1) + Qh*u0 - w(a) = Fh
  {
    double Q = gauss3(functions.q, a, a + h / 2);
    double F = gauss3(functions.f, a, a + h / 2);
    std::visit(overloaded{
                 [&](const DirichletBoundary& bc) {
                   di.front() = 1;
                   up.front() = 0;
                   rhs.front() = bc.mu;
                 },
                 [&](const FluxBoundary& bc) {
                   di.front() = A.at(1) / h + Q;
                   up.front() = -A.at(1) / h;
                   rhs.front() = F + bc.M;
                 },
                 [&](const RobinBoundary& bc) {
                   di.front() = A.at(1) / h + Q + bc.gamma;
                   up.front() = -A.at(1) / h;
                   rhs.front() = F + bc.gamma * bc.theta;
                 },
               },
               boundaries.left);
  }
  // right boundary, half cell [b-h/2, b]:
  //   A_N/h*(u_N-u_{N-1}) + Qh*u_N + w(b) = Fh
  {
    double Q = gauss3(functions.q, b - h / 2, b);
    double F = gauss3(functions.f, b - h / 2, b);
    std::visit(overloaded{
                 [&](const DirichletBoundary& bc) {
                   di.at(N) = 1;
                   lo.at(N) = 0;
                   rhs.at(N) = bc.mu;
                 },
                 [&](const FluxBoundary& bc) {
                   di.at(N) = A.at(N) / h + Q;
                   lo.at(N) = -A.at(N) / h;
                   rhs.at(N) = F - bc.M;
                 },
                 [&](const RobinBoundary& bc) {
                   di.at(N) = A.at(N) / h + Q + bc.gamma;
                   lo.at(N) = -A.at(N) / h;
                   rhs.at(N) = F + bc.gamma * bc.theta;
                 },
               },
               boundaries.right);
  }
  // NOTE: two Flux conditions with q == 0 give a singular problem (u defined up
  // to a constant).
  return thomas::thomas(lo, di, up, rhs, 0.0, 0.0);
  // NOLINTEND(*-identifier-length)
}
} // namespace model_task1
