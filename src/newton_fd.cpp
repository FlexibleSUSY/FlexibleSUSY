// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

#include "newton_fd.hpp"

#include <Eigen/Core>
#include <Eigen/QR>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <vector>

namespace flexiblesusy
{

namespace
{

/// maximum number of step halvings in the line search
constexpr int max_halvings = 8;

} // anonymous namespace

Newton_fd_result
newton_fd(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& f,
          const Eigen::VectorXd& x0, const Newton_fd_settings& settings)
{
   const double precision = settings.precision;
   const int max_evaluations = settings.max_evaluations;
   const double rel_step = settings.rel_step;

   Newton_fd_result res;
   res.x = x0;

   const auto eval = [&](const Eigen::VectorXd& x) {
      ++res.evaluations;
      return f(x);
   };

   Eigen::VectorXd r = eval(res.x);
   if (!r.allFinite()) {
      return res;
   }

   const Eigen::Index n = res.x.size();

   while (res.evaluations + n + 1 <= max_evaluations) {
      // Jacobian by forward differences, backward if forward fails
      Eigen::MatrixXd J(r.size(), n);
      for (Eigen::Index i = 0; i < n; ++i) {
         const double h = rel_step * std::max(std::abs(res.x(i)), 1.);
         Eigen::VectorXd xh = res.x;
         xh(i) += h;
         Eigen::VectorXd rh = eval(xh);
         double hh = h;
         if (!rh.allFinite()) {
            xh(i) = res.x(i) - h;
            rh = eval(xh);
            hh = -h;
         }
         if (!rh.allFinite()) {
            return res;
         }
         J.col(i) = (rh - r) / hh;
      }

      const Eigen::VectorXd dx = -J.colPivHouseholderQr().solve(r);
      if (!dx.allFinite()) {
         return res;
      }

      // converged if the full Newton step is below the precision goal
      // (at the noise level |r| need not decrease any more)
      {
         const Eigen::ArrayXd scale = res.x.cwiseAbs().array();
         const Eigen::ArrayXd step = dx.cwiseAbs().array();
         if (((step <= precision * scale) || (step == 0.)).all()) {
            res.x += dx;
            res.converged = true;
            return res;
         }
      }

      // line search: accept the first step that reduces |r|
      double lambda = 1.;
      bool accepted = false;
      for (int k = 0; k <= max_halvings && res.evaluations < max_evaluations;
           ++k, lambda *= 0.5) {
         const Eigen::VectorXd xn = res.x + lambda * dx;
         const Eigen::VectorXd rn = eval(xn);
         if (rn.allFinite() && rn.norm() < r.norm()) {
            res.x = xn;
            r = rn;
            accepted = true;
            break;
         }
      }

      if (!accepted) {
         return res;
      }
   }

   return res;
}

Eigen::VectorXd
median_of_second_half(const std::vector<Eigen::VectorXd>& points)
{
   if (points.empty()) {
      return {};
   }

   const std::size_t first = points.size() / 2;
   const std::size_t n = points.size() - first;
   Eigen::VectorXd median(points.back().size());
   std::vector<double> values(n);

   for (Eigen::Index c = 0; c < median.size(); ++c) {
      for (std::size_t i = 0; i < n; ++i) {
         values[i] = points[first + i](c);
      }
      std::sort(values.begin(), values.end());
      median(c) = 0.5 * (values[(n - 1) / 2] + values[n / 2]);
   }

   return median;
}

} // namespace flexiblesusy
