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

/**
 * @file betafunction.cpp
 * @brief contains implemenation of class Beta_function
 */

#include "betafunction.hpp"
#include "basic_rk_integrator.hpp"
#include "error.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace flexiblesusy {

namespace {

const auto integrator = runge_kutta::Basic_rk_integrator<Eigen::ArrayXd>();

} // anonymous namespace

Eigen::ArrayXd block_scale_floor(const Eigen::ArrayXd& y,
                                 const std::vector<int>& blocks, double rel)
{
   Eigen::ArrayXd result(y.size());
   Eigen::Index start = 0;

   for (const int size : blocks) {
      if (size <= 0 || start + size > y.size()) {
         throw SetupError(
            "block_scale_floor: blocks don't match the number of parameters");
      }
      result.segment(start, size)
         .setConstant(rel * y.segment(start, size).abs().maxCoeff());
      start += size;
   }

   if (start != y.size()) {
      throw SetupError(
         "block_scale_floor: blocks don't match the number of parameters");
   }

   return result;
}

/**
 * Resets the scale and the settings of the RG running (loop orders,
 * tolerances) to their defaults.  The number of parameters is a
 * property of the model and is kept.
 */
void Beta_function::reset()
{
   loops = 0;
   thresholds = 0;
   scale = 0.0;
   tolerance = 1.e-4;
   min_tolerance = 1.0e-11;
   zero_threshold = 0.;
}

/**
 * Runs parameter objects of the generated models from current scale
 * to the scale x2 passed as in an argument.
 *
 * @param x2 renormalization scale to run parameters to
 * @param eps RG running precision
 */
void Beta_function::run_to(double x2, double eps)
{
   const double tol = get_tolerance(eps);
   run(scale, x2, tol);
}

/**
 * Runs parameter objects of the generated models from scale x1,
 * passed as first argument, to scale x2 passed as second argument.
 *
 * @param x1 renormalization scale to start RG running from
 * @param x2 renormalization scale to run parameters to
 * @param eps RG running precision
 */
void Beta_function::run(double x1, double x2, double eps)
{
   if (get_loops() > 0) {
      const double tol = get_tolerance(eps);

      if (std::fabs(x1) < tol)
         throw NonPerturbativeRunningError(x1);
      if (std::fabs(x2) < tol)
         throw NonPerturbativeRunningError(x2);

      if (fabs(x1 - x2) >= min_tolerance) {
         Eigen::ArrayXd y(get());
         const double start = std::log(fabs(x1));
         const double end = std::log(fabs(x2));

         const auto derivs = [this](double x, const Eigen::ArrayXd& y) {
            return derivatives(x, y);
         };
         const auto blocks = get_parameter_blocks();

         if (blocks.empty()) {
            integrator(start, end, y, derivs, tol);
         } else {
            // The error of a component is measured at least relative to
            // a fraction of its parameter's size: a component much smaller
            // than the others of its complex number or matrix, or rounding
            // noise in an analytically zero one, doesn't limit the step size.
            integrator(start, end, y, derivs, tol,
                       [&blocks](const Eigen::ArrayXd& pars) {
                          return block_scale_floor(pars, blocks,
                                                   relative_scale_floor);
                       });
         }

         set_scale(x2);
         set(y);
      }
   }

   set_scale(x2);
}

/**
 * Takes logarithm of renormalisation scale as first argument and
 * parameters of RGE passed in as an Eigen::ArrayXd object of dynamic
 * size in the second argument.  Returns the beta functions as an
 * Eigen::ArrayXd object.
 *
 * @param x logarithm of renormalization scale to calculate beta functions at
 * @param y array of model parameters
 *
 * @return array of beta functions
 */
Eigen::ArrayXd Beta_function::derivatives(double x, const Eigen::ArrayXd& y)
{
   set_scale(exp(x));
   set(y);
   return beta();
}

/**
 * Returns the precision of the calculations done in each iteration of
 * the boundary value problem (the RG running and the solution of the
 * EWSB conditions), to be used to calculate a spectrum with the given
 * precision goal.
 *
 * The running precision limits the relative error of each Runge-Kutta
 * step.  The errors add up over the steps and are amplified by the
 * boundary conditions (e.g. in soft-breaking parameters fixed by the
 * EWSB conditions).  The EWSB solver stops at a relative change of the
 * parameters below its precision, and the Higgs mass amplifies the
 * remaining error.  Both errors shift the solution of the boundary
 * value problem, which more iterations can't correct.  Therefore, both
 * must be more precise than the precision goal.
 *
 * The precision is not decreased below 1e-9, unless the
 * precision goal is smaller, because in large models the integration
 * can then need too many steps.
 *
 * @param precision_goal precision goal of the spectrum
 *
 * @return precision of the RG running and the EWSB solution
 */
double Beta_function::get_inner_precision_for(double precision_goal)
{
   constexpr double lower_limit = 1.0e-9;

   return std::max(0.1 * precision_goal, std::min(precision_goal, lower_limit));
}

/**
 * Helper function, which returns the RG running precision, determined
 * from the argument eps.  If eps is less than zero, the default
 * running precision is returned.  Otherwise, if eps is positive and
 * less than the minimum allowed running precision, the minimum
 * allowed running precision is returned.  Otherwise, the value of eps
 * is returned.
 *
 * @param eps value to determine the RG running precision from
 *
 * @return RG running precision
 */
double Beta_function::get_tolerance(double eps) const
{
   double tol = 0;
   if (eps < 0.0)
      tol = tolerance;
   else if (eps < min_tolerance)
      tol = min_tolerance;
   else
      tol = eps;

   return tol;
}

} // namespace flexiblesusy
