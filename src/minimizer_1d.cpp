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

#include "minimizer_1d.hpp"
#include "error.hpp"
#include "gsl_min_fminimizer.hpp"
#include "logger.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_min.h>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <string>
#include <vector>

namespace flexiblesusy
{

namespace
{

const gsl_min_fminimizer_type* to_gsl_type(Minimizer_1D::Solver_type type)
{
   switch (type) {
   case Minimizer_1D::Solver_type::Brent:
      return gsl_min_fminimizer_brent;
   case Minimizer_1D::Solver_type::Golden_section:
      return gsl_min_fminimizer_goldensection;
   case Minimizer_1D::Solver_type::Quad_golden:
      return gsl_min_fminimizer_quad_golden;
   }

   throw SetupError("Minimizer_1D: unknown solver type " +
                    std::to_string(static_cast<int>(type)));
}

} // anonymous namespace

/**
 * Minimizes the function inside the bracket (lower, guess, upper),
 * which must satisfy lower < guess < upper and f(guess) < f(lower),
 * f(upper).
 *
 * @param lower lower end of the bracket
 * @param guess point inside the bracket
 * @param upper upper end of the bracket
 *
 * @return GSL_SUCCESS if the minimum was found with the requested
 * precision, GSL_EMAXITER if the maximum number of iterations was
 * reached (the best point found is kept), GSL_EINVAL if the points
 * don't form a bracket (the lowest of the three points is kept)
 */
int Minimizer_1D::minimize(double lower, double guess, double upper)
{
   check_function();

   number_of_evaluations = 0;
   minimum_value = std::numeric_limits<double>::infinity();

   const double f_lower = evaluate(lower);
   const double f_guess = evaluate(guess);
   const double f_upper = evaluate(upper);

   save_if_lower(lower, f_lower);
   save_if_lower(guess, f_guess);
   save_if_lower(upper, f_upper);

   return refine(lower, guess, upper, f_lower, f_guess, f_upper);
}

/**
 * Searches for the global minimum on the interval [grid.front(),
 * grid.back()].  The function is evaluated at the grid points, and
 * each strict local minimum of these values is refined with its two
 * neighbours as the bracket.  The end points are candidates too.
 *
 * @param grid finite, strictly increasing points (at least 2)
 *
 * @return GSL_SUCCESS if all refinements converged, otherwise the
 * status of the first one that didn't (the best point found is kept)
 */
int Minimizer_1D::minimize(std::span<const double> grid)
{
   check_function();

   if (grid.size() < 2) {
      throw SetupError("Minimizer_1D: the grid needs at least 2 points");
   }

   for (std::size_t i = 0; i < grid.size(); ++i) {
      if (!std::isfinite(grid[i]) || (i > 0 && !(grid[i - 1] < grid[i]))) {
         throw SetupError("Minimizer_1D: the grid points must be finite and "
                          "strictly increasing");
      }
   }

   number_of_evaluations = 0;
   minimum_value = std::numeric_limits<double>::infinity();

   std::vector<double> values(grid.size());

   for (std::size_t i = 0; i < grid.size(); ++i) {
      values[i] = evaluate(grid[i]);
      save_if_lower(grid[i], values[i]);
   }

   int status = GSL_SUCCESS;

   for (std::size_t i = 1; i + 1 < grid.size(); ++i) {
      if (values[i] < values[i - 1] && values[i] < values[i + 1]) {
         const int refine_status =
            refine(grid[i - 1], grid[i], grid[i + 1], values[i - 1], values[i],
                   values[i + 1]);
         if (status == GSL_SUCCESS) {
            status = refine_status;
         }
      }
   }

   return status;
}

/**
 * Runs the GSL minimizer inside the given bracket and saves the
 * result if it is lower than the minimum found so far.
 */
int Minimizer_1D::refine(double x_lower, double x_guess, double x_upper,
                         double f_lower, double f_guess, double f_upper)
{
   gsl_function func;
   func.function = gsl_function_wrapper;
   func.params = this;

   GSL_min_fminimizer solver(to_gsl_type(solver_type), &func, x_lower, x_guess,
                             x_upper, f_lower, f_guess, f_upper);

   std::size_t iter = 0;
   int status = GSL_SUCCESS;

   do {
      iter++;
      status = solver.iterate();

      if (status != GSL_SUCCESS) {
         break;
      }

      status = solver.test_interval(abs_precision, rel_precision);
      solver.print_state(iter);
   } while (status == GSL_CONTINUE && iter < max_iterations);

   VERBOSE_MSG("\t\t\tMinimization status = " << gsl_strerror(status));

   // no valid bracket: the solver was not initialized
   if (iter == 1 && status == GSL_EINVAL) {
      return status;
   }

   if (status == GSL_CONTINUE) {
      status = GSL_EMAXITER;
   }

   save_if_lower(solver.get_minimum_point(), solver.get_minimum_value());

   return status;
}

void Minimizer_1D::save_if_lower(double x, double f)
{
   if (f < minimum_value) {
      minimum_point = x;
      minimum_value = f;
   }
}

void Minimizer_1D::check_function() const
{
   if (!function) {
      throw SetupError("Minimizer_1D: function not callable");
   }
}

/**
 * Evaluates the function.  Non-finite values and values that could
 * not be calculated (flexiblesusy::Error) are replaced by the largest
 * double, as GSL's minimizers call the GSL error handler (which
 * aborts by default) for a non-finite value.
 */
double Minimizer_1D::evaluate(double x)
{
   number_of_evaluations++;

   double result = std::numeric_limits<double>::max();

   try {
      result = function(x);
   } catch (const flexiblesusy::Error&) {
      // not calculable here: treated as the largest value
   }

   if (!std::isfinite(result)) {
      result = std::numeric_limits<double>::max();
   }

   return result;
}

double Minimizer_1D::gsl_function_wrapper(double x, void* params)
{
   return static_cast<Minimizer_1D*>(params)->evaluate(x);
}

} // namespace flexiblesusy
