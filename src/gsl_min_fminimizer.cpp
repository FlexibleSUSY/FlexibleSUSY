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

#include "gsl_min_fminimizer.hpp"
#include "error.hpp"
#include "logger.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_min.h>
#include <cmath>
#include <cstddef>
#include <string>

namespace flexiblesusy
{

namespace
{

bool is_valid_bracket(double x_lower, double x_guess, double x_upper,
                      double f_lower, double f_guess, double f_upper)
{
   return std::isfinite(x_lower) && std::isfinite(x_upper) &&
          x_lower < x_guess && x_guess < x_upper && std::isfinite(f_guess) &&
          f_guess < f_lower && f_guess < f_upper;
}

} // anonymous namespace

GSL_min_fminimizer::GSL_min_fminimizer(const gsl_min_fminimizer_type* type,
                                       gsl_function* f, double x_lower,
                                       double x_guess, double x_upper,
                                       double f_lower, double f_guess,
                                       double f_upper)
   : solver(gsl_min_fminimizer_alloc(type))
{
   if (!solver) {
      throw OutOfMemoryError(
         std::string("Cannot allocate gsl_min_fminimizer ") + type->name);
   }

   if (is_valid_bracket(x_lower, x_guess, x_upper, f_lower, f_guess, f_upper)) {
      set_status = gsl_min_fminimizer_set_with_values(
         solver, f, x_guess, f_guess, x_lower, f_lower, x_upper, f_upper);
   } else {
      set_status = GSL_EINVAL;
   }
}

GSL_min_fminimizer::~GSL_min_fminimizer() noexcept
{
   gsl_min_fminimizer_free(solver);
}

double GSL_min_fminimizer::get_minimum_point() const
{
   return gsl_min_fminimizer_x_minimum(solver);
}

double GSL_min_fminimizer::get_minimum_value() const
{
   return gsl_min_fminimizer_f_minimum(solver);
}

double GSL_min_fminimizer::get_lower_bound() const
{
   return gsl_min_fminimizer_x_lower(solver);
}

double GSL_min_fminimizer::get_upper_bound() const
{
   return gsl_min_fminimizer_x_upper(solver);
}

/**
 * Performs one iteration.  If the initialization of the solver
 * failed (no valid bracket), its status is returned instead.
 */
int GSL_min_fminimizer::iterate()
{
   if (set_status != GSL_SUCCESS) {
      return set_status;
   }

   return gsl_min_fminimizer_iterate(solver);
}

void GSL_min_fminimizer::print_state(std::size_t iteration) const
{
   VERBOSE_MSG("\t\t\tIteration " << iteration << ": [" << get_lower_bound()
                                  << ", " << get_upper_bound()
                                  << "], x = " << get_minimum_point()
                                  << ", f(x) = " << get_minimum_value());
}

/**
 * Tests whether the bracket is smaller than abs_precision +
 * rel_precision * min(|lower|, |upper|), see gsl_min_test_interval.
 * If the bracket contains 0, only abs_precision applies.
 */
int GSL_min_fminimizer::test_interval(double abs_precision,
                                      double rel_precision) const noexcept
{
   return gsl_min_test_interval(get_lower_bound(), get_upper_bound(),
                                abs_precision, rel_precision);
}

} // namespace flexiblesusy
