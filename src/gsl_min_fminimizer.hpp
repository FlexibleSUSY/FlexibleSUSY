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

#ifndef GSL_MIN_FMINIMIZER_H
#define GSL_MIN_FMINIMIZER_H

#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_min.h>
#include <cstddef>

namespace flexiblesusy
{

/**
 * RAII wrapper for gsl_min_fminimizer, the minimizer of a function
 * of one variable inside a bracket.
 *
 * The bracket (x_lower, x_guess, x_upper) must satisfy x_lower <
 * x_guess < x_upper and f(x_guess) < f(x_lower), f(x_upper).  GSL
 * reports a violation through its error handler, which aborts by
 * default, so the constructor checks the bracket itself and does
 * not pass an invalid one to GSL: iterate() then returns GSL_EINVAL.
 * The function values at the three points are passed in, so that
 * they are not computed again.
 */
class GSL_min_fminimizer
{
public:
   GSL_min_fminimizer(const gsl_min_fminimizer_type* type, gsl_function* f,
                      double x_lower, double x_guess, double x_upper,
                      double f_lower, double f_guess, double f_upper);
   GSL_min_fminimizer(const GSL_min_fminimizer&) = delete;
   GSL_min_fminimizer(GSL_min_fminimizer&&) = delete;
   ~GSL_min_fminimizer() noexcept;
   GSL_min_fminimizer& operator=(const GSL_min_fminimizer&) = delete;
   GSL_min_fminimizer& operator=(GSL_min_fminimizer&&) = delete;

   double get_minimum_point() const;
   double get_minimum_value() const;
   double get_lower_bound() const;
   double get_upper_bound() const;
   int iterate();
   void print_state(std::size_t iteration) const;
   int test_interval(double abs_precision, double rel_precision) const noexcept;

private:
   gsl_min_fminimizer* solver = nullptr;
   int set_status{GSL_SUCCESS}; ///< status of the initialization
};

} // namespace flexiblesusy

#endif
