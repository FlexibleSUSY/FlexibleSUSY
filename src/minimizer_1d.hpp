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

#ifndef MINIMIZER_1D_H
#define MINIMIZER_1D_H

#include <cstddef>
#include <functional>
#include <span>
#include <type_traits>
#include <utility>

namespace flexiblesusy
{

/**
 * @class Minimizer_1D
 * @brief Minimizer of a function of one variable on a bounded interval
 *
 * Wraps GSL's one-dimensional minimizers (Brent, golden section,
 * quad-golden), which find a local minimum inside a bracket
 * (lower, guess, upper) with f(guess) < f(lower), f(upper).
 *
 * minimize(lower, guess, upper) refines a given bracket.
 *
 * minimize(grid) searches for the global minimum on [grid.front(),
 * grid.back()]: it evaluates the function on the grid, refines every
 * strict local minimum of the grid values with its two neighbours as
 * the bracket, and also takes the end points into account, so a
 * minimum at the boundary of the interval is found too.  Minima
 * narrower than the grid spacing can be missed, and a minimum
 * between an end point and its neighbour is only refined if it is
 * lower there than at the end point, so choose the grid with the
 * structure of the function in mind (e.g. logarithmic spacing).
 *
 * The function is never evaluated twice at a grid point.  If it
 * throws a flexiblesusy::Error or returns a non-finite value, the
 * value is replaced by the largest double.
 *
 * Example:
 * @code
 * Minimizer_1D minimizer([](double x) { return std::cos(x); });
 * const std::array<double, 5> grid{0., 2., 4., 6., 8.};
 * const int status = minimizer.minimize(grid);
 * const double x_min = minimizer.get_minimum_point(); // pi
 * @endcode
 *
 * To maximize a function, minimize its negative.
 */
class Minimizer_1D
{
public:
   using Function_t = std::function<double(double)>;
   enum class Solver_type { Brent, Golden_section, Quad_golden };

   Minimizer_1D() = default;
   template <typename F>
      requires(!std::is_same_v<std::remove_cvref_t<F>, Minimizer_1D>)
   explicit Minimizer_1D(F&& function_, std::size_t max_iterations_ = 100,
                         double rel_precision_ = 1e-3,
                         Solver_type solver_type_ = Solver_type::Brent)
      : max_iterations(max_iterations_), rel_precision(rel_precision_),
        function(std::forward<F>(function_)), solver_type(solver_type_)
   {
   }

   template <typename F>
   void set_function(F&& f)
   {
      function = std::forward<F>(f);
   }
   /// relative precision of the minimum point; GSL's minimizers can't
   /// shrink the bracket below about 1e-8 |x| (sqrt of the machine epsilon,
   /// as f is quadratic near the minimum), so smaller values aren't reached;
   /// GSL's quad-golden stops earlier, at about 1e-6 |x|
   void set_precision(double p) { rel_precision = p; }
   /// absolute precision of the minimum point (only one used if the bracket
   /// contains 0)
   void set_absolute_precision(double p) { abs_precision = p; }
   void set_max_iterations(std::size_t n) { max_iterations = n; }
   void set_solver_type(Solver_type t) { solver_type = t; }

   int minimize(double lower, double guess, double upper);
   int minimize(std::span<const double> grid);

   double get_minimum_point() const { return minimum_point; }
   double get_minimum_value() const { return minimum_value; }
   /// number of function evaluations in the last minimization
   std::size_t get_number_of_evaluations() const
   {
      return number_of_evaluations;
   }

private:
   std::size_t max_iterations{
      100};                    ///< maximum number of iterations per bracket
   double rel_precision{1e-3}; ///< relative precision of the minimum point
   double abs_precision{0.};   ///< absolute precision of the minimum point
   double minimum_point{0.};   ///< minimum point found
   double minimum_value{0.};   ///< minimum function value found
   std::size_t number_of_evaluations{
      0};                        ///< function evaluations in last minimization
   Function_t function{nullptr}; ///< function to minimize
   Solver_type solver_type{Solver_type::Brent}; ///< solver type

   double evaluate(double);
   int refine(double, double, double, double, double, double);
   void save_if_lower(double, double);
   void check_function() const;
   static double gsl_function_wrapper(double, void*);
};

} // namespace flexiblesusy

#endif
