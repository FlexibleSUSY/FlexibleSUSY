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

#ifndef NEWTON_FD_H
#define NEWTON_FD_H

#include <Eigen/Core>

#include <functional>
#include <vector>

namespace flexiblesusy
{

/// result of newton_fd()
struct Newton_fd_result {
   bool converged{false}; ///< true if the precision goal was reached
   Eigen::VectorXd x;     ///< last accepted point
   int evaluations{0};    ///< number of function evaluations
};

/// settings of newton_fd()
struct Newton_fd_settings {
   double precision{1e-5};   ///< relative precision goal of x
   int max_evaluations{30};  ///< maximum number of evaluations of f
   double rel_step{1e-4};    ///< relative step of the finite differences
};

/**
 * Solves f(x) = 0 with Newton's method, a forward finite-difference
 * Jacobian with relative step settings.rel_step and backtracking line
 * search.
 *
 * Meant for functions that are expensive and only smooth on scales
 * larger than their numerical noise (e.g. results of an iterative
 * solver), where the tiny steps of GSL's root finders fail.  f may
 * signal a failed evaluation by returning a vector with non-finite
 * entries; the step is then shortened.
 *
 * Converged means that the last Newton step was smaller than
 * settings.precision times the size of each component.
 *
 * @param f function
 * @param x starting point
 * @param settings precision goal, maximum number of evaluations and
 * finite-difference step
 */
Newton_fd_result newton_fd(
   const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& f,
   const Eigen::VectorXd& x, const Newton_fd_settings& settings);

/**
 * Returns the component-wise median of the second half of the given
 * points (all of the same size), e.g. of the iterates of an iteration
 * that oscillates around a solution without converging.  The first
 * half is ignored, as it can still depend on the initial guess.
 *
 * @param points points, in the order of the iteration
 * @return median, or an empty vector if there are no points
 */
Eigen::VectorXd
median_of_second_half(const std::vector<Eigen::VectorXd>& points);

} // namespace flexiblesusy

#endif
