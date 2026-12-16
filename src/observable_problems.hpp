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

#ifndef OBSERVABLE_PROBLEMS_H
#define OBSERVABLE_PROBLEMS_H

#include <string>

namespace flexiblesusy {

namespace observable_problems {

/// general problems for all observables
class Problem_general {
public:
   /// clears all problems
   void clear();
   /// returns true if there is a problem, false otherwise
   bool have_problem() const;
   /// returns number of problems
   unsigned number_of_problems() const;

   void flag_non_perturbative_running(double);
   bool have_non_perturbative_running() const;
   double get_non_perturbative_running_scale() const;

   void flag_failed_rg_integration(const std::string&, double);
   bool have_failed_rg_integration() const;
   const std::string& get_failed_rg_integration_reason() const;
   double get_failed_rg_integration_scale() const;

   void flag_thrown(const std::string&);
   bool have_thrown() const;
   const std::string& get_thrown_message() const;

   /// observables not calculated, because the loop library has no
   /// tensor coefficients (see Loop_library::has_tensor_coefficients())
   void flag_missing_tensor_coefficients(const std::string& observables);
   bool have_missing_tensor_coefficients() const;
   const std::string& get_missing_tensor_coefficients_observables() const;

private:
   bool thrown{false};
   std::string thrown_msg;
   bool missing_tensor_coefficients{false};
   std::string missing_tensor_coefficients_observables;
   bool non_perturbative_running{false};
   double non_perturbative_running_to_scale{0.0};
   bool failed_rg_integration{false};
   std::string failed_rg_integration_reason;
   double failed_rg_integration_scale{0.0};
};

/// a_muon problems
class Problem_a_muon {
public:
   /// clears all problems
   void clear();
   /// returns true if there is a problem, false otherwise
   bool have_problem() const;
   /// returns number of problems
   unsigned number_of_problems() const;

   void flag_non_perturbative_running(double);
   bool have_non_perturbative_running() const;
   double get_non_perturbative_running_scale() const;
private:
   bool non_perturbative_running{false};
   double non_perturbative_running_to_scale{0.0};
};

} // namespace observable_problems

class Observable_problems {
public:
   /// clears all problems
   void clear();
   /// returns true if there is a problem, false otherwise
   bool have_problem() const;
   /// returns number of problems
   unsigned number_of_problems() const;

   /// general problems
   observable_problems::Problem_general general{};
   /// problems for a_muon
   observable_problems::Problem_a_muon a_muon{};
};

} // namespace flexiblesusy

#endif
