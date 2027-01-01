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

#ifndef ERROR_H
#define ERROR_H

#include <cstring>
#include <stdexcept>
#include <string>

namespace flexiblesusy {

class Error : public std::runtime_error {
public:
   explicit Error(const std::string& msg) : std::runtime_error(msg) {}
   explicit Error(const char* msg) : std::runtime_error(msg) {}
   virtual ~Error() = default;
   virtual std::string what_detailed() const { return what(); }
};

class FatalError : public Error {
public:
   FatalError() : Error("Fatal error") {}
   virtual ~FatalError() = default;
};

/**
 * @class SetupError
 * @brief Spectrum generator was not setup correctly
 */
class SetupError : public Error {
public:
   explicit SetupError(const std::string& msg) : Error(msg) {}
   explicit SetupError(const char* msg) : Error(msg) {}
   virtual ~SetupError() = default;
};

/**
 * @class NoConvergenceError
 * @brief No convergence while solving the RGEs
 */
class NoConvergenceError : public Error {
public:
   explicit NoConvergenceError(int number_of_iterations_, const std::string& msg = "")
      : Error(msg)
      , number_of_iterations(number_of_iterations_) {}
   virtual ~NoConvergenceError() = default;
   std::string what_detailed() const override {
      const auto msg = Error::what();

      if (std::strlen(msg) > 0) {
         return msg;
      }

      return "NoConvergenceError: no convergence after "
         + std::to_string(number_of_iterations) + " iterations";
   }
   int get_number_of_iterations() const { return number_of_iterations; }
private:
   int number_of_iterations;
};

/**
 * @class NoGFermiConvergenceError
 * @brief No convergence while calculating G_Fermi
 */
class NoGFermiConvergenceError : public Error {
public:
   NoGFermiConvergenceError(int number_of_iterations_, double g_fermi_)
      : Error("Calculation G_Fermi did not converge")
      , number_of_iterations(number_of_iterations_)
      , g_fermi(g_fermi_)
      {}
   virtual ~NoGFermiConvergenceError() = default;
   std::string what_detailed() const override {
      return "NoGFermiConvergenceError: no convergence after "
         + std::to_string(number_of_iterations) + " iterations (G_Fermi="
         + std::to_string(g_fermi) + ")";
   }
   int get_number_of_iterations() const { return number_of_iterations; }
   double get_g_fermi() const { return g_fermi; }
private:
   int number_of_iterations;
   double g_fermi;
};

/**
 * @class NoSinThetaWConvergenceError
 * @brief No convergence while calculating the sinThetaW parameter
 */
class NoSinThetaWConvergenceError : public Error {
public:
   NoSinThetaWConvergenceError(int number_of_iterations_,
                               double sin_theta_)
      : Error("Calculation of Weinberg angle did not converge")
      , number_of_iterations(number_of_iterations_)
      , sin_theta(sin_theta_)
      {}
   virtual ~NoSinThetaWConvergenceError() = default;
   std::string what_detailed() const override {
      return "NoSinThetaWConvergenceError: no convergence after "
         + std::to_string(number_of_iterations) + " iterations (sin(theta)="
         + std::to_string(sin_theta) + ")";
   }
   int get_number_of_iterations() const { return number_of_iterations; }
   double get_sin_theta() const { return sin_theta; }
private:
   int number_of_iterations;
   double sin_theta;
};

/**
 * @class NonPerturbativeSinThetaW
 * @brief Calculation of sin(theta) became non-perturbative
 */
class NonPerturbativeSinThetaW : public Error {
public:
   NonPerturbativeSinThetaW()
      : Error("NonPerturbativeSinThetaW: sin(theta) non-perturbative") {}
   virtual ~NonPerturbativeSinThetaW() = default;
};

/**
 * @class NonPerturbativeRunningError
 * @brief Non-perturbative RG running
 */
class NonPerturbativeRunningError : public Error {
public:
   /**
    * Constructor.
    *
    * @param scale_ target renormalization scale
    * @param parameter_index_ index of parameter that becomes non-perturbative
    * @param value_ parameter value at scale_
    *
    * The parameter index can be set to -1 (default) to indicate that
    * something is wrong with the target renormalization scale.
    */
   explicit NonPerturbativeRunningError(double scale_, int parameter_index_ = -1, double value_ = 0)
      : Error("Non-perturbative RG running")
      , scale(scale_)
      , value(value_)
      , parameter_index(parameter_index_)
      {}
   virtual ~NonPerturbativeRunningError() = default;
   std::string what_detailed() const override {
      if (parameter_index == -1) {
         return "NonPerturbativeRunningError: scale Q = " +
                std::to_string(scale);
      }

      return "NonPerturbativeRunningError: non-perturbative running of parameter "
         + std::to_string(parameter_index) + " to scale " + std::to_string(scale);
   }
   std::string what_parameter(const std::string& parameter_name) const {
      return "NonPerturbativeRunningError: non-perturbative running"
         " of " + parameter_name + " = " + std::to_string(value)
         + " to scale " + std::to_string(scale);
   }
   int get_parameter_index() const { return parameter_index; }
   double get_parameter_value() const { return value; }
   double get_scale() const { return scale; }

protected:
   NonPerturbativeRunningError(const std::string& msg, double scale_,
                               int parameter_index_, double value_)
      : Error(msg), scale(scale_), value(value_),
        parameter_index(parameter_index_)
   {
   }

private:
   double scale; ///< renormalization scale
   double value; ///< value of parameter that becomes non-perturbative
   int parameter_index; ///< index of parameter that becomes non-perturbative
};

/**
 * @class RGIntegrationError
 * @brief The RG integrator could not reach the target scale
 *
 * Thrown when the step size of the RG integrator becomes too small or
 * the maximum number of steps is exceeded, while all parameters are
 * still finite. This happens close to a Landau pole, but also when a
 * parameter (e.g. one that is analytically zero) consists of rounding
 * noise, which the step size control cannot integrate to the requested
 * relative precision. The parameter index and value refer to the
 * parameter that limited the step size: a large value hints at a
 * Landau pole, a tiny one at a numerical problem.
 *
 * It is derived from NonPerturbativeRunningError, so that handlers of
 * the latter catch it, too.
 */
class RGIntegrationError : public NonPerturbativeRunningError
{
public:
   enum class Reason {
      step_size_underflow, ///< step size became too small
      too_many_steps,      ///< maximum number of steps exceeded
   };

   /**
    * Constructor.
    *
    * @param reason_ reason why the integration failed
    * @param scale_ renormalization scale reached
    * @param parameter_index_ index of the parameter that limited the step size
    * @param value_ value of this parameter at scale_
    */
   RGIntegrationError(Reason reason_, double scale_, int parameter_index_,
                      double value_)
      : NonPerturbativeRunningError("RG integration failed: " +
                                       to_string(reason_),
                                    scale_, parameter_index_, value_),
        reason(reason_)
   {
   }
   ~RGIntegrationError() override = default;
   std::string what_detailed() const override
   {
      return "RGIntegrationError: " + to_string(reason) + " at scale " +
             std::to_string(get_scale()) + ", step size limited by parameter " +
             std::to_string(get_parameter_index()) + " = " +
             std::to_string(get_parameter_value());
   }
   Reason get_reason() const { return reason; }
   std::string get_reason_string() const { return to_string(reason); }

   static std::string to_string(Reason r)
   {
      switch (r) {
      case Reason::step_size_underflow:
         return "step size too small";
      case Reason::too_many_steps:
         return "too many steps";
      }
      return "unknown reason";
   }

private:
   Reason reason; ///< reason why the integration failed
};

class NonPerturbativeRunningQedQcdError : public Error {
public:
   explicit NonPerturbativeRunningQedQcdError(const std::string& msg) : Error(msg) {}
   explicit NonPerturbativeRunningQedQcdError(const char* msg) : Error(msg) {}
   virtual ~NonPerturbativeRunningQedQcdError() = default;
};

/**
 * @class OutOfMemoryError
 * @brief Not enough memory
 */
class OutOfMemoryError : public Error {
public:
   explicit OutOfMemoryError(const std::string& msg) : Error(msg) {}
   explicit OutOfMemoryError(const char* msg) : Error(msg) {}
   virtual ~OutOfMemoryError() = default;
   virtual std::string what_detailed() const override {
      return std::string("OutOfMemoryError: Not enought memory: ") + what();
   }
};

/**
 * @class OutOfBoundsError
 * @brief Out of bounds access
 */
class OutOfBoundsError : public Error {
public:
   explicit OutOfBoundsError(const std::string& msg) : Error(msg) {}
   explicit OutOfBoundsError(const char* msg) : Error(msg) {}
   virtual ~OutOfBoundsError() = default;
};

class ReadError : public Error {
public:
   explicit ReadError(const std::string& msg) : Error(msg) {}
   explicit ReadError(const char* msg) : Error(msg) {}
   virtual ~ReadError() = default;
};

/**
 * @class WriteError
 * @brief Output could not be written
 */
class WriteError : public Error
{
public:
   explicit WriteError(const std::string& message_) : Error(message_) {}
   explicit WriteError(const char* message_) : Error(message_) {}
};

/**
 * @class PhysicalError
 * @brief Exception class to be used in the FlexibleSUSY model file
 */
class PhysicalError : public Error {
public:
   explicit PhysicalError(const std::string& msg) : Error(msg) {}
   explicit PhysicalError(const char* msg) : Error(msg) {}
   virtual ~PhysicalError() = default;
};

class HimalayaError : public Error {
public:
   explicit HimalayaError(const std::string& msg) : Error(msg) {}
   explicit HimalayaError(const char* msg) : Error(msg) {}
   virtual ~HimalayaError() = default;
};

} // namespace flexiblesusy

#endif
