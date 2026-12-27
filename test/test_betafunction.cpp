
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_betafunction

#include <boost/test/unit_test.hpp>

#include "rge.h"
#include "betafunction.hpp"
#include "wrappers.hpp"
#include "conversion.hpp"
#include "error.hpp"
#include "logger.hpp"

#include <cmath>
#include <vector>

using namespace flexiblesusy;
using namespace softsusy;

class RGE_model : public RGE {
public:
   RGE_model() : RGE(), pars(10) {
      setPars(10);
      setMu(100.);
   }
   virtual ~RGE_model() {}
   virtual const DoubleVector display() const { return pars; }
   virtual void set(const DoubleVector& s) { pars = s; }
   virtual DoubleVector beta() const {
      DoubleVector beta(pars.size());
      for (std::size_t i = 1; i <= pars.size(); i++)
         beta(i) = pars(i) * pars(i) * 0.1 + 0.05 * pars(pars.size() + 1 - i);
      return beta;
   }
private:
   DoubleVector pars;
};

class Eigen_model : public Beta_function {
public:
   Eigen_model() : Beta_function(), pars(Eigen::ArrayXd::Zero(10)) {
      set_scale(100.);
      set_number_of_parameters(10);
      set_loops(1);
   }
   virtual ~Eigen_model() {}
   virtual Eigen::ArrayXd get() const { return pars; }
   virtual void set(const Eigen::ArrayXd& s) { pars = s; }
   virtual Eigen::ArrayXd beta() const {
      Eigen::ArrayXd beta(pars.size());
      for (int i = 0; i < pars.rows(); i++)
         beta(i) = pars(i) * pars(i) * 0.1 + 0.05 * pars(pars.rows() - 1 - i);
      return beta;
   }
private:
   Eigen::ArrayXd pars;
};

namespace
{

/// compares element-wise; after running, the two implementations may
/// differ by rounding (e.g. with fused multiply-adds)
void check_close(const DoubleVector& a, const DoubleVector& b, double eps)
{
   BOOST_REQUIRE_EQUAL(a.size(), b.size());
   for (std::size_t i = 1; i <= a.size(); i++) {
      BOOST_CHECK_CLOSE_FRACTION(a(i), b(i), eps);
   }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_running )
{
   DoubleVector pars(10);
   for (std::size_t i = 1; i <= pars.size(); i++)
      pars(i) = 0.01 * i;

   RGE_model rge;
   Eigen_model eig;

   rge.set(pars);
   eig.set(ToEigenArray(pars));

   BOOST_CHECK_EQUAL(rge.display(), ToDoubleVector(eig.get()));
   BOOST_CHECK_EQUAL(rge.displayMu(), eig.get_scale());
   BOOST_CHECK_EQUAL(rge.howMany(), eig.get_number_of_parameters());

   int status_rge = rge.runto(1.0e10);
   int status_beta = 0;

   try {
      eig.run_to(1.0e10);
   } catch (Error& error) {
      status_beta = 1;
   }

   BOOST_CHECK_EQUAL(status_rge, status_beta);
   check_close(rge.display(), ToDoubleVector(eig.get()), 1e-12);
   BOOST_CHECK_EQUAL(rge.displayMu(), eig.get_scale());
}

BOOST_AUTO_TEST_CASE( test_custom_precision )
{
   DoubleVector pars(10);
   for (std::size_t i = 1; i <= pars.size(); i++)
      pars(i) = 0.01 * i;

   RGE_model rge;
   Eigen_model eig;

   rge.set(pars);
   eig.set(ToEigenArray(pars));

   BOOST_CHECK_EQUAL(rge.display(), ToDoubleVector(eig.get()));
   BOOST_CHECK_EQUAL(rge.displayMu(), eig.get_scale());
   BOOST_CHECK_EQUAL(rge.howMany(), eig.get_number_of_parameters());

   const double custom_precision = 0.02;
   rge.runto(1.0e10, custom_precision);
   eig.run_to(1.0e10, custom_precision);

   check_close(rge.display(), ToDoubleVector(eig.get()), 1e-12);
   BOOST_CHECK_EQUAL(rge.displayMu(), eig.get_scale());
}

BOOST_AUTO_TEST_CASE(test_reset_keeps_number_of_parameters)
{
   Eigen_model model;
   model.set_loops(2);
   model.set_thresholds(1);

   model.reset();

   BOOST_CHECK_EQUAL(model.get_number_of_parameters(), 10);
   BOOST_CHECK_EQUAL(model.get_number_of_parameters(), model.get().size());
   BOOST_CHECK_EQUAL(model.get_loops(), 0);
   BOOST_CHECK_EQUAL(model.get_thresholds(), 0);
   BOOST_CHECK_EQUAL(model.get_scale(), 0.);
}

BOOST_AUTO_TEST_CASE(test_running_precision_for_precision_goal)
{
   BOOST_CHECK_CLOSE(Beta_function::get_running_precision_for(1e-4), 1e-5,
                     1e-10);
   BOOST_CHECK_CLOSE(Beta_function::get_running_precision_for(1e-8), 1e-9,
                     1e-10);
   BOOST_CHECK_CLOSE(Beta_function::get_running_precision_for(5e-9), 1e-9,
                     1e-10);
   BOOST_CHECK_CLOSE(Beta_function::get_running_precision_for(1e-10), 1e-10,
                     1e-10);
}

BOOST_AUTO_TEST_CASE(test_block_scale_floor)
{
   Eigen::ArrayXd y(5);
   y << 1., -3., 0., 1e-20, -2e-20;

   // rel = 0.5 keeps the expected values exact
   const auto floor = block_scale_floor(y, {2, 1, 2}, 0.5);

   BOOST_REQUIRE_EQUAL(floor.size(), 5);
   BOOST_CHECK_EQUAL(floor(0), 1.5);
   BOOST_CHECK_EQUAL(floor(1), 1.5);
   BOOST_CHECK_EQUAL(floor(2), 0.);
   BOOST_CHECK_EQUAL(floor(3), 1e-20);
   BOOST_CHECK_EQUAL(floor(4), 1e-20);

   BOOST_CHECK_THROW(block_scale_floor(y, {2, 2}, 1e-12), SetupError);
   BOOST_CHECK_THROW(block_scale_floor(y, {2, 2, 2}, 1e-12), SetupError);
   BOOST_CHECK_THROW(block_scale_floor(y, {2, 0, 3}, 1e-12), SetupError);
}

namespace
{

/**
 * A complex coupling z = re + i im with beta(z) = 0.1 z^3, so that
 * Im(z) stays 0 analytically.  Its beta function gets rounding noise
 * of 1e-16 that jumps with the scale, as in the generated models at
 * CP-conserving points.
 */
class Noisy_complex_model : public Beta_function
{
public:
   explicit Noisy_complex_model(bool with_blocks_) : with_blocks(with_blocks_)
   {
      set_scale(100.);
      set_number_of_parameters(2);
      set_loops(1);
   }
   Eigen::ArrayXd get() const override { return pars; }
   void set(const Eigen::ArrayXd& s) override { pars = s; }
   Eigen::ArrayXd beta() const override
   {
      const double noise = 1e-16 * std::sin(1e6 * std::log(get_scale()));
      Eigen::ArrayXd beta(2);
      beta(0) = 0.1 * pars(0) * pars(0) * pars(0);
      beta(1) = noise;
      return beta;
   }
   std::vector<int> get_parameter_blocks() const override
   {
      if (with_blocks) {
         return {2};
      }
      return {};
   }

private:
   bool with_blocks{false};
   Eigen::ArrayXd pars{Eigen::ArrayXd::Zero(2)};
};

} // anonymous namespace

// Rounding noise in an analytically zero component must not limit the
// step size of the RG running when the component is part of a larger
// parameter (here a complex number).
BOOST_AUTO_TEST_CASE(test_noise_in_zero_component)
{
   Eigen::ArrayXd start(2);
   start << 0.3, 0.;

   // without the parameter blocks, the noise limits the step size
   Noisy_complex_model per_component(false);
   per_component.set(start);
   BOOST_CHECK_THROW(per_component.run_to(1e16), RGIntegrationError);

   Noisy_complex_model blocks(true);
   blocks.set(start);
   BOOST_REQUIRE_NO_THROW(blocks.run_to(1e16));

   // analytic solution: 1/re^2 = 1/re0^2 - 0.2 ln(Q/Q0)
   const double re =
      1. / std::sqrt(1. / (0.3 * 0.3) - 0.2 * std::log(1e16 / 100.));
   BOOST_CHECK_CLOSE_FRACTION(blocks.get()(0), re, 1e-5);
   BOOST_CHECK_SMALL(blocks.get()(1), 1e-14);
}
