
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SM_no_convergence_output

#include <boost/test/unit_test.hpp>

#include "SM_input_parameters.hpp"
#include "SM_observables.hpp"
#include "SM_slha_io.hpp"
#include "SM_two_scale_spectrum_generator.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <sstream>
#include <string>
#include <tuple>

using namespace flexiblesusy;

namespace
{

struct Output {
   bool no_convergence{false};
   bool model_has_problem{false};
   std::string slha{};
};

/// runs the spectrum generator and returns the output of SM_slha_io::fill()
Output run(double max_iterations, double force_output)
{
   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1e-8);
   settings.set(Spectrum_generator_settings::max_iterations, max_iterations);
   settings.set(Spectrum_generator_settings::force_output, force_output);

   SM_input_parameters input;
   input.LambdaIN = 0.25;
   input.Qin = 1000;
   input.QEWSB = 173.34;

   const softsusy::QedQcd qedqcd;

   SM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   const auto models = spectrum_generator.get_models_slha();
   const auto& problems = spectrum_generator.get_problems();

   SM_slha_io slha_io;
   slha_io.fill(problems, models, qedqcd, SM_scales{}, SM_observables{},
                settings, FlexibleDecay_settings{});

   std::ostringstream ostr;
   slha_io.write_to_stream(ostr);

   return {problems.no_convergence(),
           std::get<0>(models).get_problems().have_problem(), ostr.str()};
}

bool contains(const std::string& str, const std::string& part)
{
   return str.find(part) != std::string::npos;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_converged)
{
   const auto output = run(0, 0);

   BOOST_REQUIRE(!output.no_convergence);
   BOOST_CHECK(!contains(output.slha, "no convergence"));
   BOOST_CHECK(contains(output.slha, "Block MASS"));
}

/// the missing convergence is a problem of the solver, not of the model
BOOST_AUTO_TEST_CASE(test_no_convergence)
{
   const auto output = run(1, 0);

   BOOST_REQUIRE(output.no_convergence);
   BOOST_REQUIRE(!output.model_has_problem);
   BOOST_CHECK(contains(output.slha, "no convergence"));
   BOOST_CHECK(!contains(output.slha, "Block MASS"));
   BOOST_CHECK(!contains(output.slha, "Block gauge"));
}

BOOST_AUTO_TEST_CASE(test_no_convergence_force_output)
{
   const auto output = run(1, 1);

   BOOST_REQUIRE(output.no_convergence);
   BOOST_CHECK(contains(output.slha, "no convergence"));
   BOOST_CHECK(contains(output.slha, "Block MASS"));
}
