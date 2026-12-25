#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_GrimusNeufeld_slha_mixing_blocks

#include <boost/test/unit_test.hpp>

#include <complex>
#include <sstream>
#include <string>

#include "GrimusNeufeld_model_slha.hpp"
#include "GrimusNeufeld_slha_io.hpp"

using namespace flexiblesusy;

namespace
{

/// SLHA output for a neutrino mixing matrix Un, which is complex or real
std::string write_spectrum(bool write_sm_masses, bool force_positive_masses,
                           bool complex_mixing)
{
   GrimusNeufeld_slha model;
   model.do_calculate_sm_pole_masses(write_sm_masses);

   auto& un = model.get_physical_slha().Un;
   un.setIdentity();
   if (complex_mixing) {
      un(3, 3) = std::complex<double>(0., 1.);
   }

   GrimusNeufeld_slha_io slha_io;
   slha_io.set_print_imaginary_parts_of_majorana_mixings(force_positive_masses);
   slha_io.set_spectrum(model);

   std::ostringstream ostr;
   slha_io.write_to_stream(ostr);
   return ostr.str();
}

int count(const std::string& str, const std::string& pattern)
{
   int n = 0;
   for (auto pos = str.find(pattern); pos != std::string::npos;
        pos = str.find(pattern, pos + pattern.size())) {
      n++;
   }
   return n;
}

} // anonymous namespace

// The imaginary part of the mixing matrix of the (Majorana) neutrinos is
// written only together with its real part (bug: IMUn was written without
// Un when the SM masses and mixings weren't written)
BOOST_AUTO_TEST_CASE(test_imaginary_part_of_neutrino_mixing)
{
   for (const bool write_sm_masses : {false, true}) {
      for (const bool force_positive_masses : {false, true}) {
         for (const bool complex_mixing : {false, true}) {
            const std::string output = write_spectrum(
               write_sm_masses, force_positive_masses, complex_mixing);
            const int n_real = write_sm_masses ? 1 : 0;
            const int n_imag =
               write_sm_masses && (force_positive_masses || complex_mixing) ? 1
                                                                            : 0;

            BOOST_TEST_CONTEXT("write SM masses: "
                               << write_sm_masses
                               << ", positive masses: " << force_positive_masses
                               << ", complex mixing: " << complex_mixing)
            {
               BOOST_TEST(count(output, "Block Un\n") == n_real);
               BOOST_TEST(count(output, "Block IMUn\n") == n_imag);
            }
         }
      }
   }
}
