#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_effective_coupling_list

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <streambuf>
#include <string>
#include <utility>

using namespace flexiblesusy;

namespace {

const std::pair<std::string, std::complex<double>> coupling {"", std::complex<double>(0.1, 0.2)};

// The coupling must not enter: both charge combinations are summed as widths.
EffectiveCoupling_list add_both_charges(int pdg1, int pdg2, double width1, double width2)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", std::array<int, 2>{pdg1, -pdg2}, coupling, width1);
   list.add_coupling("hh(1)", std::array<int, 2>{-pdg1, pdg2}, coupling, width2);
   return list;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_emu_width_is_sum_over_charges)
{
   const auto list = add_both_charges(11, 13, 0.3, 0.2);

   BOOST_CHECK_CLOSE_FRACTION(list[0].emu_width, 0.5, 1e-15);
   BOOST_CHECK_EQUAL(list[0].etau_width, 0.);
   BOOST_CHECK_EQUAL(list[0].mutau_width, 0.);
   BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.5, 1e-15);
}

BOOST_AUTO_TEST_CASE(test_etau_width_is_sum_over_charges)
{
   const auto list = add_both_charges(11, 15, 0.3, 0.2);

   BOOST_CHECK_CLOSE_FRACTION(list[0].etau_width, 0.5, 1e-15);
   BOOST_CHECK_EQUAL(list[0].emu_width, 0.);
   BOOST_CHECK_EQUAL(list[0].mutau_width, 0.);
   BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.5, 1e-15);
}

BOOST_AUTO_TEST_CASE(test_mutau_width_is_sum_over_charges)
{
   const auto list = add_both_charges(13, 15, 0.3, 0.2);

   BOOST_CHECK_CLOSE_FRACTION(list[0].mutau_width, 0.5, 1e-15);
   BOOST_CHECK_EQUAL(list[0].emu_width, 0.);
   BOOST_CHECK_EQUAL(list[0].etau_width, 0.);
   BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.5, 1e-15);
}

BOOST_AUTO_TEST_CASE(test_widths_of_different_particles_are_separate)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", std::array<int, 2>{11, -13}, coupling, 0.3);
   list.add_coupling("hh(2)", std::array<int, 2>{11, -13}, coupling, 0.7);

   BOOST_CHECK_CLOSE_FRACTION(list[0].emu_width, 0.3, 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(list[1].emu_width, 0.7, 1e-15);
}

BOOST_AUTO_TEST_CASE(test_flavour_diagonal_coupling_keeps_cp_parts)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", std::array<int, 2>{-15, 15}, coupling, 0.3);

   BOOST_CHECK_EQUAL(list[0].tautau.second, coupling.second);
}

namespace
{

using Real_member =
   std::pair<std::string, double> NeutralHiggsEffectiveCouplings::*;
using Complex_member = std::pair<std::string, std::complex<double>>
   NeutralHiggsEffectiveCouplings::*;

constexpr std::array<std::pair<std::array<int, 2>, Complex_member>, 9>
   complex_channels{{
      {{-1, 1}, &NeutralHiggsEffectiveCouplings::dd},
      {{-2, 2}, &NeutralHiggsEffectiveCouplings::uu},
      {{-3, 3}, &NeutralHiggsEffectiveCouplings::ss},
      {{-4, 4}, &NeutralHiggsEffectiveCouplings::cc},
      {{-5, 5}, &NeutralHiggsEffectiveCouplings::bb},
      {{-6, 6}, &NeutralHiggsEffectiveCouplings::tt},
      {{-11, 11}, &NeutralHiggsEffectiveCouplings::ee},
      {{-13, 13}, &NeutralHiggsEffectiveCouplings::mumu},
      {{-15, 15}, &NeutralHiggsEffectiveCouplings::tautau},
   }};

constexpr std::array<std::pair<std::array<int, 2>, Real_member>, 5>
   real_channels{{
      {{21, 21}, &NeutralHiggsEffectiveCouplings::gg},
      {{22, 22}, &NeutralHiggsEffectiveCouplings::gamgam},
      {{23, 23}, &NeutralHiggsEffectiveCouplings::ZZ},
      {{-24, 24}, &NeutralHiggsEffectiveCouplings::WW},
      {{22, 23}, &NeutralHiggsEffectiveCouplings::Zgam},
   }};

std::array<int, 2> swapped(std::array<int, 2> const& fs)
{
   return {fs[1], fs[0]};
}

} // anonymous namespace

/// Each flavour-diagonal fermion channel sets its own coupling, in
/// either order of the final-state particles, and only that one.
BOOST_AUTO_TEST_CASE(test_complex_channels_set_their_member)
{
   for (const bool swap : {false, true}) {
      for (std::size_t i = 0; i < complex_channels.size(); ++i) {
         const auto& [fs, member] = complex_channels[i];
         const std::pair<std::string, std::complex<double>> c{
            "ch" + std::to_string(i),
            {1. + static_cast<double>(i), -2. - static_cast<double>(i)}};
         EffectiveCoupling_list list;
         list.add_coupling("hh(1)", swap ? swapped(fs) : fs, c, 0.25);

         BOOST_REQUIRE_EQUAL(list.size(), 1);
         BOOST_CHECK_EQUAL(list[0].particle, "hh(1)");
         BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.25,
                                    1e-15);
         for (const auto& [fs2, member2] : complex_channels) {
            if (member2 == member) {
               BOOST_CHECK(list[0].*member2 == c);
            } else {
               BOOST_CHECK((list[0].*member2).first.empty());
               BOOST_CHECK_EQUAL((list[0].*member2).second,
                                 std::complex<double>());
            }
         }
         for (const auto& [fs2, member2] : real_channels) {
            BOOST_CHECK((list[0].*member2).first.empty());
         }
      }
   }
}

/// Each gauge-boson channel sets its own coupling, in either order of
/// the final-state particles, and only that one.
BOOST_AUTO_TEST_CASE(test_real_channels_set_their_member)
{
   for (const bool swap : {false, true}) {
      for (std::size_t i = 0; i < real_channels.size(); ++i) {
         const auto& [fs, member] = real_channels[i];
         const std::pair<std::string, double> c{"ch" + std::to_string(i),
                                                1. + static_cast<double>(i)};
         EffectiveCoupling_list list;
         list.add_coupling("hh(1)", swap ? swapped(fs) : fs, c, 0.25);

         BOOST_REQUIRE_EQUAL(list.size(), 1);
         BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.25,
                                    1e-15);
         for (const auto& [fs2, member2] : real_channels) {
            if (member2 == member) {
               BOOST_CHECK(list[0].*member2 == c);
            } else {
               BOOST_CHECK((list[0].*member2).first.empty());
               BOOST_CHECK_EQUAL((list[0].*member2).second, 0.);
            }
         }
         for (const auto& [fs2, member2] : complex_channels) {
            BOOST_CHECK((list[0].*member2).first.empty());
         }
      }
   }
}

/// A second coupling of the same channel replaces the first one, while
/// both partial widths are subtracted from the undetected width.
BOOST_AUTO_TEST_CASE(test_second_coupling_replaces_first)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", std::array<int, 2>{-5, 5},
                     std::pair<std::string, std::complex<double>>{"a", 1.},
                     0.1);
   list.add_coupling("hh(1)", std::array<int, 2>{5, -5},
                     std::pair<std::string, std::complex<double>>{"b", 2.},
                     0.2);
   list.add_coupling("hh(1)", std::array<int, 2>{22, 22},
                     std::pair<std::string, double>{"c", 3.}, 0.3);

   BOOST_REQUIRE_EQUAL(list.size(), 1);
   BOOST_CHECK_EQUAL(list[0].bb.first, "b");
   BOOST_CHECK_EQUAL(list[0].bb.second, std::complex<double>(2.));
   BOOST_CHECK_EQUAL(list[0].gamgam.second, 3.);
   BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), -0.6, 1e-15);
}

/// The particles are kept in the order in which they first appear.
BOOST_AUTO_TEST_CASE(test_particles_in_order_of_appearance)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(2)", std::array<int, 2>{21, 21},
                     std::pair<std::string, double>{"", 2.}, 0.);
   list.set_invisible_width("Ah(2)", 0.5);
   list.add_coupling("hh(1)", std::array<int, 2>{21, 21},
                     std::pair<std::string, double>{"", 1.}, 0.);
   list.add_coupling("hh(2)", std::array<int, 2>{-6, 6}, coupling, 0.);

   BOOST_REQUIRE_EQUAL(list.size(), 3);
   BOOST_CHECK_EQUAL(list[0].particle, "hh(2)");
   BOOST_CHECK_EQUAL(list[1].particle, "Ah(2)");
   BOOST_CHECK_EQUAL(list[2].particle, "hh(1)");
   BOOST_CHECK_EQUAL(list[0].gg.second, 2.);
   BOOST_CHECK_EQUAL(list[0].tt.second, coupling.second);
   BOOST_CHECK_EQUAL(list[2].gg.second, 1.);
}

BOOST_AUTO_TEST_CASE(test_invisible_width_set_and_added)
{
   EffectiveCoupling_list list;
   list.add_invisible_width("hh(1)", 0.25);
   list.add_invisible_width("hh(1)", 0.5);
   list.set_invisible_width("hh(2)", 0.125);
   list.set_invisible_width("hh(2)", 1.);
   list.add_invisible_width("hh(2)", 0.5);

   BOOST_REQUIRE_EQUAL(list.size(), 2);
   BOOST_CHECK_EQUAL(list[0].invWidth, 0.75);
   BOOST_CHECK_EQUAL(list[1].invWidth, 1.5);
}

/// An unknown final state still creates the entry of the particle, but
/// changes nothing in it.
BOOST_AUTO_TEST_CASE(test_unknown_channel_changes_nothing)
{
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", std::array<int, 2>{-5, 6}, coupling, 0.3);
   list.add_coupling("hh(1)", std::array<int, 2>{21, 21}, coupling,
                     0.3); // gauge bosons with a complex coupling
   list.add_coupling("hh(1)", std::array<int, 2>{-5, 5},
                     std::pair<std::string, double>{"x", 1.},
                     0.3); // fermions with a real coupling
   list.add_coupling("hh(1)", std::array<int, 2>{24, 24},
                     std::pair<std::string, double>{"x", 1.}, 0.3);

   BOOST_REQUIRE_EQUAL(list.size(), 1);
   BOOST_CHECK_EQUAL(list[0].get_undetected_width(), 0.);
   BOOST_CHECK(list[0].bb.first.empty());
   BOOST_CHECK(list[0].gg.first.empty());
   BOOST_CHECK(list[0].WW.first.empty());
}

namespace
{

/// returns what adding the final state fs writes to std::cerr
std::string warning_for_final_state(std::array<int, 2> const& fs)
{
   std::ostringstream captured;
   std::streambuf* const old = std::cerr.rdbuf(captured.rdbuf());
   EffectiveCoupling_list list;
   list.add_coupling("hh(1)", fs, coupling, 0.3);
   list.add_coupling("hh(1)", fs, std::pair<std::string, double>{"x", 1.}, 0.3);
   std::cerr.rdbuf(old);
   return captured.str();
}

} // anonymous namespace

/// Every final state without an entry is reported, also one with a BSM
/// particle: callers must pass only channels for which
/// is_effective_coupling_channel() holds.
BOOST_AUTO_TEST_CASE(test_unknown_channel_warns)
{
   for (auto const& fs : std::array<std::array<int, 2>, 5>{
           {{-15, -1000024}, {-15, 17}, {-15, 9000011}, {-3, 5}, {35, 35}}}) {
      const auto warning = warning_for_final_state(fs);
      BOOST_CHECK_MESSAGE(
         warning.find("unknown decay channel {" + std::to_string(fs[0]) + ", " +
                      std::to_string(fs[1]) + "}") != std::string::npos,
         "no warning for {" << fs[0] << ", " << fs[1] << "}");
   }
}

namespace
{

/// a fermion field with 5 members, the first 3 of them SM (as Fe in SMVLL)
struct Field_with_bsm_members {
   static constexpr int numberOfGenerations = 5;
   static constexpr int numberOfFieldIndices = 1;
   static constexpr std::array<bool, 5> sm_flags{true, true, true, false,
                                                 false};
};

bool is_channel(int i1, int i2, bool flavour_violation_allowed)
{
   return is_effective_coupling_channel<Field_with_bsm_members>(
      std::array<int, 1>{i1}, std::array<int, 1>{i2},
      flavour_violation_allowed);
}

} // anonymous namespace

/// Only SM members (1-3) of an SM fermion field are channels of
/// EffectiveCoupling_list; flavour violating ones only where allowed (leptons).
BOOST_AUTO_TEST_CASE(test_is_effective_coupling_channel)
{
   for (int i = 0; i < 3; ++i) {
      for (int k = 0; k < 3; ++k) {
         BOOST_CHECK(is_channel(i, k, true));
         BOOST_CHECK_EQUAL(is_channel(i, k, false), i == k);
      }
   }
   for (int i = 0; i < 5; ++i) {
      for (int k = 3; k < 5; ++k) {
         for (const bool fv : {true, false}) {
            BOOST_CHECK(!is_channel(i, k, fv));
            BOOST_CHECK(!is_channel(k, i, fv));
         }
      }
   }
}
