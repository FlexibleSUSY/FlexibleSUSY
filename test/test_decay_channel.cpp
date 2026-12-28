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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_decay_channel

#include <boost/test/unit_test.hpp>

#include "cxx_qft/fields.hpp"
#include "decays/decay.hpp"
#include "decays/decay_channel.hpp"
#include "decays/decay_table_row.hpp"
#include "error.hpp"
#include "multiindex.hpp"
#include "type_list.hpp"

#include <array>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

using namespace flexiblesusy;

namespace
{

using cxx_diagrams::field_indices;
using cxx_diagrams::fields::bar;
using cxx_diagrams::fields::conj;
using cxx_diagrams::fields::ParticleColorRep;
using cxx_diagrams::fields::ParticleType;

/// a field with the given number of generations, Goldstone bosons and
/// PDG codes; Id makes the types distinct
template <int Id, ParticleType Type, bool SelfConjugate, int N, int NGoldstones,
          int... Pdgids>
struct Field {
   static constexpr auto particleType = Type;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   static constexpr Index_bounds<(N > 1 ? 1 : 0)> index_bounds{};
   static constexpr int numberOfGenerations = N;
   static constexpr int numberOfGoldstones = NGoldstones;
   static constexpr std::array<bool, N> sm_flags{};
   static constexpr int numberOfFieldIndices = N > 1 ? 1 : 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, N> pdgids{Pdgids...};
   using lorentz_conjugate =
      std::conditional_t<SelfConjugate, Field,
                         std::conditional_t<Type == ParticleType::fermion,
                                            bar<Field>, conj<Field>>>;
};

using H = Field<1, ParticleType::scalar, true, 3, 1, 0, 25, 35>; // G, h, H
using A = Field<2, ParticleType::scalar, true, 2, 1, 0, 36>;     // G, A
using S = Field<3, ParticleType::scalar, false, 1, 0, 1000006>;
using Chi = Field<4, ParticleType::fermion, true, 2, 0, 1000022, 1000023>;
using Fu = Field<5, ParticleType::fermion, false, 3, 0, 2, 4, 6>;
using Ft = Field<6, ParticleType::fermion, false, 1, 0, 6>; // top only
using VZ = Field<7, ParticleType::vector, true, 1, 0, 23>;
using VW = Field<8, ParticleType::vector, false, 1, 0, -24>;

/// a complex scalar with the given colour representation
template <ParticleColorRep Rep>
struct Coloured : Field<9, ParticleType::scalar, false, 1, 0, 9000001> {
   static constexpr auto colorRep = Rep;
};

using C1 = Coloured<ParticleColorRep::singlet>;
using C3 = Coloured<ParticleColorRep::triplet>;
using C3b = Coloured<ParticleColorRep::anti_triplet>;
using C8 = Coloured<ParticleColorRep::octet>;

/// input pole mass of the Z boson, as the physical mass of VZ
constexpr double mz_pole = 91.;

/// physical masses of the fields
template <class F>
const std::array<double, F::numberOfGenerations> masses{};
template <>
const std::array<double, 3> masses<H>{91., 125., 300.};
template <>
const std::array<double, 2> masses<A>{91., 150.};
template <>
const std::array<double, 1> masses<S>{200.};
template <>
const std::array<double, 2> masses<Chi>{50., 60.};
template <>
const std::array<double, 3> masses<Fu>{0.002, 1.3, 173.};
template <>
const std::array<double, 1> masses<Ft>{173.};
template <>
const std::array<double, 1> masses<VZ>{91.};
template <>
const std::array<double, 1> masses<VW>{80.};

/// context returning the physical masses of the fields
struct Context {
   template <class F>
   double physical_mass(const typename field_indices<F>::type& indices) const
   {
      using Bare = typename cxx_diagrams::remove_lorentz_conjugation<F>::type;
      return masses<Bare>[F::numberOfFieldIndices > 0 ? indices[0] : 0];
   }
};

/// records the calculated channels and returns a width that depends on
/// the generations
struct Decays_calculator {
   std::vector<std::pair<int, int>> calls;

   template <class In, class Out1, class Out2>
   double get_partial_width(const Context& /* context */,
                            const typename field_indices<In>::type& /* in */,
                            const typename field_indices<Out1>::type& out1,
                            const typename field_indices<Out2>::type& out2)
   {
      const int g1 = Out1::numberOfFieldIndices > 0 ? out1[0] : 0;
      const int g2 = Out2::numberOfFieldIndices > 0 ? out2[0] : 0;
      calls.emplace_back(g1, g2);
      return 1. + g1 + 10. * g2;
   }
};

/// final states of the decays, each sorted
std::set<std::vector<int>> final_states(const Decays_list& decays)
{
   std::set<std::vector<int>> result;
   for (const auto& d : decays) {
      result.insert(d.first);
   }
   return result;
}

} // anonymous namespace

static_assert(is_off_shell_decay_allowed<H, conj<VW>, VW>());
static_assert(is_off_shell_decay_allowed<H, VW, conj<VW>>());
static_assert(is_off_shell_decay_allowed<H, VZ, VZ>());
static_assert(is_off_shell_decay_allowed<H, bar<Fu>, Fu>());
static_assert(is_off_shell_decay_allowed<A, bar<Fu>, Fu>());
static_assert(!is_off_shell_decay_allowed<A, VZ, VZ>());
static_assert(!is_off_shell_decay_allowed<H, Chi, Chi>());
static_assert(!is_off_shell_decay_allowed<H, Fu, Fu>());
static_assert(!is_off_shell_decay_allowed<H, bar<Ft>, Ft>());
static_assert(!is_off_shell_decay_allowed<H, S, conj<S>>());

// squared colour factors, averaged over the initial colours, in both orders
// of the final state; other combinations, e.g. 3 -> 1 8, don't compile
static_assert(squared_color_generator<C1, C1, C1>() == 1.);
static_assert(squared_color_generator<C1, C3, C3b>() == 3.);
static_assert(squared_color_generator<C1, C8, C8>() == 8.);
static_assert(squared_color_generator<C3, C3, C1>() == 1.);
static_assert(squared_color_generator<C3, C3, C8>() == 16 / 3.);
static_assert(squared_color_generator<C3, C8, C3>() == 16 / 3.);
static_assert(squared_color_generator<C3b, C1, C3b>() == 1.);
static_assert(squared_color_generator<C3b, C3b, C8>() == 16 / 3.);
static_assert(squared_color_generator<C3b, C8, C3b>() == 16 / 3.);
static_assert(squared_color_generator<C8, C3, C3b>() == 2.);

/// identical final state fields: (i, j) and (j, i) are calculated once
BOOST_AUTO_TEST_CASE(test_identical_final_states)
{
   Decays_calculator calculator;
   Decays_list decays(25);
   add_decay_channel<H, Chi, Chi>(calculator, Context{}, mz_pole, {1}, decays);

   const std::vector<std::pair<int, int>> expected{{0, 0}, {0, 1}, {1, 1}};
   BOOST_TEST(calculator.calls == expected);
   const std::set<std::vector<int>> states{
      {1000022, 1000022}, {1000022, 1000023}, {1000023, 1000023}};
   BOOST_TEST(final_states(decays) == states);
   BOOST_CHECK_EQUAL(decays.get_decay({1000022, 1000023}).get_width(), 11.);
}

/// Goldstone bosons and decays of a particle into itself are skipped
BOOST_AUTO_TEST_CASE(test_goldstones_and_self_decays)
{
   Decays_calculator calculator;
   Decays_list decays(35);
   add_decay_channel<H, H, H>(calculator, Context{}, mz_pole, {2}, decays);

   const std::vector<std::pair<int, int>> expected{{1, 1}};
   BOOST_TEST(calculator.calls == expected);

   Decays_calculator calculator2;
   Decays_list decays2(35);
   add_decay_channel<H, A, VZ>(calculator2, Context{}, mz_pole, {2}, decays2);
   const std::vector<std::pair<int, int>> expected2{{1, 0}};
   BOOST_TEST(calculator2.calls == expected2);
}

/// closed channels are skipped, unless off-shell decays are allowed
BOOST_AUTO_TEST_CASE(test_thresholds)
{
   Decays_calculator calculator;
   Decays_list decays(36);
   add_decay_channel<A, S, conj<S>>(calculator, Context{}, mz_pole, {1}, decays);
   BOOST_TEST(calculator.calls.empty());

   // h -> W W and h -> Z Z below the threshold
   Decays_calculator calculator2;
   Decays_list decays2(25);
   add_decay_channel<H, conj<VW>, VW>(calculator2, Context{}, mz_pole, {1}, decays2);
   add_decay_channel<H, VZ, VZ>(calculator2, Context{}, mz_pole, {1}, decays2);
   BOOST_CHECK_EQUAL(calculator2.calls.size(), 2);
   const std::set<std::vector<int>> states{{-24, 24}, {23, 23}};
   BOOST_TEST(final_states(decays2) == states);

   // A -> t t below the threshold, all generations
   Decays_calculator calculator3;
   Decays_list decays3(36);
   add_decay_channel<A, bar<Fu>, Fu>(calculator3, Context{}, mz_pole, {1}, decays3);
   BOOST_CHECK_EQUAL(calculator3.calls.size(), 9);
   BOOST_CHECK(final_states(decays3).count({-6, 6}) == 1);

   // a single-generation top quark is checked against the threshold
   Decays_calculator calculator4;
   Decays_list decays4(36);
   add_decay_channel<A, bar<Ft>, Ft>(calculator4, Context{}, mz_pole, {1}, decays4);
   BOOST_TEST(calculator4.calls.empty());
}

/// the threshold of a channel with a Z boson uses the input Z pole mass,
/// as the width does, not the physical (recomputed) mass of VZ (91 GeV)
BOOST_AUTO_TEST_CASE(test_threshold_with_input_mz)
{
   // H(300) -> A(150) Z: open with M_Z = 91 or 140 GeV, closed with 160 GeV
   for (const auto& [mz, open] : {std::pair{91., true}, std::pair{140., true},
                                  std::pair{160., false}}) {
      Decays_calculator calculator;
      Decays_list decays(35);
      add_decay_channel<H, A, VZ>(calculator, Context{}, mz, {2}, decays);
      BOOST_TEST(calculator.calls.empty() == !open);
   }
}

/// rows of the decay table: one for each generation except the Goldstone
/// bosons, in the order of the decaying fields
BOOST_AUTO_TEST_CASE(test_decay_table_rows)
{
   using Decay_fields = type_list<H, S, Chi, A>;

   static_assert(number_of_decay_table_rows_of<Decay_fields>() == 6);
   static_assert(first_decay_table_row<H, Decay_fields>() == 0);
   static_assert(first_decay_table_row<S, Decay_fields>() == 2);
   static_assert(first_decay_table_row<Chi, Decay_fields>() == 3);
   static_assert(first_decay_table_row<A, Decay_fields>() == 5);

   BOOST_CHECK_EQUAL((decay_table_row<H, Decay_fields>({1})), 0);
   BOOST_CHECK_EQUAL((decay_table_row<H, Decay_fields>({2})), 1);
   BOOST_CHECK_EQUAL((decay_table_row<S, Decay_fields>({})), 2);
   BOOST_CHECK_EQUAL((decay_table_row<Chi, Decay_fields>({0})), 3);
   BOOST_CHECK_EQUAL((decay_table_row<Chi, Decay_fields>({1})), 4);
   BOOST_CHECK_EQUAL((decay_table_row<A, Decay_fields>({1})), 5);

   // Goldstone bosons and generations out of range have no row
   BOOST_CHECK_THROW((decay_table_row<H, Decay_fields>({0})), OutOfBoundsError);
   BOOST_CHECK_THROW((decay_table_row<A, Decay_fields>({0})), OutOfBoundsError);
   BOOST_CHECK_THROW((decay_table_row<H, Decay_fields>({3})), OutOfBoundsError);
   BOOST_CHECK_THROW((decay_table_row<Chi, Decay_fields>({-1})),
                     OutOfBoundsError);
}
