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
#define BOOST_TEST_MODULE test_final_state_vector_mass

#include <boost/test/unit_test.hpp>

#include "cxx_qft/fields.hpp"
#include "decays/decay.hpp"
#include "multiindex.hpp"

#include <array>
#include <type_traits>

using namespace flexiblesusy;

namespace
{

using cxx_diagrams::field_indices;
using cxx_diagrams::fields::conj;
using cxx_diagrams::fields::ParticleColorRep;
using cxx_diagrams::fields::ParticleType;

/// a vector field with the given number of generations and PDG codes
template <int Id, bool Massless, bool SelfConjugate, int N, int... Pdgids>
struct Vector {
   static constexpr auto particleType = ParticleType::vector;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = Massless;
   static constexpr Index_bounds<(N > 1 ? 1 : 0)> index_bounds{};
   static constexpr int numberOfGenerations = N;
   static constexpr std::array<bool, N> sm_flags{};
   static constexpr int numberOfFieldIndices = N > 1 ? 1 : 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, N> pdgids{Pdgids...};
   using lorentz_conjugate =
      std::conditional_t<SelfConjugate, Vector, conj<Vector>>;
};

using VP = Vector<1, true, true, 1, 22>;
using VZ = Vector<2, false, true, 1, 23>;
using VWm = Vector<3, false, false, 1, -24>;
using VZZp = Vector<4, false, true, 2, 23, 32>; // Z and Z' in one field

/// a neutral scalar with the PDG code 23, which must not be taken for a Z
struct S23 {
   static constexpr auto particleType = ParticleType::scalar;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   static constexpr Index_bounds<0> index_bounds{};
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{23};
   using lorentz_conjugate = S23;
};

/// context returning 100 + generation as the physical mass of every field
struct Context {
   template <class F>
   double physical_mass(const typename field_indices<F>::type& indices) const
   {
      return 100. + (F::numberOfFieldIndices > 0 ? indices[0] : 0);
   }
};

constexpr double mz_pole = 91.1876;

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_final_state_vector_mass)
{
   const Context context;

   BOOST_CHECK_EQUAL(final_state_vector_mass<VP>(context, mz_pole, {}), 0.);
   BOOST_CHECK_EQUAL(final_state_vector_mass<VZ>(context, mz_pole, {}),
                     mz_pole);
   BOOST_CHECK_EQUAL(final_state_vector_mass<VWm>(context, mz_pole, {}), 100.);
   BOOST_CHECK_EQUAL(final_state_vector_mass<conj<VWm>>(context, mz_pole, {}),
                     100.);
   BOOST_CHECK_EQUAL(final_state_vector_mass<VZZp>(context, mz_pole, {0}),
                     mz_pole);
   BOOST_CHECK_EQUAL(final_state_vector_mass<VZZp>(context, mz_pole, {1}),
                     101.);
}

BOOST_AUTO_TEST_CASE(test_final_state_mass)
{
   const Context context;

   BOOST_CHECK_EQUAL(final_state_mass<VP>(context, mz_pole, {}), 0.);
   BOOST_CHECK_EQUAL(final_state_mass<VZ>(context, mz_pole, {}), mz_pole);
   BOOST_CHECK_EQUAL(final_state_mass<VZZp>(context, mz_pole, {1}), 101.);
   BOOST_CHECK_EQUAL(final_state_mass<S23>(context, mz_pole, {}), 100.);
}
