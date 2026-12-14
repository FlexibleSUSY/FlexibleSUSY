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
#define BOOST_TEST_MODULE test_MSSM_cxx_qft_fields

#include <boost/test/unit_test.hpp>

#include <type_traits>

#include "cxx_qft/MSSM_fields.hpp"
#include "cxx_qft/fields.hpp"
#include "cxx_qft/standard_model_fields.hpp"

// The Lorentz conjugation of self-conjugate fields and the traits
// is_scalar, is_fermion, is_vector, is_ghost are defined generically in
// src/cxx_qft/fields.hpp from the members of the generated field types.

using namespace flexiblesusy;
using namespace flexiblesusy::cxx_diagrams::fields;

namespace
{

template <class Field>
using bar_t = typename bar<Field>::type;
template <class Field>
using conj_t = typename conj<Field>::type;

namespace mssm = MSSM_cxx_diagrams::fields;
namespace sm = standard_model_cxx_diagrams::fields;

// self-conjugate fields
static_assert(std::is_same_v<bar_t<mssm::Chi>, mssm::Chi>);
static_assert(std::is_same_v<bar_t<mssm::Glu>, mssm::Glu>);
static_assert(std::is_same_v<conj_t<mssm::hh>, mssm::hh>);
static_assert(std::is_same_v<conj_t<mssm::Ah>, mssm::Ah>);
static_assert(std::is_same_v<conj_t<mssm::VZ>, mssm::VZ>);
static_assert(std::is_same_v<conj_t<mssm::VP>, mssm::VP>);
static_assert(std::is_same_v<conj_t<mssm::VG>, mssm::VG>);
static_assert(std::is_same_v<conj_t<sm::hh>, sm::hh>);
static_assert(std::is_same_v<conj_t<sm::VZ>, sm::VZ>);

// fields that are not self-conjugate
static_assert(std::is_same_v<bar_t<mssm::Fe>, bar<mssm::Fe>>);
static_assert(std::is_same_v<bar_t<mssm::Cha>, bar<mssm::Cha>>);
static_assert(std::is_same_v<bar_t<mssm::gWm>, bar<mssm::gWm>>);
static_assert(std::is_same_v<conj_t<mssm::Hpm>, conj<mssm::Hpm>>);
static_assert(std::is_same_v<conj_t<mssm::Sd>, conj<mssm::Sd>>);
static_assert(std::is_same_v<conj_t<mssm::VWm>, conj<mssm::VWm>>);
static_assert(std::is_same_v<conj_t<sm::Hp>, conj<sm::Hp>>);
static_assert(std::is_same_v<bar_t<sm::Fe>, bar<sm::Fe>>);
static_assert(std::is_same_v<mssm::Fe::lorentz_conjugate, bar<mssm::Fe>>);

// double conjugation
static_assert(std::is_same_v<bar_t<bar_t<mssm::Fe>>, mssm::Fe>);
static_assert(std::is_same_v<conj_t<conj_t<mssm::Hpm>>, mssm::Hpm>);
static_assert(std::is_same_v<bar_t<bar_t<mssm::Chi>>, mssm::Chi>);

// a self-conjugate field is only conjugated with bar if it is a
// fermion or ghost, and with conj otherwise
static_assert(std::is_same_v<conj_t<mssm::Chi>, conj<mssm::Chi>>);
static_assert(std::is_same_v<bar_t<mssm::hh>, bar<mssm::hh>>);

// field types, also of conjugated fields
static_assert(is_scalar<mssm::hh>::value && is_scalar<conj<mssm::Hpm>>::value &&
              is_scalar<conj_t<mssm::Sd>>::value);
static_assert(!is_scalar<mssm::Chi>::value && !is_scalar<mssm::VZ>::value);
static_assert(is_fermion<mssm::Chi>::value &&
              is_fermion<bar_t<mssm::Chi>>::value &&
              is_fermion<bar<mssm::Fe>>::value);
static_assert(!is_fermion<mssm::hh>::value && !is_fermion<mssm::gG>::value);
static_assert(is_vector<mssm::VZ>::value && is_vector<conj<mssm::VWm>>::value);
static_assert(!is_vector<mssm::Hpm>::value);
static_assert(is_ghost<mssm::gG>::value && is_ghost<bar<mssm::gWm>>::value);
static_assert(!is_ghost<mssm::VG>::value);
static_assert(is_scalar<sm::hh>::value && is_fermion<sm::Fv>::value &&
              is_vector<sm::VWp>::value && is_ghost<sm::gWpC>::value);

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_field_traits)
{
   // the checks are done at compile time
   BOOST_CHECK(is_fermion<mssm::Chi>::value);
}
