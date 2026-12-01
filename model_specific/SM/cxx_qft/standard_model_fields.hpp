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


/**
 * @file cxx_qft/SM_fields.hpp
 *
 * This file was generated with FlexibleSUSY 2.7.1 and SARAH 4.14.5 .
 */

#ifndef STANDARDMODEL_CXXQFT_FIELDS_H
#define STANDARDMODEL_CXXQFT_FIELDS_H

#include <array>

#include "cxx_qft/fields.hpp"

namespace flexiblesusy {
namespace standard_model_cxx_diagrams::fields {

using cxx_diagrams::fields::ParticleType;
using cxx_diagrams::fields::ParticleColorRep;
using cxx_diagrams::fields::conj;
using cxx_diagrams::fields::bar;

struct VG {
   static constexpr auto particleType = ParticleType::vector;
   static constexpr auto colorRep = ParticleColorRep::octet;
   static constexpr auto massless = true;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{21};
   using lorentz_conjugate = VG;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<VG>,
              "VG: one PDG code per generation required");

struct gG {
   static constexpr auto particleType = ParticleType::ghost;
   static constexpr auto colorRep = ParticleColorRep::octet;
   static constexpr auto massless = true;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename bar<gG>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<gG>,
              "gG: one PDG code per generation required");

struct Hp {
   static constexpr auto particleType = ParticleType::scalar;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 1;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename conj<Hp>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Hp>,
              "Hp: one PDG code per generation required");

struct Fv {
   static constexpr auto particleType = ParticleType::fermion;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = true;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int, 0>,
     boost::mpl::vector_c<int, 3>
   >;
   static constexpr int numberOfGenerations = 3;
   static constexpr std::array<bool, 3> sm_flags{true, true, true};
   static constexpr int numberOfFieldIndices = 1;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 3> pdgids{12, 14, 16};
   using lorentz_conjugate = typename bar<Fv>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Fv>,
              "Fv: one PDG code per generation required");

struct Ah {
   static constexpr auto particleType = ParticleType::scalar;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = Ah;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Ah>,
              "Ah: one PDG code per generation required");

struct hh {
   static constexpr auto particleType = ParticleType::scalar;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{25};
   using lorentz_conjugate = hh;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<hh>,
              "hh: one PDG code per generation required");

struct VP {
   static constexpr auto particleType = ParticleType::vector;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = true;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{22};
   using lorentz_conjugate = VP;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<VP>,
              "VP: one PDG code per generation required");

struct VZ {
   static constexpr auto particleType = ParticleType::vector;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{23};
   using lorentz_conjugate = VZ;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<VZ>,
              "VZ: one PDG code per generation required");

struct gP {
   static constexpr auto particleType = ParticleType::ghost;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = true;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename bar<gP>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<gP>,
              "gP: one PDG code per generation required");

struct gZ {
   static constexpr auto particleType = ParticleType::ghost;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 0;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename bar<gZ>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<gZ>,
              "gZ: one PDG code per generation required");

struct gWp {
   static constexpr auto particleType = ParticleType::ghost;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 1;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename bar<gWp>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<gWp>,
              "gWp: one PDG code per generation required");

struct gWpC {
   static constexpr auto particleType = ParticleType::ghost;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = -1;
   static constexpr std::array<int, 1> pdgids{0};
   using lorentz_conjugate = typename bar<gWpC>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<gWpC>,
              "gWpC: one PDG code per generation required");

struct Fd {
   static constexpr auto particleType = ParticleType::fermion;
   static constexpr auto colorRep = ParticleColorRep::triplet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int, 0>,
     boost::mpl::vector_c<int, 3>
   >;
   static constexpr int numberOfGenerations = 3;
   static constexpr std::array<bool, 3> sm_flags{true, true, true};
   static constexpr int numberOfFieldIndices = 1;
   static constexpr double electricCharge = -0.3333333333333333;
   static constexpr std::array<int, 3> pdgids{1, 3, 5};
   using lorentz_conjugate = typename bar<Fd>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Fd>,
              "Fd: one PDG code per generation required");

struct Fu {
   static constexpr auto particleType = ParticleType::fermion;
   static constexpr auto colorRep = ParticleColorRep::triplet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int, 0>,
     boost::mpl::vector_c<int, 3>
   >;
   static constexpr int numberOfGenerations = 3;
   static constexpr std::array<bool, 3> sm_flags{true, true, true};
   static constexpr int numberOfFieldIndices = 1;
   static constexpr double electricCharge = 0.6666666666666666;
   static constexpr std::array<int, 3> pdgids{2, 4, 6};
   using lorentz_conjugate = typename bar<Fu>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Fu>,
              "Fu: one PDG code per generation required");

struct Fe {
   static constexpr auto particleType = ParticleType::fermion;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int, 0>,
     boost::mpl::vector_c<int, 3>
   >;
   static constexpr int numberOfGenerations = 3;
   static constexpr std::array<bool, 3> sm_flags{true, true, true};
   static constexpr int numberOfFieldIndices = 1;
   static constexpr double electricCharge = -1;
   static constexpr std::array<int, 3> pdgids{11, 13, 15};
   using lorentz_conjugate = typename bar<Fe>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<Fe>,
              "Fe: one PDG code per generation required");

struct VWp {
   static constexpr auto particleType = ParticleType::vector;
   static constexpr auto colorRep = ParticleColorRep::singlet;
   static constexpr auto massless = false;
   using index_bounds = boost::mpl::pair<
     boost::mpl::vector_c<int>,
     boost::mpl::vector_c<int>
   >;
   static constexpr int numberOfGenerations = 1;
   static constexpr std::array<bool, 1> sm_flags{true};
   static constexpr int numberOfFieldIndices = 0;
   static constexpr double electricCharge = 1;
   static constexpr std::array<int, 1> pdgids{24};
   using lorentz_conjugate = typename conj<VWp>::type;
};
static_assert(cxx_diagrams::fields::has_one_pdgid_per_generation<VWp>,
              "VWp: one PDG code per generation required");

// Named fields
using Electron = Fe;

using scalars = boost::mpl::vector<Hp, Ah, hh>;
using fermions = boost::mpl::vector<Fv, Fd, Fu, Fe>;
using vectors = boost::mpl::vector<VG, VP, VZ, VWp>;
using ghosts = boost::mpl::vector<gG, gP, gZ, gWp, gWpC>;

} // namespace standard_model_cxx_diagrams::fields

namespace cxx_diagrams::fields{

// Fields that are their own Lorentz conjugates.
template<> struct conj<standard_model_cxx_diagrams::fields::VG> { using type = standard_model_cxx_diagrams::fields::VG; };
template<> struct conj<standard_model_cxx_diagrams::fields::Ah> { using type = standard_model_cxx_diagrams::fields::Ah; };
template<> struct conj<standard_model_cxx_diagrams::fields::hh> { using type = standard_model_cxx_diagrams::fields::hh; };
template<> struct conj<standard_model_cxx_diagrams::fields::VP> { using type = standard_model_cxx_diagrams::fields::VP; };
template<> struct conj<standard_model_cxx_diagrams::fields::VZ> { using type = standard_model_cxx_diagrams::fields::VZ; };

template<>
struct is_vector<flexiblesusy::standard_model_cxx_diagrams::fields::VG > : public std::true_type {};
template<>
struct is_ghost<flexiblesusy::standard_model_cxx_diagrams::fields::gG > : public std::true_type {};
template<>
struct is_scalar<flexiblesusy::standard_model_cxx_diagrams::fields::Hp > : public std::true_type {};
template<>
struct is_fermion<flexiblesusy::standard_model_cxx_diagrams::fields::Fv > : public std::true_type {};
template<>
struct is_scalar<flexiblesusy::standard_model_cxx_diagrams::fields::Ah > : public std::true_type {};
template<>
struct is_scalar<flexiblesusy::standard_model_cxx_diagrams::fields::hh > : public std::true_type {};
template<>
struct is_vector<flexiblesusy::standard_model_cxx_diagrams::fields::VP > : public std::true_type {};
template<>
struct is_vector<flexiblesusy::standard_model_cxx_diagrams::fields::VZ > : public std::true_type {};
template<>
struct is_ghost<flexiblesusy::standard_model_cxx_diagrams::fields::gP > : public std::true_type {};
template<>
struct is_ghost<flexiblesusy::standard_model_cxx_diagrams::fields::gZ > : public std::true_type {};
template<>
struct is_ghost<flexiblesusy::standard_model_cxx_diagrams::fields::gWp > : public std::true_type {};
template<>
struct is_ghost<flexiblesusy::standard_model_cxx_diagrams::fields::gWpC > : public std::true_type {};
template<>
struct is_fermion<flexiblesusy::standard_model_cxx_diagrams::fields::Fd > : public std::true_type {};
template<>
struct is_fermion<flexiblesusy::standard_model_cxx_diagrams::fields::Fu > : public std::true_type {};
template<>
struct is_fermion<flexiblesusy::standard_model_cxx_diagrams::fields::Fe > : public std::true_type {};
template<>
struct is_vector<flexiblesusy::standard_model_cxx_diagrams::fields::VWp > : public std::true_type {};


} // namespace cxx_diagrams::fields

} // namespace flexiblesusy

#endif
