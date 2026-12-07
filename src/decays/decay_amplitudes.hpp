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

#ifndef DECAY_AMPLITUDES_SRC_H
#define DECAY_AMPLITUDES_SRC_H

#include <complex>
#include <limits>

#include "cxx_qft/fields.hpp"

namespace flexiblesusy {

/**
 * @class Decay_amplitude_SSS
 * @brief generic amplitude for the decay of a scalar into two scalars
 */
struct Decay_amplitude_SSS {
   double m_decay {0.};
   double m_scalar_1 {0.};
   double m_scalar_2 {0.};
   std::complex<double> form_factor {0.};

   double square() const;
   Decay_amplitude_SSS operator+=(Decay_amplitude_SSS const& amp) {
      form_factor += amp.form_factor;
      return *this;
   }
};
Decay_amplitude_SSS operator*(std::complex<double>, Decay_amplitude_SSS const&);
Decay_amplitude_SSS operator*(Decay_amplitude_SSS const&, std::complex<double>);

/**
 * @class Decay_amplitude_SSV
 * @brief generic amplitude for the decay of a scalar into a scalar and vector
 */
struct Decay_amplitude_SSV {
   double m_decay {0.};
   double m_scalar {0.};
   double m_vector {0.};
   double massless_vector_threshold{std::numeric_limits<double>::epsilon()};
   std::complex<double> form_factor {0.};

   double square() const;
   Decay_amplitude_SSV operator+=(Decay_amplitude_SSV const& amp) {
      form_factor += amp.form_factor;
      return *this;
   }
};
Decay_amplitude_SSV operator*(std::complex<double>, Decay_amplitude_SSV const&);
Decay_amplitude_SSV operator*(Decay_amplitude_SSV const&, std::complex<double>);

/**
 * @class Decay_amplitude_SVV
 * @brief generic amplitude for the decay of a scalar into two vectors
 */
struct Decay_amplitude_SVV {
   double m_decay {0.};
   double m_vector_1 {0.};
   double m_vector_2 {0.};
   double massless_vector_threshold{std::numeric_limits<double>::epsilon()};
   std::complex<double> form_factor_g {0.};
   std::complex<double> form_factor_11 {0.};
   std::complex<double> form_factor_12 {0.};
   std::complex<double> form_factor_21 {0.};
   std::complex<double> form_factor_22 {0.};
   std::complex<double> form_factor_eps {0.};

   double square() const;
   /// relative violation of the Ward identity (0 if the check doesn't apply)
   double ward_identity_violation() const;
   Decay_amplitude_SVV operator+=(Decay_amplitude_SVV const& amp) {
      form_factor_g += amp.form_factor_g;
      form_factor_11 += amp.form_factor_11;
      form_factor_12 += amp.form_factor_12;
      form_factor_21 += amp.form_factor_21;
      form_factor_22 += amp.form_factor_22;
      form_factor_eps += amp.form_factor_eps;
      return *this;
   }
};
Decay_amplitude_SVV operator*(std::complex<double>, Decay_amplitude_SVV const&);
Decay_amplitude_SVV operator*(Decay_amplitude_SVV const&, std::complex<double>);

/**
 * @class Decay_amplitude_SFF
 * @brief generic amplitude for the decay of a scalar into two fermions
 */
struct Decay_amplitude_SFF {
   double m_decay {0.};
   double m_fermion_1 {0.};
   double m_fermion_2 {0.};
   std::complex<double> form_factor_left {0.};
   std::complex<double> form_factor_right {0.};

   double square() const;
   Decay_amplitude_SFF operator+=(Decay_amplitude_SFF const& amp) {
      form_factor_left += amp.form_factor_left;
      form_factor_right += amp.form_factor_right;
      return *this;
   }
};
Decay_amplitude_SFF operator*(std::complex<double>, Decay_amplitude_SFF const&);
Decay_amplitude_SFF operator*(Decay_amplitude_SFF const&, std::complex<double>);

/**
 * @class Decay_amplitude_FFS
 * @brief generic amplitude for the decay of a fermion into a fermion and scalar
 */
struct Decay_amplitude_FFS {
   double m_decay {0.};
   double m_fermion {0.};
   double m_scalar {0.};
   std::complex<double> form_factor_left {0.};
   std::complex<double> form_factor_right {0.};

   double square() const;
   Decay_amplitude_FFS operator+=(Decay_amplitude_FFS const& amp) {
      form_factor_left += amp.form_factor_left;
      form_factor_right += amp.form_factor_right;
      return *this;
   }
};
Decay_amplitude_FFS operator*(std::complex<double>, Decay_amplitude_FFS const&);
Decay_amplitude_FFS operator*(Decay_amplitude_FFS const&, std::complex<double>);

/**
 * @class Decay_amplitude_FFV
 * @brief generic amplitude for the decay of a fermion into a fermion and vector
 *
 * Amplitude ubar(p_f) Gamma^mu u(p) epsilon^*_mu with
 * Gamma^mu = gamma^mu (form_factor_gam_left P_L + form_factor_gam_right P_R)
 *          + p^mu (form_factor_p_1 P_L + form_factor_p_2 P_R),
 * where p is the momentum of the decaying fermion.
 */
struct Decay_amplitude_FFV {
   double m_decay {0.};
   double m_fermion {0.};
   double m_vector {0.};
   double massless_vector_threshold{std::numeric_limits<double>::epsilon()};
   std::complex<double> form_factor_gam_left {0.};
   std::complex<double> form_factor_gam_right {0.};
   std::complex<double> form_factor_p_1 {0.};
   std::complex<double> form_factor_p_2 {0.};

   double square() const;
   Decay_amplitude_FFV operator+=(Decay_amplitude_FFV const& amp) {
      form_factor_gam_left += amp.form_factor_gam_left;
      form_factor_gam_right += amp.form_factor_gam_right;
      form_factor_p_1 += amp.form_factor_p_1;
      form_factor_p_2 += amp.form_factor_p_2;
      return *this;
   }
};
Decay_amplitude_FFV operator*(std::complex<double>, Decay_amplitude_FFV const&);
Decay_amplitude_FFV operator*(Decay_amplitude_FFV const&, std::complex<double>);

/**
 * @class Decay_amplitude_VSS
 * @brief generic amplitude for the decay of a vector into two scalars
 *
 * Tree-level amplitude form_factor * epsilon.(p_1 - p_2).
 */
struct Decay_amplitude_VSS {
   double m_decay{0.};
   double m_scalar_1{0.};
   double m_scalar_2{0.};
   std::complex<double> form_factor{0.};

   double square() const;
   Decay_amplitude_VSS operator+=(Decay_amplitude_VSS const& amp)
   {
      form_factor += amp.form_factor;
      return *this;
   }
};
Decay_amplitude_VSS operator*(std::complex<double>, Decay_amplitude_VSS const&);
Decay_amplitude_VSS operator*(Decay_amplitude_VSS const&, std::complex<double>);

/**
 * @class Decay_amplitude_VFF
 * @brief generic amplitude for the decay of a vector into two fermions
 *
 * Tree-level amplitude
 * ubar(p_1) epsilon.gamma (form_factor_left P_L + form_factor_right P_R)
 * v(p_2).
 */
struct Decay_amplitude_VFF {
   double m_decay{0.};
   double m_fermion_1{0.};
   double m_fermion_2{0.};
   std::complex<double> form_factor_left{0.};
   std::complex<double> form_factor_right{0.};

   double square() const;
   Decay_amplitude_VFF operator+=(Decay_amplitude_VFF const& amp)
   {
      form_factor_left += amp.form_factor_left;
      form_factor_right += amp.form_factor_right;
      return *this;
   }
};
Decay_amplitude_VFF operator*(std::complex<double>, Decay_amplitude_VFF const&);
Decay_amplitude_VFF operator*(Decay_amplitude_VFF const&, std::complex<double>);

/**
 * @class Decay_amplitude_VVS
 * @brief generic amplitude for the decay of a vector into a vector and scalar
 *
 * Tree-level amplitude form_factor * epsilon.epsilon_1^*.
 */
struct Decay_amplitude_VVS {
   double m_decay{0.};
   double m_vector{0.};
   double m_scalar{0.};
   double massless_vector_threshold{std::numeric_limits<double>::epsilon()};
   std::complex<double> form_factor{0.};

   double square() const;
   Decay_amplitude_VVS operator+=(Decay_amplitude_VVS const& amp)
   {
      form_factor += amp.form_factor;
      return *this;
   }
};
Decay_amplitude_VVS operator*(std::complex<double>, Decay_amplitude_VVS const&);
Decay_amplitude_VVS operator*(Decay_amplitude_VVS const&, std::complex<double>);

/**
 * @class Decay_amplitude_VVV
 * @brief generic amplitude for the decay of a vector into two vectors
 *
 * Tree-level amplitude form_factor times the Lorentz structure of the
 * triple gauge vertex, g^{mu nu} (k_0 - k_1)^rho + cyclic.
 */
struct Decay_amplitude_VVV {
   double m_decay{0.};
   double m_vector_1{0.};
   double m_vector_2{0.};
   double massless_vector_threshold{std::numeric_limits<double>::epsilon()};
   std::complex<double> form_factor{0.};

   double square() const;
   Decay_amplitude_VVV operator+=(Decay_amplitude_VVV const& amp)
   {
      form_factor += amp.form_factor;
      return *this;
   }
};
Decay_amplitude_VVV operator*(std::complex<double>, Decay_amplitude_VVV const&);
Decay_amplitude_VVV operator*(Decay_amplitude_VVV const&, std::complex<double>);

template <typename Amplitude>
double square_amplitude(const Amplitude& a)
{
   return a.square();
}

namespace detail {

template <class Field_in, class Field_out_1, class Field_out_2>
struct Two_body_decay_amplitude_type { };
// @ModelName@_cxx_diagrams::fields::
template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_scalar<Field_in>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_1>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_SSS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_scalar<Field_in>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_1>::value &&
          cxx_diagrams::fields::is_vector<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_SSV;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_scalar<Field_in>::value &&
          cxx_diagrams::fields::is_vector<Field_out_1>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_SSV;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_scalar<Field_in>::value &&
          cxx_diagrams::fields::is_vector<Field_out_1>::value &&
          cxx_diagrams::fields::is_vector<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_SVV;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_scalar<Field_in>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_1>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_SFF;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_fermion<Field_in>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_1>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_FFS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_fermion<Field_in>::value &&
          cxx_diagrams::fields::is_scalar<Field_out_1>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_FFS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_fermion<Field_in>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_1>::value &&
          cxx_diagrams::fields::is_vector<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_FFV;
};

template <class Field_in, class Field_out_1, class Field_out_2>
requires (cxx_diagrams::fields::is_fermion<Field_in>::value &&
          cxx_diagrams::fields::is_vector<Field_out_1>::value &&
          cxx_diagrams::fields::is_fermion<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_FFV;
};

template <class Field_in, class Field_out_1, class Field_out_2>
   requires(cxx_diagrams::fields::is_vector<Field_in>::value &&
            cxx_diagrams::fields::is_scalar<Field_out_1>::value &&
            cxx_diagrams::fields::is_scalar<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_VSS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
   requires(cxx_diagrams::fields::is_vector<Field_in>::value &&
            cxx_diagrams::fields::is_fermion<Field_out_1>::value &&
            cxx_diagrams::fields::is_fermion<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_VFF;
};

template <class Field_in, class Field_out_1, class Field_out_2>
   requires(cxx_diagrams::fields::is_vector<Field_in>::value &&
            cxx_diagrams::fields::is_vector<Field_out_1>::value &&
            cxx_diagrams::fields::is_scalar<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_VVS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
   requires(cxx_diagrams::fields::is_vector<Field_in>::value &&
            cxx_diagrams::fields::is_scalar<Field_out_1>::value &&
            cxx_diagrams::fields::is_vector<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_VVS;
};

template <class Field_in, class Field_out_1, class Field_out_2>
   requires(cxx_diagrams::fields::is_vector<Field_in>::value &&
            cxx_diagrams::fields::is_vector<Field_out_1>::value &&
            cxx_diagrams::fields::is_vector<Field_out_2>::value)
struct Two_body_decay_amplitude_type<Field_in, Field_out_1, Field_out_2> {
   using type = Decay_amplitude_VVV;
};

} // namespace detail

/**
 * @class Decay_amplitude_type
 * @brief helper class to determine amplitude type for a given set of fields
 */
template <class... Fields>
requires (sizeof...(Fields) == 3)
struct Decay_amplitude_type {
   using type = typename detail::Two_body_decay_amplitude_type<Fields...>::type;
};

}

#endif
