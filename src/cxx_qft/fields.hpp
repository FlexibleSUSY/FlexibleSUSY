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

#ifndef CXXQFT_FIELDS_H
#define CXXQFT_FIELDS_H

#include <array>
#include <concepts>
#include <cstddef>
#include <tuple>
#include <type_traits>

#include "multiindex.hpp"

namespace flexiblesusy::cxx_diagrams {
   /** @brief Declare a type that can hold the field indices for any given field.
    * @returns `::type` evaluates to `std::array<int,int N>`.
    */
   template <class Field>
   struct field_indices {
      /** @b using keyword here is type alias
       * (see https://en.cppreference.com/w/cpp/language/type_alias).
       * It allows to use @code{.cpp}typename field_indices<Field>::type@endcode
       * to get @code{.cpp}std::array<int, Field::numberOfFieldIndices>@endcode
       * type in the code.
       */
      using type = std::array<int, Field::numberOfFieldIndices>;
   };

   /// field indices of the given generation of a field (the other
   /// indices, e.g. colour, are 0)
   template <class Field>
   constexpr typename field_indices<Field>::type
   generation_indices(int generation)
   {
      typename field_indices<Field>::type indices{};
      if constexpr (Field::numberOfGenerations > 1) {
         indices[0] = generation;
      }
      return indices;
   }

   namespace detail {
   /// number of indices of a field
   template <class Field>
   struct number_of_field_indices {
      static constexpr int value =
         std::tuple_size_v<typename field_indices<Field>::type>;
   };
   } // namespace detail

   /// total number of indices of the given fields
   template <class... Fields>
   constexpr int total_number_of_field_indices =
      (detail::number_of_field_indices<Fields>::value + ... + 0);

   /// index bounds of the given fields, one after the other
   template <class... Fields>
   constexpr auto concatenate_index_bounds()
   {
      static_assert(((Fields::index_bounds.lower.size() ==
                      static_cast<std::size_t>(
                         detail::number_of_field_indices<Fields>::value)) &&
                     ...),
                    "index bounds and number of field indices differ");
      Index_bounds<total_number_of_field_indices<Fields...>> result{};
      std::size_t pos = 0;
      const auto append = [&result, &pos](const auto& bounds) {
         for (std::size_t i = 0; i < bounds.lower.size(); ++i, ++pos) {
            result.lower[pos] = bounds.lower[i];
            result.upper[pos] = bounds.upper[i];
         }
      };
      (append(Fields::index_bounds), ...);
      return result;
   }

   /// whether the field with the given indices is an SM field (all
   /// field indices belong to the same generation, the first one decides)
   template <class Field>
   bool isSMField(const typename field_indices<Field>::type& indices) {
      if constexpr (Field::numberOfGenerations == 1) {
         return Field::sm_flags[0];
      } else {
         return Field::sm_flags[indices.front()];
      }
   }

   /// whether the field with the given indices is a Goldstone boson (the
   /// Goldstone bosons are the first generations of a field)
   template <class Field>
   bool isGoldstone(const typename field_indices<Field>::type& indices)
   {
      if constexpr (Field::numberOfGoldstones == 0) {
         return false;
      } else if constexpr (Field::numberOfGenerations == 1) {
         return true;
      } else {
         return indices.front() < Field::numberOfGoldstones;
      }
   }

   namespace fields
   {
   enum class ParticleType {
      scalar,
      fermion,
      vector,
      ghost
   };

   template<typename Field>
   concept is_massless = Field::massless;

   enum class ParticleColorRep {
      singlet,
      triplet,
      anti_triplet,
      sextet,
      octet
   };

   template <typename Field>
   concept is_singlet = Field::colorRep == ParticleColorRep::singlet;
   template <typename Field>
   concept is_triplet = Field::colorRep == ParticleColorRep::triplet;
   template <typename Field>
   concept is_anti_triplet = Field::colorRep == ParticleColorRep::anti_triplet;
   template <typename Field>
   concept is_octet = Field::colorRep == ParticleColorRep::octet;

   template<typename Field>
   constexpr ParticleColorRep color_conj() {
      if constexpr (is_triplet<Field>) {
         return ParticleColorRep::anti_triplet;
      } else if constexpr (is_anti_triplet<Field>) {
         return ParticleColorRep::triplet;
      } else {
         return Field::colorRep;
      }
   }

   /// checks that a field has one PDG code per generation
   template <class Field>
   concept has_one_pdgid_per_generation =
      Field::pdgids.size() ==
      static_cast<std::size_t>(Field::numberOfGenerations);

   /// PDG codes of the antiparticles
   template <std::size_t N>
   constexpr std::array<int, N> negated_pdgids(const std::array<int, N>& pdgids)
   {
      std::array<int, N> result{};
      for (std::size_t i = 0; i < N; ++i) {
         result[i] = -pdgids[i];
      }
      return result;
   }

   template<class Field>
   struct bar {
      static constexpr auto index_bounds = Field::index_bounds;
      static constexpr auto sm_flags = Field::sm_flags;
      using lorentz_conjugate = Field;
      using type = bar<Field>;

      static constexpr int numberOfGenerations = Field::numberOfGenerations;
      static constexpr int numberOfGoldstones = Field::numberOfGoldstones;
      static constexpr int numberOfFieldIndices = Field::numberOfFieldIndices;
      static constexpr double electricCharge = -Field::electricCharge;
      static constexpr auto particleType = Field::particleType;
      static constexpr auto colorRep = color_conj<Field>();
      static constexpr auto massless = Field::massless;
      static constexpr auto pdgids = negated_pdgids(Field::pdgids);
   };

   template<class Field>
   struct conj {
      static constexpr auto index_bounds = Field::index_bounds;
      static constexpr auto sm_flags = Field::sm_flags;
      using lorentz_conjugate = Field;
      using type = conj<Field>;

      static constexpr int numberOfGenerations = Field::numberOfGenerations;
      static constexpr int numberOfGoldstones = Field::numberOfGoldstones;
      static constexpr int numberOfFieldIndices = Field::numberOfFieldIndices;
      static constexpr double electricCharge = -Field::electricCharge;
      static constexpr auto particleType = Field::particleType;
      static constexpr auto colorRep = color_conj<Field>();
      static constexpr auto massless = Field::massless;
      static constexpr auto pdgids = negated_pdgids(Field::pdgids);
   };

   // Double Lorentz conjugation
   template <class Field>
   struct bar<bar<Field>> {
      using type = Field;
   };
   template <class Field>
   struct conj<conj<Field>> {
      using type = Field;
   };

   /// whether a field is its own Lorentz conjugate (real scalar or
   /// vector, Majorana fermion)
   template <class Field>
   concept is_lorentz_self_conjugate =
      std::is_same_v<typename Field::lorentz_conjugate, Field>;

   /// whether a field is Lorentz conjugated with bar (fermions, ghosts)
   /// rather than with conj (scalars, vectors)
   template <class Field>
   concept is_conjugated_with_bar =
      Field::particleType == ParticleType::fermion ||
      Field::particleType == ParticleType::ghost;

   // Lorentz conjugation of self-conjugate fields
   template <class Field>
      requires(is_lorentz_self_conjugate<Field> &&
               is_conjugated_with_bar<Field>)
   struct bar<Field> {
      using type = Field;
   };
   template <class Field>
      requires(is_lorentz_self_conjugate<Field> &&
               !is_conjugated_with_bar<Field>)
   struct conj<Field> {
      using type = Field;
   };

   // Remove Lorentz conjugation
   template <class Field>
   struct remove_lorentz_conjugation {
      using type = Field;
   };

   template <class Field>
   struct remove_lorentz_conjugation<bar<Field>> {
      using type = Field;
   };

   template <class Field>
   struct remove_lorentz_conjugation<conj<Field>> {
      using type = Field;
   };

   template <class Field>
   struct is_scalar
      : public std::bool_constant<Field::particleType == ParticleType::scalar> {
   };

   template <class Field>
   struct is_scalar<bar<Field> > : public is_scalar<Field> {};

   template <class Field>
   struct is_scalar<conj<Field> > : public is_scalar<Field> {};

   template <class Field>
   struct is_fermion : public std::bool_constant<Field::particleType ==
                                                 ParticleType::fermion> {};

   template <class Field>
   struct is_fermion<bar<Field> > : public is_fermion<Field> {};

   template <class Field>
   struct is_fermion<conj<Field> > : public is_fermion<Field> {};

   template <class Field>
   struct is_vector
      : public std::bool_constant<Field::particleType == ParticleType::vector> {
   };

   template <class Field>
   struct is_vector<bar<Field> > : public is_vector<Field> {};

   template <class Field>
   struct is_vector<conj<Field> > : public is_vector<Field> {};

   template <class Field>
   struct is_ghost
      : public std::bool_constant<Field::particleType == ParticleType::ghost> {
   };

   template <class Field>
   struct is_ghost<bar<Field> > : public is_ghost<Field> {};

   template <class Field>
   struct is_ghost<conj<Field> > : public is_ghost<Field> {};

   } // namespace fields

   using fields::bar;
   using fields::conj;
   using fields::remove_lorentz_conjugation;

} // namespace flexiblesusy::cxx_diagrams

#endif
