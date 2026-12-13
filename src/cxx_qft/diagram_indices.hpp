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

#ifndef CXXQFT_DIAGRAM_INDICES_H
#define CXXQFT_DIAGRAM_INDICES_H

/**
 * @file diagram_indices.hpp
 * @brief loops over the indices of the internal lines of a Feynman
 * diagram, with the vertices evaluated for each index combination
 *
 * A diagram is given by its internal lines and its vertices.  Each field
 * of a vertex is either an external field of the diagram (External<N>,
 * with fixed indices) or an end of an internal line (Internal<N>), so the
 * indices of every vertex follow from the external indices and the
 * indices of the lines:
 *
 * @code{.cpp}
 * // h -> gamma gamma through a top loop: lines t, t, t
 * for_each_internal_index<
 *    Internal_lines<Fu, Fu, Fu>,
 *    Attached_vertex<Vertex<bar<Fu>, Fu, hh>, Internal<0>, Internal<1>,
 * External<0>>, Attached_vertex<Vertex<bar<Fu>, Fu, VP>, Internal<1>,
 * Internal<2>, External<1>>, Attached_vertex<Vertex<bar<Fu>, Fu, VP>,
 * Internal<2>, Internal<0>, External<2>>
 * >(context, std::tie(idx_h, idx_gamma1, idx_gamma2),
 *   [&](const auto& lines, const auto& v1, const auto& v2, const auto& v3) {
 *      // std::get<n>(lines): indices of line n; v1, v2, v3: vertex values
 *   });
 * @endcode
 *
 * The lines are looped over in their order, and each vertex is evaluated
 * in the loop of the last line it is attached to, so that it isn't
 * evaluated again for the indices of the lines inside.  A vertex that is
 * zero skips the inner loops: the function is only called if all
 * vertices are non-zero, i.e. if the diagram contributes.
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <tuple>
#include <type_traits>
#include <utility>

#include "concatenate.hpp"
#include "fields.hpp"
#include "multiindex.hpp"

namespace flexiblesusy::cxx_diagrams
{

/// the field of a vertex is the external field N of the diagram
/// (counted from 0)
template <std::size_t N>
struct External {};

/// the field of a vertex is an end of the internal line N of the diagram
/// (counted from 0)
template <std::size_t N>
struct Internal {};

/// a vertex of a diagram: Legs are the external fields or the internal
/// lines (External<N> or Internal<N>) of the fields of Vertex, in order
template <class Vertex, class... Legs>
struct Attached_vertex {};

/// the internal lines of a diagram; a line runs over the index range of
/// its type (index_bounds), e.g. a field or Without_goldstones<Field>
template <class... Lines>
struct Internal_lines {};

/// the generations of a field without its Goldstone bosons, as the type of
/// an internal line
template <class Field>
struct Without_goldstones {
   static constexpr auto index_bounds = [] {
      auto bounds = Field::index_bounds;
      if constexpr (Field::numberOfGenerations > 1 &&
                    Field::numberOfGoldstones > 0) {
         // the generation index comes first
         bounds.lower[0] = std::max(bounds.lower[0], Field::numberOfGoldstones);
      }
      return bounds;
   }();
};

namespace detail
{

template <class Leg>
struct leg_traits;

template <std::size_t N>
struct leg_traits<External<N>> {
   static constexpr bool is_internal = false;
   static constexpr std::size_t number = N;

   template <class ExternalIndices, class LineIndices>
   static const auto& indices(const ExternalIndices& external,
                              const LineIndices& /* lines */)
   {
      return std::get<N>(external);
   }
};

template <std::size_t N>
struct leg_traits<Internal<N>> {
   static constexpr bool is_internal = true;
   static constexpr std::size_t number = N;

   template <class ExternalIndices, class LineIndices>
   static const auto& indices(const ExternalIndices& /* external */,
                              const LineIndices& lines)
   {
      return std::get<N>(lines);
   }
};

/// number of the last internal line of the legs, -1 if there is none
template <class... Legs>
constexpr int last_line()
{
   int last = -1;
   ((last = leg_traits<Legs>::is_internal
               ? std::max(last, static_cast<int>(leg_traits<Legs>::number))
               : last),
    ...);
   return last;
}

template <class AttachedVertex>
struct attached_vertex_traits;

template <template <class...> class Vertex, class... Fields, class... Legs>
struct attached_vertex_traits<Attached_vertex<Vertex<Fields...>, Legs...>> {
   using vertex = Vertex<Fields...>;
   using value_type = typename vertex::vertex_type;
   static constexpr int last_line = detail::last_line<Legs...>();

   static_assert(sizeof...(Fields) == sizeof...(Legs),
                 "Attached_vertex: one leg is needed for each field of the "
                 "vertex");

   /// indices of the vertex
   template <class ExternalIndices, class LineIndices>
   static typename vertex::indices_type indices(const ExternalIndices& external,
                                                const LineIndices& lines)
   {
      static_assert(
         ((std::tuple_size_v<std::remove_cvref_t<
              decltype(leg_traits<Legs>::indices(external, lines))>> ==
           std::tuple_size_v<typename field_indices<Fields>::type>) &&
          ...),
         "Attached_vertex: a leg has another number of indices than its "
         "field");
      return concatenate(leg_traits<Legs>::indices(external, lines)...);
   }

   /// how often the given leg is attached to the vertex
   template <bool Internal>
   static constexpr int count(std::size_t number)
   {
      return ((leg_traits<Legs>::is_internal == Internal &&
               leg_traits<Legs>::number == number) +
              ... + 0);
   }
};

/// indices of a line
template <class Line>
using line_indices_t = std::array<int, Line::index_bounds.lower.size()>;

template <class Lines, class... Vertices>
class Index_loops;

template <class... Lines, class... Vertices>
class Index_loops<Internal_lines<Lines...>, Vertices...>
{
public:
   template <class Context, class ExternalIndices, class Function>
   static void run(const Context& context, const ExternalIndices& external,
                   Function& function)
   {
      check_legs<std::tuple_size_v<ExternalIndices>>();
      Line_indices lines{};
      Values values{};
      if (evaluate<-1>(context, external, lines, values, vertex_positions{})) {
         loop<0>(context, external, lines, values, function);
      }
   }

private:
   using Line_indices = std::tuple<line_indices_t<Lines>...>;
   using Values = std::tuple<
      std::optional<typename attached_vertex_traits<Vertices>::value_type>...>;
   using vertex_positions = std::index_sequence_for<Vertices...>;
   template <std::size_t I>
   using traits =
      attached_vertex_traits<std::tuple_element_t<I, std::tuple<Vertices...>>>;

   static constexpr std::size_t number_of_lines = sizeof...(Lines);

   /// each internal line connects two fields, each external field is
   /// attached once
   template <std::size_t NumberOfExternal>
   static constexpr void check_legs()
   {
      constexpr bool lines_ok = [] {
         for (std::size_t n = 0; n < number_of_lines; ++n) {
            if ((attached_vertex_traits<Vertices>::template count<true>(n) +
                 ...) != 2) {
               return false;
            }
         }
         return true;
      }();
      constexpr bool external_ok = [] {
         for (std::size_t n = 0; n < NumberOfExternal; ++n) {
            if ((attached_vertex_traits<Vertices>::template count<false>(n) +
                 ...) != 1) {
               return false;
            }
         }
         return true;
      }();
      constexpr bool max_ok = ((attached_vertex_traits<Vertices>::last_line <
                                static_cast<int>(number_of_lines)) &&
                               ...);
      static_assert(lines_ok && max_ok,
                    "for_each_internal_index: each internal line must have "
                    "two ends in the vertices");
      static_assert(external_ok,
                    "for_each_internal_index: each external field must be "
                    "attached to one vertex");
   }

   /// evaluates the vertices whose last line is Line; false if one of them
   /// is zero
   template <int Line, class Context, class ExternalIndices, std::size_t... I>
   static bool evaluate(const Context& context, const ExternalIndices& external,
                        const Line_indices& lines, Values& values,
                        std::index_sequence<I...> /* positions */)
   {
      return (evaluate_vertex<Line, I>(context, external, lines, values) &&
              ...);
   }

   template <int Line, std::size_t I, class Context, class ExternalIndices>
   static bool evaluate_vertex(const Context& context,
                               const ExternalIndices& external,
                               const Line_indices& lines, Values& values)
   {
      if constexpr (traits<I>::last_line == Line) {
         auto& value = std::get<I>(values);
         value.emplace(traits<I>::vertex::evaluate(
            traits<I>::indices(external, lines), context));
         return !value->isZero();
      } else {
         return true;
      }
   }

   template <std::size_t K, class Context, class ExternalIndices,
             class Function>
   static void loop(const Context& context, const ExternalIndices& external,
                    Line_indices& lines, Values& values, Function& function)
   {
      if constexpr (K == number_of_lines) {
         call(lines, values, function, vertex_positions{});
      } else {
         using Line = std::tuple_element_t<K, std::tuple<Lines...>>;
         for (const auto& indices : index_range<Line>()) {
            std::get<K>(lines) = indices;
            if (evaluate<static_cast<int>(K)>(context, external, lines, values,
                                              vertex_positions{})) {
               loop<K + 1>(context, external, lines, values, function);
            }
         }
      }
   }

   template <class Function, std::size_t... I>
   static void call(const Line_indices& lines, const Values& values,
                    Function& function,
                    std::index_sequence<I...> /* positions */)
   {
      function(lines, *std::get<I>(values)...);
   }
};

} // namespace detail

/**
 * Calls function(lines, vertex values...) for each combination of the
 * indices of the internal lines for which no vertex is zero.
 *
 * @tparam Lines Internal_lines<...> with the type of each internal line
 * @tparam Vertices Attached_vertex<...> of each vertex
 * @param context context of the model, passed to Vertex::evaluate
 * @param external tuple of the indices of the external fields, e.g.
 *        std::tie(idx_1, idx_2, idx_3)
 * @param function (copied; capture by reference) called with the tuple of the
 * line indices (std::get<n>(lines) for line n) and the values of the vertices
 * in the order of Vertices
 */
template <class Lines, class... Vertices, class Context, class ExternalIndices,
          class Function>
void for_each_internal_index(const Context& context,
                             const ExternalIndices& external, Function function)
{
   detail::Index_loops<Lines, Vertices...>::run(context, external, function);
}

} // namespace flexiblesusy::cxx_diagrams

#endif
