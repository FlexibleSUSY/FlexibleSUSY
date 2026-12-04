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

#ifndef FS_TYPE_LIST_H
#define FS_TYPE_LIST_H

#include <cstddef>
#include <tuple>
#include <type_traits>

namespace flexiblesusy
{

/// compile-time list of types
template <class... Ts>
struct type_list {};

/// number of types in a type_list
template <class List>
struct type_list_size;

template <class... Ts>
struct type_list_size<type_list<Ts...>>
   : std::integral_constant<std::size_t, sizeof...(Ts)> {};

template <class List>
constexpr std::size_t type_list_size_v = type_list_size<List>::value;

/// whether a type_list contains the type T
template <class T, class List>
struct type_list_contains;

template <class T, class... Ts>
struct type_list_contains<T, type_list<Ts...>>
   : std::bool_constant<(std::is_same_v<T, Ts> || ...)> {};

template <class T, class List>
constexpr bool type_list_contains_v = type_list_contains<T, List>::value;

/// I-th type of a type_list
template <std::size_t I, class List>
struct type_list_element;

template <std::size_t I, class... Ts>
struct type_list_element<I, type_list<Ts...>> {
   using type = std::tuple_element_t<I, std::tuple<Ts...>>;
};

template <std::size_t I, class List>
using type_list_element_t = typename type_list_element<I, List>::type;

/**
 * calls f(std::type_identity<T>{}) for each type T of the list, in order:
 * @code{.cpp}
 * for_each_type<List>([](auto t) { using T = typename decltype(t)::type; });
 * @endcode
 */
template <class List, class F>
constexpr void for_each_type(F f)
{
   [&f]<class... Ts>(type_list<Ts...>) {
      (f(std::type_identity<Ts>{}), ...);
   }(List{});
}

} // namespace flexiblesusy

#endif
