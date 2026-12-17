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
#define BOOST_TEST_MODULE test_diagram_indices

#include <boost/test/unit_test.hpp>

#include "cxx_qft/diagram_indices.hpp"
#include "cxx_qft/fields.hpp"
#include "multiindex.hpp"

#include <array>
#include <map>
#include <tuple>
#include <typeindex>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace flexiblesusy;
using namespace flexiblesusy::cxx_diagrams;

namespace
{

/// a field with N generations, the first G of them Goldstone bosons
template <int Id, int N, int G = 0>
struct Field {
   static constexpr Index_bounds<(N > 1 ? 1 : 0)> index_bounds = [] {
      Index_bounds<(N > 1 ? 1 : 0)> b{};
      if constexpr (N > 1) {
         b.upper[0] = N;
      }
      return b;
   }();
   static constexpr int numberOfGenerations = N;
   static constexpr int numberOfGoldstones = G;
   static constexpr int numberOfFieldIndices = N > 1 ? 1 : 0;
};

using A = Field<1, 3>;    // 3 generations
using B = Field<2, 2>;    // 2 generations
using S = Field<3, 1>;    // no index
using H = Field<4, 4, 1>; // 4 generations, the first a Goldstone boson

/// value of a vertex
struct Value {
   double val{};
   bool isZero() const { return val == 0.; }
   double value() const { return val; }
};

/// the model: the couplings and how often each vertex is evaluated
struct Context {
   /// coupling of a vertex at the given indices; 0 if not set
   std::map<std::pair<std::type_index, std::vector<int>>, double> couplings;
   mutable std::map<std::type_index, int> evaluations;

   double coupling(std::type_index id, const std::vector<int>& indices) const
   {
      ++evaluations[id];
      const auto it = couplings.find({id, indices});
      return it == couplings.end() ? 0. : it->second;
   }
};

template <class... Fields>
struct Vertex {
   using indices_type =
      std::array<int, total_number_of_field_indices<Fields...>>;
   using vertex_type = Value;

   static Value evaluate(const indices_type& indices, const Context& context)
   {
      return Value{context.coupling(
         typeid(Vertex), std::vector<int>(indices.begin(), indices.end()))};
   }
};

/// triangle with the external fields S (index 0), A (index 1), B (index 2)
/// and the internal lines A (0), B (1), A (2):
/// vertex 1: S A(line 0) A(line 2), vertex 2: A(ext) A(line 0) B(line 1),
/// vertex 3: B(ext) B(line 1) A(line 2)
using V1 = Vertex<S, A, A>;
using V2 = Vertex<A, A, B>;
using V3 = Vertex<B, B, A>;

std::vector<std::array<int, 3>> calls_of_triangle(const Context& context,
                                                  int idx_a, int idx_b,
                                                  double* sum = nullptr)
{
   std::vector<std::array<int, 3>> calls;
   const std::array<int, 0> idx_s{};
   const std::array<int, 1> ia{idx_a};
   const std::array<int, 1> ib{idx_b};
   for_each_internal_index<
      Internal_lines<A, B, A>,
      Attached_vertex<V1, External<0>, Internal<0>, Internal<2>>,
      Attached_vertex<V2, External<1>, Internal<0>, Internal<1>>,
      Attached_vertex<V3, External<2>, Internal<1>, Internal<2>>>(
      context, std::tie(idx_s, ia, ib),
      [&](const auto& lines, const auto& v1, const auto& v2, const auto& v3) {
         calls.push_back({std::get<0>(lines)[0], std::get<1>(lines)[0],
                          std::get<2>(lines)[0]});
         if (sum) {
            *sum += v1.value() * v2.value() * v3.value();
         }
      });
   return calls;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_all_index_combinations)
{
   // all couplings non-zero: every combination of the line indices
   Context context;
   for (int i = 0; i < 3; ++i) {
      for (int k = 0; k < 3; ++k) {
         context.couplings[{typeid(V1), {i, k}}] = 1.;
      }
      for (int j = 0; j < 2; ++j) {
         context.couplings[{typeid(V2), {1, i, j}}] = 1.;
         for (int k = 0; k < 3; ++k) {
            context.couplings[{typeid(V3), {0, j, k}}] = 1.;
         }
      }
   }

   const auto calls = calls_of_triangle(context, 1, 0);
   BOOST_REQUIRE_EQUAL(calls.size(), 3U * 2U * 3U);

   // the first line runs slowest
   int n = 0;
   for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 2; ++j) {
         for (int k = 0; k < 3; ++k) {
            const std::array<int, 3> expected{i, j, k};
            BOOST_TEST(calls[n] == expected);
            ++n;
         }
      }
   }

   // each vertex is evaluated in the loop of its last line: V2 (lines 0, 1)
   // once per combination of lines 0 and 1, V1 and V3 (line 2) for each
   // combination of all lines
   BOOST_TEST(context.evaluations[typeid(V2)] == 3 * 2);
   BOOST_TEST(context.evaluations[typeid(V1)] == 3 * 2 * 3);
   BOOST_TEST(context.evaluations[typeid(V3)] == 3 * 2 * 3);
}

BOOST_AUTO_TEST_CASE(test_zero_vertices_and_external_indices)
{
   // couplings that are diagonal in the A indices, with the external A
   // index 2 and B index 1, and a few zeros
   Context context;
   for (int i = 0; i < 3; ++i) {
      context.couplings[{typeid(V1), {i, i}}] = 1. + i;
      for (int j = 0; j < 2; ++j) {
         context.couplings[{typeid(V2), {2, i, j}}] = 10. + j;
         context.couplings[{typeid(V3), {1, j, i}}] = 100. + i;
      }
   }
   context.couplings[{typeid(V2), {2, 1, 0}}] = 0.; // zero vertex

   // reference: all combinations of the line indices
   double expected_sum = 0.;
   std::vector<std::array<int, 3>> expected;
   for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 2; ++j) {
         for (int k = 0; k < 3; ++k) {
            const auto get = [&](std::type_index id,
                                 const std::vector<int>& idx) {
               const auto it = context.couplings.find({id, idx});
               return it == context.couplings.end() ? 0. : it->second;
            };
            const double c1 = get(typeid(V1), {i, k});
            const double c2 = get(typeid(V2), {2, i, j});
            const double c3 = get(typeid(V3), {1, j, k});
            if (c1 != 0. && c2 != 0. && c3 != 0.) {
               expected.push_back({i, j, k});
               expected_sum += c1 * c2 * c3;
            }
         }
      }
   }
   context.evaluations.clear();

   double sum = 0.;
   const auto calls = calls_of_triangle(context, 2, 1, &sum);
   BOOST_TEST(calls == expected);
   BOOST_TEST(sum == expected_sum);
   BOOST_REQUIRE_EQUAL(calls.size(), 5U); // i == k, without (1, 0, 1)

   // a zero V2 skips the loop over line 2
   BOOST_TEST(context.evaluations[typeid(V2)] == 3 * 2);
   BOOST_TEST(context.evaluations[typeid(V1)] == 5 * 3);
}

BOOST_AUTO_TEST_CASE(test_self_loop_without_goldstones)
{
   // S -> S with a quartic vertex that closes line 0 (H) on itself
   using V4 = Vertex<S, S, H, H>;
   Context context;
   for (int i = 0; i < 4; ++i) {
      context.couplings[{typeid(V4), {i, i}}] = 1. + i;
   }

   const std::array<int, 0> none{};
   std::vector<int> lines_seen;
   for_each_internal_index<
      Internal_lines<Without_goldstones<H>>,
      Attached_vertex<V4, External<0>, External<1>, Internal<0>, Internal<0>>>(
      context, std::tie(none, none), [&](const auto& lines, const auto& v4) {
         const int i = std::get<0>(lines)[0];
         BOOST_TEST(v4.value() == 1. + i);
         lines_seen.push_back(i);
      });

   // the Goldstone boson (generation 0) is left out
   BOOST_TEST(lines_seen == (std::vector<int>{1, 2, 3}));
   BOOST_TEST(context.evaluations[typeid(V4)] == 3);
}

BOOST_AUTO_TEST_CASE(test_no_internal_lines)
{
   // a tree-level vertex: evaluated once, the function called if non-zero
   using V5 = Vertex<S, B, A>;
   Context context;
   context.couplings[{typeid(V5), {0, 2}}] = 2.;

   const std::array<int, 0> none{};
   int calls = 0;
   const auto run = [&](int i, int j) {
      calls = 0;
      const std::array<int, 1> ia{i};
      const std::array<int, 1> ja{j};
      for_each_internal_index<
         Internal_lines<>,
         Attached_vertex<V5, External<0>, External<1>, External<2>>>(
         context, std::tie(none, ia, ja),
         [&](const auto& /* lines */, const auto& v5) {
            BOOST_TEST(v5.value() == 2.);
            ++calls;
         });
   };

   run(0, 2);
   BOOST_TEST(calls == 1);
   run(1, 2);
   BOOST_TEST(calls == 0);
   BOOST_TEST(context.evaluations[typeid(V5)] == 2);
}

BOOST_AUTO_TEST_CASE(test_without_goldstones_bounds)
{
   static_assert(Without_goldstones<H>::index_bounds.lower[0] == 1);
   static_assert(Without_goldstones<H>::index_bounds.upper[0] == 4);
   static_assert(Without_goldstones<A>::index_bounds.lower[0] == 0);
   static_assert(Without_goldstones<S>::index_bounds.lower.size() == 0);
   // a field with one generation that is a Goldstone boson keeps it
   using G = Field<5, 1, 1>;
   static_assert(Without_goldstones<G>::index_bounds.lower.size() == 0);
   BOOST_TEST(true);
}
