#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_type_list

#include <boost/test/unit_test.hpp>

#include "type_list.hpp"

#include <string>
#include <type_traits>
#include <vector>

using namespace flexiblesusy;

using empty_list = type_list<>;
using three = type_list<int, double, char>;

static_assert(type_list_size_v<empty_list> == 0);
static_assert(type_list_size_v<three> == 3);

static_assert(type_list_contains_v<double, three>);
static_assert(!type_list_contains_v<float, three>);
static_assert(!type_list_contains_v<int, empty_list>);

static_assert(std::is_same_v<type_list_element_t<0, three>, int>);
static_assert(std::is_same_v<type_list_element_t<2, three>, char>);
static_assert(
   std::is_same_v<type_list_element_t<1, type_list<three, empty_list>>,
                  empty_list>);

namespace
{

template <class T>
std::string name_of()
{
   if constexpr (std::is_same_v<T, int>) {
      return "int";
   } else if constexpr (std::is_same_v<T, double>) {
      return "double";
   } else if constexpr (std::is_same_v<T, char>) {
      return "char";
   } else {
      return "other";
   }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_for_each_type_order)
{
   std::vector<std::string> names;

   for_each_type<three>([&names](auto t) {
      using T = typename decltype(t)::type;
      names.push_back(name_of<T>());
   });

   const std::vector<std::string> expected{"int", "double", "char"};
   BOOST_CHECK(names == expected);
}

BOOST_AUTO_TEST_CASE(test_for_each_type_empty)
{
   int calls = 0;

   for_each_type<empty_list>([&calls](auto) { ++calls; });

   BOOST_CHECK_EQUAL(calls, 0);
}
