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
#define BOOST_TEST_MODULE test_wcxf

#include <boost/test/unit_test.hpp>

#include "json.hpp"
#include "wcxf.hpp"

#include <fstream>
#include <limits>
#include <string>

using namespace flexiblesusy;

namespace
{

const std::string file_name = "test/test_wcxf.json";

nlohmann::json read(const std::string& name)
{
   std::ifstream ifs(name);
   return nlohmann::json::parse(ifs);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_empty)
{
   const wcxf::Coefficients c;
   BOOST_CHECK(c.empty());
   BOOST_CHECK_EQUAL(c.get_scale(), 0.);
   BOOST_CHECK(c.get_values().empty());
}

BOOST_AUTO_TEST_CASE(test_to_json)
{
   wcxf::Coefficients c;
   c.add(100., {{"C9_bsmumu", {1., -2.}}});

   const auto j = nlohmann::json::parse(c.to_json());
   BOOST_CHECK_EQUAL(j["eft"], "WET");
   BOOST_CHECK_EQUAL(j["basis"], "flavio");
   BOOST_CHECK_EQUAL(j["scale"].get<double>(), 100.);
   BOOST_CHECK_EQUAL(j["values"].size(), 1);
   BOOST_CHECK_EQUAL(j["values"]["C9_bsmumu"]["Re"].get<double>(), 1.);
   BOOST_CHECK_EQUAL(j["values"]["C9_bsmumu"]["Im"].get<double>(), -2.);
}

BOOST_AUTO_TEST_CASE(test_merge_same_scale)
{
   wcxf::Coefficients c;
   c.add(100., {{"C7_bs", {1., 0.}}, {"C9_bsmumu", {2., 0.}}});
   c.add(100., {{"C9_bsmumu", {3., 0.}}, {"C10_bsmumu", {4., 0.}}});

   const auto& v = c.get_values();
   BOOST_CHECK_EQUAL(v.size(), 3);
   BOOST_CHECK_EQUAL(v.at("C7_bs").real(), 1.);
   BOOST_CHECK_EQUAL(v.at("C9_bsmumu").real(), 3.);
   BOOST_CHECK_EQUAL(v.at("C10_bsmumu").real(), 4.);
}

BOOST_AUTO_TEST_CASE(test_skip_not_finite)
{
   constexpr double nan = std::numeric_limits<double>::quiet_NaN();
   wcxf::Coefficients c;
   c.add(100., {{"C7_bs", {1., 0.}},
                {"C9_bsmumu", {nan, nan}},
                {"C10_bsmumu", {1., nan}}});

   BOOST_CHECK_EQUAL(c.get_values().size(), 1);
   BOOST_CHECK(c.get_values().contains("C7_bs"));
   BOOST_CHECK_EQUAL(nlohmann::json::parse(c.to_json())["values"].size(), 1);
}

BOOST_AUTO_TEST_CASE(test_replace_other_scale)
{
   wcxf::Coefficients c;
   c.add(100., {{"C7_bs", {1., 0.}}});
   c.add(200., {{"C9_bsmumu", {2., 0.}}});

   BOOST_CHECK_EQUAL(c.get_scale(), 200.);
   BOOST_CHECK_EQUAL(c.get_values().size(), 1);
   BOOST_CHECK(!c.get_values().contains("C7_bs"));
}

BOOST_AUTO_TEST_CASE(test_clear)
{
   wcxf::Coefficients c;
   c.add(100., {{"C7_bs", {1., 0.}}});
   c.clear();

   BOOST_CHECK(c.empty());
   BOOST_CHECK_EQUAL(c.get_scale(), 0.);

   // the next parameter point at the same scale starts anew
   c.add(100., {{"C9_bsmumu", {2., 0.}}});
   BOOST_CHECK_EQUAL(c.get_values().size(), 1);
   BOOST_CHECK(!c.get_values().contains("C7_bs"));
}

BOOST_AUTO_TEST_CASE(test_independent_objects)
{
   // two results (e.g. two parameter points) don't share coefficients
   wcxf::Coefficients a;
   wcxf::Coefficients b;
   a.add(100., {{"C7_bs", {1., 0.}}});
   b.add(100., {{"C9_bsmumu", {2., 0.}}});

   BOOST_CHECK_EQUAL(a.get_values().size(), 1);
   BOOST_CHECK(a.get_values().contains("C7_bs"));
   BOOST_CHECK_EQUAL(b.get_values().size(), 1);
   BOOST_CHECK(b.get_values().contains("C9_bsmumu"));
}

BOOST_AUTO_TEST_CASE(test_write_and_remove_file)
{
   // a file of an earlier run is replaced, not merged
   {
      std::ofstream ofs(file_name);
      ofs << R"({"eft": "WET", "basis": "flavio", "scale": 100.0,
                 "values": {"C10_bsmumu": {"Re": 5.0, "Im": 0.0}}})";
   }

   wcxf::Coefficients c;
   c.add(100., {{"C7_bs", {1., 0.}}});
   wcxf::write_json_flavio(file_name, c);

   const auto j = read(file_name);
   BOOST_CHECK_EQUAL(j["values"].size(), 1);
   BOOST_CHECK_EQUAL(j["values"]["C7_bs"]["Re"].get<double>(), 1.);
   BOOST_CHECK_EQUAL(j, nlohmann::json::parse(c.to_json()));

   // without coefficients the file is removed
   wcxf::write_json_flavio(file_name, wcxf::Coefficients());
   BOOST_CHECK(!std::ifstream(file_name).good());
}
