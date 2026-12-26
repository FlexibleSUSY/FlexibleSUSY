#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_database

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "database.hpp"
#include "error.hpp"

#include <Eigen/Core>

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

using namespace flexiblesusy;

namespace
{

/// name of a database file, which is removed at the beginning and the end
struct Temporary_file {
   explicit Temporary_file(const std::string& name_) : name(name_)
   {
      std::remove(name.c_str());
   }
   Temporary_file(const Temporary_file&) = delete;
   Temporary_file(Temporary_file&&) = delete;
   Temporary_file& operator=(const Temporary_file&) = delete;
   Temporary_file& operator=(Temporary_file&&) = delete;
   ~Temporary_file() { std::remove(name.c_str()); }

   std::string name;
};

const std::vector<std::string> names{"a", "b(1,1)", "c"};

Eigen::ArrayXd make_row(double a, double b, double c)
{
   Eigen::ArrayXd row(3);
   row << a, b, c;
   return row;
}

} // anonymous namespace

#ifdef ENABLE_SQLITE

BOOST_AUTO_TEST_CASE(test_write_read)
{
   const Temporary_file file("test/test_database_write_read.db");
   // needs all 17 digits
   const auto row_1 = make_row(0.1 + 0.2, -1. / 3., 1e-300);
   const auto row_2 = make_row(1., 2., 3.);

   database::Database db(file.name);
   db.insert("Point", names, row_1);
   db.insert("Point", names, row_2);

   BOOST_CHECK((db.extract("Point", 0) == row_1).all());
   BOOST_CHECK((db.extract("Point", 1) == row_2).all());
   BOOST_CHECK((db.extract("Point", -1) == row_2).all());
   BOOST_CHECK((db.extract("Point", -2) == row_1).all());
   // no such row
   BOOST_CHECK_EQUAL(db.extract("Point", 2).size(), 0);
   BOOST_CHECK_EQUAL(db.extract("Point", -3).size(), 0);
}

BOOST_AUTO_TEST_CASE(test_non_finite_values)
{
   const Temporary_file file("test/test_database_non_finite.db");
   constexpr double nan = std::numeric_limits<double>::quiet_NaN();
   constexpr double inf = std::numeric_limits<double>::infinity();

   database::Database db(file.name);
   db.insert("Point", names, make_row(1., nan, -inf));

   const auto row = db.extract("Point", 0);

   BOOST_REQUIRE_EQUAL(row.size(), 3);
   BOOST_CHECK_EQUAL(row(0), 1.);
   BOOST_CHECK(std::isnan(row(1)));
   BOOST_CHECK_EQUAL(row(2), -inf);
}

BOOST_AUTO_TEST_CASE(test_errors)
{
   BOOST_CHECK_THROW(database::Database("test/no/such/directory/x.db"), Error);

   const Temporary_file file("test/test_database_errors.db");
   database::Database db(file.name);

   // no such table
   BOOST_CHECK_THROW(db.extract("Point", 0), Error);
   // number of names != number of values
   BOOST_CHECK_THROW(db.insert("Point", {"a"}, make_row(1., 2., 3.)), Error);
   // columns don't match those of the existing table
   db.insert("Point", names, make_row(1., 2., 3.));
   BOOST_CHECK_THROW(
      db.insert("Point", {"a", "b(1,1)", "d"}, make_row(1., 2., 3.)), Error);
}

#else

BOOST_AUTO_TEST_CASE(test_disabled)
{
   database::Database db("test/test_database_disabled.db");

   BOOST_CHECK_THROW(db.insert("Point", names, make_row(1., 2., 3.)), Error);
   BOOST_CHECK_THROW(db.extract("Point", 0), Error);
}

#endif
