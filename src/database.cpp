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

#include "database.hpp"
#include "config.h"
#include "error.hpp"
#include "logger.hpp"

#include <Eigen/Core>

#include <string>
#include <vector>

#ifdef ENABLE_SQLITE

#include <cstddef>
#include <limits>

#include <sqlite3.h>

namespace flexiblesusy {
namespace database {

namespace {

class SQLiteError : public Error
{
public:
   explicit SQLiteError(const std::string& msg) : Error(msg) {}
};

/**
 * Open database
 *
 * @param file_name file name
 *
 * @return pointer to database (never null)
 */
sqlite3* open(const std::string& file_name)
{
   sqlite3* db = nullptr;

   if (sqlite3_open(file_name.c_str(), &db) != SQLITE_OK) {
      const std::string msg(sqlite3_errmsg(db));
      // the handle must be closed even if opening failed
      sqlite3_close(db);
      throw SQLiteError("Cannot open sqlite3 database file " + file_name +
                        ": " + msg);
   }

   return db;
}

/// prepared SQL statement, finalized in the destructor
class Statement
{
public:
   Statement(sqlite3* db_, const std::string& sql_) : db(db_), sql(sql_)
   {
      check(sqlite3_prepare_v2(db, sql.c_str(), -1, &stmt, nullptr));
   }
   Statement(const Statement&) = delete;
   Statement(Statement&&) = delete;
   Statement& operator=(const Statement&) = delete;
   Statement& operator=(Statement&&) = delete;
   ~Statement() { sqlite3_finalize(stmt); }

   /// bind value to parameter (1 = first parameter); NaN is stored as NULL
   void bind(int index, double value)
   {
      check(sqlite3_bind_double(stmt, index, value));
   }

   void bind(int index, long long value)
   {
      check(sqlite3_bind_int64(stmt, index, value));
   }

   /// executes the statement up to the next row, returns false if there is none
   bool step()
   {
      const int rc = sqlite3_step(stmt);
      if (rc != SQLITE_ROW && rc != SQLITE_DONE) {
         check(rc);
      }
      return rc == SQLITE_ROW;
   }

   /// returns the current row; NULL is converted to NaN
   Eigen::ArrayXd row() const
   {
      Eigen::ArrayXd values(sqlite3_column_count(stmt));

      for (int i = 0; i < values.size(); i++) {
         values(i) = sqlite3_column_type(stmt, i) == SQLITE_NULL
                        ? std::numeric_limits<double>::quiet_NaN()
                        : sqlite3_column_double(stmt, i);
      }

      return values;
   }

private:
   sqlite3* db{nullptr};
   sqlite3_stmt* stmt{nullptr};
   std::string sql;

   void check(int rc) const
   {
      if (rc != SQLITE_OK) {
         throw SQLiteError("SQL error while executing command \"" + sql +
                           "\": " + sqlite3_errmsg(db));
      }
   }
};

/// executes a SQL command that has no parameters and returns no data
void execute(sqlite3* db, const std::string& sql)
{
   Statement(db, sql).step();
   VERBOSE_MSG("SQL command \"" << sql << "\" executed successfully");
}

/// returns comma-separated list of quoted column names, each followed by suffix
std::string join_columns(const std::vector<std::string>& names,
                         const std::string& suffix)
{
   std::string result;

   for (const auto& name : names) {
      if (!result.empty()) {
         result += ',';
      }
      result += '"' + name + '"' + suffix;
   }

   return result;
}

} // anonymous namespace

Database::Database(const std::string& file_name)
   : db(open(file_name))
{
}

Database::~Database()
{
   sqlite3_close(db);
}

/**
 * Insert a row of doubles into a table.  If the table does not exist,
 * it is created.  NaN is stored as NULL.
 *
 * Throws an exception (derived from Error) if the row cannot be written.
 *
 * @param table_name name of table
 * @param names vector of column names
 * @param data vector of doubles
 */
void Database::insert(
   const std::string& table_name, const std::vector<std::string>& names,
   const Eigen::ArrayXd& data)
{
   const std::size_t number_of_elements = data.rows();

   if (names.size() != number_of_elements) {
      throw SQLiteError("number of column names (" +
                        std::to_string(names.size()) +
                        ") does not match vector size (" +
                        std::to_string(number_of_elements) + ")!");
   }

   execute(db, "PRAGMA synchronous = OFF;");
   execute(db, "CREATE TABLE IF NOT EXISTS " + table_name + " (" +
                  join_columns(names, " REAL") + ");");

   std::string placeholders;
   for (std::size_t i = 0; i < number_of_elements; i++) {
      placeholders += i == 0 ? "?" : ",?";
   }

   Statement statement(db, "INSERT INTO " + table_name + " (" +
                              join_columns(names, "") + ") VALUES (" +
                              placeholders + ");");

   for (int i = 0; i < data.size(); i++) {
      statement.bind(i + 1, data(i));
   }

   statement.step();
}

/**
 * Extract a row of doubles from a table.  NULL entries are returned as
 * NaN.
 *
 * Throws an exception (derived from Error) if the table cannot be read.
 *
 * @param table_name name of table
 * @param row row index (0 = 1st row, 1 = 2nd row, ..., -1 = last row,
 * -2 is 2nd to last row, ...)
 *
 * @return row, or an empty array if the table has no such row
 */
Eigen::ArrayXd Database::extract(const std::string& table_name, long long row)
{
   Statement statement(
      db, row >= 0 ? "SELECT * FROM " + table_name + " LIMIT 1 OFFSET ?;"
                   : "SELECT * FROM " + table_name +
                        " WHERE ROWID = (SELECT MAX(ROWID) - ? FROM " +
                        table_name + ");");

   statement.bind(1, row >= 0 ? row : -(row + 1));

   return statement.step() ? statement.row() : Eigen::ArrayXd();
}

} // namespace database
} // namespace flexiblesusy

#else

namespace flexiblesusy {
namespace database {

namespace
{

class DisabledSQLiteError : public Error
{
public:
   explicit DisabledSQLiteError(const std::string& msg) : Error(msg) {}
};

} // anonymous namespace

Database::Database(const std::string&)
{
}

Database::~Database()
{
}

void Database::insert(
   const std::string&, const std::vector<std::string>&, const Eigen::ArrayXd&)
{
   throw DisabledSQLiteError("Cannot call insert(), because SQLite support is disabled.");
}

Eigen::ArrayXd Database::extract(const std::string&, long long)
{
   throw DisabledSQLiteError("Cannot call extract(), because SQLite support is disabled.");
}

} // namespace database
} // namespace flexiblesusy

#endif
