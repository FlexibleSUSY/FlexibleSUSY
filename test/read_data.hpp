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

#pragma once
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace flexiblesusy {
namespace test {

const char PATH_SEPARATOR =
#ifdef _WIN32
   '\\';
#else
   '/';
#endif

/**
 * Reads real numbers from a file line by line into a vector of vectors of T.
 *
 * @param filename file name
 * @tparam T data type
 *
 * @return vector of vectors of doubles.
 *
 * @throws std::runtime_error if the file can't be read or has no data, as a
 * test looping over the data would otherwise pass without checking anything
 */
template <typename T>
std::vector<std::vector<T>>
read_from_file(const std::string& filename)
{
   std::vector<std::vector<T>> data;
   std::string line;
   std::ifstream fstr(filename);

   if (!fstr) {
      throw std::runtime_error("cannot open file " + filename);
   }

   while (std::getline(fstr, line)) {
      std::istringstream iss(line);
      data.emplace_back(std::vector<T>{std::istream_iterator<T>(iss),
                                       std::istream_iterator<T>()});
   }

   if (data.empty()) {
      throw std::runtime_error("no data in file " + filename);
   }

   return data;
}

} // namespace test
} // namespace flexiblesusy
