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

#include "wcxf.hpp"
#include "logger.hpp"

#include "json.hpp"

#include <cstdio>
#include <fstream>
#include <iomanip>
#include <map>
#include <string>

namespace flexiblesusy
{
namespace wcxf
{

namespace
{

constexpr const char* EFT = "WET";
constexpr const char* BASIS = "flavio";

/// Wilson coefficients written to each file since its last reset
std::map<std::string, nlohmann::json>& written_files()
{
   static std::map<std::string, nlohmann::json> files;
   return files;
}

} // anonymous namespace

void reset_json_flavio(const std::string& file_name)
{
   written_files().erase(file_name);
   (void)std::remove(file_name.c_str());
}

void update_json_flavio(const std::string& file_name, double scale,
                        const Values& values)
{
   auto& j = written_files()[file_name];

   if (j.empty() || j["scale"].get<double>() != scale) {
      j = nlohmann::json::object();
      j["eft"] = EFT;
      j["basis"] = BASIS;
      j["scale"] = scale;
      j["values"] = nlohmann::json::object();
   }

   for (const auto& [name, value] : values) {
      j["values"][name] = {{"Re", value.real()}, {"Im", value.imag()}};
   }

   std::ofstream ofs(file_name);
   ofs << std::setw(4) << j << '\n';

   if (!ofs.good()) {
      ERROR("Cannot write Wilson coefficients to file " << file_name);
   }
}

} // namespace wcxf
} // namespace flexiblesusy
