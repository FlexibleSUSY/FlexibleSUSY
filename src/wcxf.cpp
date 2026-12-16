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

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>

namespace flexiblesusy
{
namespace wcxf
{

namespace
{

constexpr const char* EFT = "WET";
constexpr const char* BASIS = "flavio";

} // anonymous namespace

void Coefficients::add(double scale_, const Values& values_)
{
   if (values.empty() || scale != scale_) {
      values.clear();
      scale = scale_;
   }

   for (const auto& [name, value] : values_) {
      // not calculated (e.g. without the loop functions it needs)
      if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) {
         continue;
      }
      values[name] = value;
   }
}

void Coefficients::clear()
{
   scale = 0.;
   values.clear();
}

std::string Coefficients::to_json() const
{
   nlohmann::json j = nlohmann::json::object();
   j["eft"] = EFT;
   j["basis"] = BASIS;
   j["scale"] = scale;
   j["values"] = nlohmann::json::object();

   for (const auto& [name, value] : values) {
      j["values"][name] = {{"Re", value.real()}, {"Im", value.imag()}};
   }

   std::ostringstream ostr;
   ostr << std::setw(4) << j << '\n';
   return ostr.str();
}

void write_json_flavio(const std::string& file_name,
                       const Coefficients& coefficients)
{
   if (coefficients.empty()) {
      (void)std::remove(file_name.c_str());
      return;
   }

   std::ofstream ofs(file_name);
   ofs << coefficients.to_json();

   if (!ofs.good()) {
      ERROR("Cannot write Wilson coefficients to file " << file_name);
   }
}

} // namespace wcxf
} // namespace flexiblesusy
