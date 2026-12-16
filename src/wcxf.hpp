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

#ifndef WCXF_H
#define WCXF_H

#include <complex>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace flexiblesusy
{
namespace wcxf
{

/// names and values of Wilson coefficients
using Values = std::vector<std::pair<std::string, std::complex<double>>>;

/**
 * Wilson coefficients of the weak effective theory (WET) in the flavio
 * basis at one renormalization scale, collected from several
 * observables of one parameter point.  Only coefficients normalized
 * exactly as in the flavio basis may be added.
 *
 * The coefficients belong to the result of the calculation (e.g. a
 * member of <M>_observables), so that several parameter points, threads
 * or processes don't share them; they are written to a file in the
 * Wilson coefficient exchange format (WCxf, arXiv:1712.05298), which
 * flavio and wilson read, only on request (write_json_flavio()).
 */
class Coefficients
{
public:
   /**
    * Adds Wilson coefficients at the given scale.  Values of the same
    * name are replaced.  Coefficients at another scale than those added
    * before replace all of them.  Values that aren't finite (not
    * calculated) are left out.
    *
    * @param scale renormalization scale of the Wilson coefficients
    * @param values names and values of the Wilson coefficients
    */
   void add(double scale, const Values& values);
   /// removes all coefficients
   void clear();
   /// whether no coefficients were added
   bool empty() const { return values.empty(); }
   /// renormalization scale of the coefficients (0 if empty)
   double get_scale() const { return scale; }
   /// the coefficients by name
   const std::map<std::string, std::complex<double>>& get_values() const
   {
      return values;
   }
   /// the coefficients in the WCxf format (JSON)
   std::string to_json() const;

private:
   double scale{0.};
   std::map<std::string, std::complex<double>> values;
};

/**
 * Writes the Wilson coefficients to a file in the WCxf format, replacing
 * an existing one.  Without coefficients the file is removed, so that it
 * never contains coefficients of an earlier calculation.
 *
 * @param file_name name of the file
 * @param coefficients the Wilson coefficients
 */
void write_json_flavio(const std::string& file_name,
                       const Coefficients& coefficients);

} // namespace wcxf
} // namespace flexiblesusy

#endif
