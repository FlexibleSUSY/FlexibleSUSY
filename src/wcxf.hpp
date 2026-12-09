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
 * Writes Wilson coefficients of the weak effective theory (WET) in the
 * flavio basis to a file in the Wilson coefficient exchange format
 * (WCxf, arXiv:1712.05298), which flavio and wilson read. Only
 * coefficients normalized exactly as in the flavio basis may be written.
 *
 * Several observables write to the same file. The coefficients written
 * since the last call of reset_json_flavio() for this file (or since the
 * start of the program) are collected and written together, if they are
 * given at exactly the same scale (values of the same name are replaced);
 * a different scale starts the file anew. An existing file that wasn't
 * written by this program since then is overwritten, so that it never
 * contains coefficients of an earlier run.
 *
 * @param file_name name of the file
 * @param scale renormalization scale of the Wilson coefficients
 * @param values names and values of the Wilson coefficients
 */
void update_json_flavio(const std::string& file_name, double scale,
                        const Values& values);

/**
 * Starts a new set of Wilson coefficients for the file (e.g. for a new
 * parameter point): forgets the coefficients written to it before and
 * removes the file.
 *
 * @param file_name name of the file
 */
void reset_json_flavio(const std::string& file_name);

} // namespace wcxf
} // namespace flexiblesusy

#endif
