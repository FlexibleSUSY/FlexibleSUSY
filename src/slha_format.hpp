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

#ifndef SLHA_FORMAT_H
#define SLHA_FORMAT_H

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

namespace flexiblesusy {

/// SLHA line formatter for the MASS block entries
extern const char * const mass_formatter;
/// SLHA line formatter for the mixing matrix entries ;
extern const char * const mixing_matrix_formatter;
/// SLHA line formatter for vector entries
extern const char * const vector_formatter;
/// SLHA number formatter
extern const char * const number_formatter;
/// SLHA line formatter for entries with three indices
extern const char * const tensor_formatter;
/// SLHA scale formatter
extern const char * const scale_formatter;
/// SLHA line formatter for the one-element entries ;
extern const char * const single_element_formatter;
/// SLHA line formatter for the SPINFO block entries
extern const char * const spinfo_formatter;
/// SLHA line formatter for the OBSINFO block entries
extern const char * const obsinfo_formatter;
/// FLHA line formatter for FWCOEF, IMFCOEF block entries
extern const char * const wilson_formatter;
/// SLHA line formatter for the DECAY block
extern const char * const format_total_width;
/// SLHA line formatter for the EFFECTIVECOUPLINGS block
extern const char * const format_effectivecouplings;

/**
 * Formats one line of SLHA output with printf-style format and arguments.
 * The line is never cut: the SLHA standard (hep-ph/0311123, Section 3)
 * limits neither the line length nor the length of strings, and a cut
 * line would lose its newline and run into the next entry.
 */
template <typename... Args>
std::string format_slha_line(const char* format, Args... args)
{
   // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): printf formats
   const int n = std::snprintf(nullptr, 0, format, args...);
   if (n <= 0) {
      return {};
   }
   std::vector<char> buf(static_cast<std::size_t>(n) + 1);
   // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): printf formats
   (void)std::snprintf(buf.data(), buf.size(), format, args...);
   return {buf.data(), static_cast<std::size_t>(n)};
}

/**
 * Returns a message for a string entry of SPINFO, DCINFO or OBSINFO
 * (format (1x,I5,3x,A)): one message per line, so line breaks and other
 * control characters are replaced by spaces.
 */
std::string format_slha_message(std::string message);

/**
 * Returns an entry of FWCOEF/IMFWCOEF (format of wilson_formatter), or
 * an empty string if the value is not finite (a coefficient that wasn't
 * calculated).
 */
std::string format_wilson_coefficient(const char* f, const char* m, int x,
                                      int y, int ph, double value,
                                      const char* name);

template <typename Container>
std::string format_decay(double br, const Container& pids, const std::string& name)
{
   const int nda = pids.size();
   std::string line = format_slha_line("   %16.8E  %2d  ", br, nda);
   for (int i = 0; i < nda; i++) {
      line += format_slha_line(" %9d", static_cast<int>(pids[i]));
   }
   line += format_slha_line("  # %s\n", name.c_str());
   return line;
}

#define FORMAT_MASS(pdg, mass, name)                                           \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::mass_formatter, static_cast<int>(pdg),                   \
      static_cast<double>(mass), std::string(name).c_str())

#define FORMAT_MIXING_MATRIX(i, k, entry, name)                                \
   ::flexiblesusy::format_slha_line(::flexiblesusy::mixing_matrix_formatter,   \
                                    static_cast<int>(i), static_cast<int>(k),  \
                                    static_cast<double>(entry),                \
                                    std::string(name).c_str())

#define FORMAT_VECTOR(i, entry, name)                                          \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::vector_formatter, static_cast<int>(i),                   \
      static_cast<double>(entry), std::string(name).c_str())

#define FORMAT_ELEMENT(pdg, value, name)                                       \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::single_element_formatter, static_cast<int>(pdg),         \
      static_cast<double>(value), std::string(name).c_str())

#define FORMAT_SCALE(n)                                                        \
   ::flexiblesusy::format_slha_line(::flexiblesusy::scale_formatter,           \
                                    static_cast<double>(n))

#define FORMAT_NUMBER(n, str)                                                  \
   ::flexiblesusy::format_slha_line(::flexiblesusy::number_formatter,          \
                                    static_cast<double>(n),                    \
                                    std::string(str).c_str())

#define FORMAT_SPINFO(n, str)                                                  \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::spinfo_formatter, static_cast<int>(n),                   \
      ::flexiblesusy::format_slha_message(str).c_str())

#define FORMAT_OBSINFO(i, j, str)                                              \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::obsinfo_formatter, static_cast<int>(i),                  \
      static_cast<int>(j), ::flexiblesusy::format_slha_message(str).c_str())

#define FORMAT_RANK_THREE_TENSOR(i, j, k, entry, name)                         \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::tensor_formatter, static_cast<int>(i),                   \
      static_cast<int>(j), static_cast<int>(k), static_cast<double>(entry),    \
      std::string(name).c_str())

/// a coefficient that wasn't calculated (NaN) is left out, as the FLHA
/// has no way to mark it
#define FORMAT_WILSON_COEFFICIENTS(f, m, x, y, ph, entry, name)                \
   ::flexiblesusy::format_wilson_coefficient(                                  \
      std::string(f).c_str(), std::string(m).c_str(), static_cast<int>(x),     \
      static_cast<int>(y), static_cast<int>(ph), static_cast<double>(entry),   \
      std::string(name).c_str())

#define FORMAT_TOTAL_WIDTH(pdg, width, name)                                   \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::format_total_width, static_cast<int>(pdg),               \
      static_cast<double>(width), std::string(name).c_str())

#define FORMAT_EFFECTIVECOUPLINGS(pdg1, pdg2, pdg3, width, comment)            \
   ::flexiblesusy::format_slha_line(                                           \
      ::flexiblesusy::format_effectivecouplings, static_cast<int>(pdg1),       \
      static_cast<int>(pdg2), static_cast<int>(pdg3),                          \
      static_cast<double>(width), std::string(comment).c_str())

} // namespace flexiblesusy

#endif

