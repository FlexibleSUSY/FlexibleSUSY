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

#ifndef LFV_RUNNING_WET_ADM_H
#define LFV_RUNNING_WET_ADM_H

#include <Eigen/Core>

#include <complex>
#include <span>
#include <string_view>

namespace flexiblesusy::lfv_running
{

/// lepton-flavour-violating sectors of the weak effective theory (WET)
enum class Sector { mue, mutau, taue };

/// number of operators of each sector (dipoles, four-lepton and
/// semileptonic operators with one flavour-changing lepton current)
constexpr int n_operators = 74;

using Coefficients = Eigen::Matrix<std::complex<double>, Eigen::Dynamic, 1>;
using Matrix = Eigen::MatrixXd;

/// fermion masses that enter the anomalous dimensions
enum class Mass { u, d, s, c, b, e, mu, tau };

/// running parameters at a scale (MS-bar quark masses, lepton masses,
/// alpha_s and alpha_e in the theory with the active quark flavours)
struct Parameters {
   double alpha_s{};
   double alpha_e{};
   double m_u{}, m_d{}, m_s{}, m_c{}, m_b{};
   double m_e{}, m_mu{}, m_tau{};

   double mass(Mass m) const;

   bool operator==(const Parameters&) const = default;
};

namespace detail
{

/// non-zero element of a sparse matrix
struct Entry {
   int i;
   int j;
   double value;
};

/// anomalous dimensions and basis translation of one sector, generated
/// by utils/generate_lfv_wet_running.py from wilson
struct Sector_data {
   std::span<const std::string_view> jms_names; ///< JMS basis (wilson's order)
   std::span<const std::string_view> flavio_names; ///< flavio basis
   std::span<const Entry> flavio_to_jms;           ///< C_JMS = T C_flavio
   std::span<const Entry> jms_to_flavio;           ///< C_flavio = T^-1 C_JMS
   std::span<const Entry> qed;                     ///< QED ADM gamma_e[i][j]
   std::span<const int> permissible_3;             ///< operators of WET-3
   std::span<const int> permissible_4;             ///< operators of WET-4
   int min_flavours;                               ///< 3, or 4 for tau sectors
   std::span<const int> dipoles;                   ///< indices of the dipoles
   std::span<const Mass> dipole_masses;            ///< their normalizing masses
   void (*fill_qcd)(int, const Parameters&, Matrix&); ///< QCD ADM gamma_s
};

const Sector_data& get_sector_data(Sector);

[[noreturn]] void throw_invalid_flavours(int);
[[noreturn]] void throw_invalid_sector();

} // namespace detail

} // namespace flexiblesusy::lfv_running

#endif
