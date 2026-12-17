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

#include "observables/lfv_running/lepton_basis.hpp"

#include "error.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <array>
#include <complex>
#include <string>

namespace flexiblesusy::lfv_running
{

namespace
{

void check_generation(int a)
{
   if (a < 0 || a > 2) {
      throw SetupError("lfv_running: invalid lepton generation " +
                       std::to_string(a));
   }
}

} // anonymous namespace

Sector get_sector(int i, int o)
{
   if (i == 1 && o == 0) {
      return Sector::mue;
   }
   if (i == 2 && o == 1) {
      return Sector::mutau;
   }
   if (i == 2 && o == 0) {
      return Sector::taue;
   }
   throw SetupError("lfv_running: no sector for the transition " +
                    std::to_string(i) + " -> " + std::to_string(o));
}

Coefficients leptonic_to_jms(Sector sector, const Leptonic_matching& m)
{
   const auto& data = detail::get_lepton_basis_data(sector);
   Coefficients c = Coefficients::Zero(n_operators);

   c(data.dipole_oi) = m.DR * m.mass;
   c(data.dipole_io) = std::conj(m.DL) * m.mass;

   for (int a = 0; a < 3; ++a) {
      for (const auto& e : data.to_jms[a]) {
         const std::complex<double> z =
            e.t * m.penguins[a][e.n] + e.box * m.boxes[a][e.n];
         c(e.key) += e.conj ? std::conj(z) : z;
      }
   }

   return c;
}

Amplitude jms_to_amplitude(Sector sector, int a, const Coefficients& c)
{
   check_generation(a);
   const auto& data = detail::get_lepton_basis_data(sector);
   Amplitude amp{};

   for (const auto& e : data.from_jms[a]) {
      amp[e.n] += e.t * (e.conj ? std::conj(c(e.key)) : c(e.key));
   }

   return amp;
}

std::array<std::complex<double>, 2>
jms_to_dipoles(Sector sector, const Coefficients& c, double mass)
{
   const auto& data = detail::get_lepton_basis_data(sector);
   return {std::conj(c(data.dipole_io)) / mass, c(data.dipole_oi) / mass};
}

Coefficients semileptonic_to_jms(Sector sector, const Semileptonic_matching& m)
{
   const auto& data = detail::get_semileptonic_basis_data(sector);
   Coefficients c = Coefficients::Zero(n_operators);

   for (int q = 0; q < n_quarks; ++q) {
      for (const auto& e : data.to_jms[q]) {
         const std::complex<double> z = e.t * m.quarks[q][e.n];
         c(e.key) += e.conj ? std::conj(z) : z;
      }
   }

   return c;
}

Amplitude jms_to_semileptonic(Sector sector, Quark q, const Coefficients& c)
{
   const auto& data = detail::get_semileptonic_basis_data(sector);
   Amplitude amp{};

   for (const auto& e : data.from_jms[static_cast<int>(q)]) {
      amp[e.n] += e.t * (e.conj ? std::conj(c(e.key)) : c(e.key));
   }

   return amp;
}

} // namespace flexiblesusy::lfv_running
