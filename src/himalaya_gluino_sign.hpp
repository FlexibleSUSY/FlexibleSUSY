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

#ifndef HIMALAYA_GLUINO_SIGN_H
#define HIMALAYA_GLUINO_SIGN_H

namespace flexiblesusy
{

/**
 * Himalaya's expressions assume a positive gluino mass parameter, and
 * Himalaya rejects a negative one.  If the gluino mass is negative,
 * this function changes the signs of all gaugino masses, of the
 * trilinear couplings and of mu (and so of the sfermion mixing angles).
 * This is an R rotation, i.e. the parameters describe the same physical
 * point.
 *
 * @tparam Parameters himalaya::Parameters (of Himalaya 1 or later)
 * @param pars parameters, with a signed gluino mass pars.MG
 */
template <class Parameters>
void make_gluino_mass_positive(Parameters& pars)
{
   if (!(pars.MG < 0.)) {
      return;
   }

   pars.MG = -pars.MG;
   pars.mu = -pars.mu;
   pars.s2t = -pars.s2t;
   pars.s2b = -pars.s2b;

   if constexpr (requires { pars.Au; }) {
      pars.M1 = -pars.M1;
      pars.M2 = -pars.M2;
      pars.Au = -pars.Au;
      pars.Ad = -pars.Ad;
      pars.Ae = -pars.Ae;
      pars.s2tau = -pars.s2tau;
      pars.theta_t = -pars.theta_t;
      pars.theta_b = -pars.theta_b;
      pars.theta_tau = -pars.theta_tau;
   } else { // Himalaya 1
      pars.At = -pars.At;
      pars.Ab = -pars.Ab;
   }
}

} // namespace flexiblesusy

#endif
