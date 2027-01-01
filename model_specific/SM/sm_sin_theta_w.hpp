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

#ifndef SM_SIN_THETA_W_H
#define SM_SIN_THETA_W_H

namespace flexiblesusy
{
namespace sm_sin_theta_w
{

/// SM input parameters of the higher-order corrections
struct Inputs {
   double mt_pole{0.};    ///< top quark pole mass
   double mh_pole{0.};    ///< SM-like Higgs boson pole mass
   double alpha_s_mt{0.}; ///< alpha_s^{SM(5)} at Q = mt_pole
   double alpha_s_mz{0.}; ///< alpha_s^{SM(5)} at Q = MZ
};

/// higher-order SM corrections beyond Eqs. (C.5) and (C.6) of hep-ph/9606211
struct Higher_orders {
   /// to be added to the 2-loop terms in the numerator of Eq. (C.6)
   double delta_rho_hat{0.};
   /// to be multiplied by 1 - (1-loop part) and added to Eq. (C.5)
   double delta_r_hat{0.};
};

/// 2-loop Higgs-top correction rho^(2) of O(GF^2 mt^4)
double rho_2(double mh_over_mt);

/// higher-order SM corrections at Q = MZ that are missing in hep-ph/9606211
Higher_orders calculate_higher_orders(const Inputs&);

} // namespace sm_sin_theta_w
} // namespace flexiblesusy

#endif
