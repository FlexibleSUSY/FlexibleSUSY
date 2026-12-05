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

#ifndef NEUTRON_EDM_H
#define NEUTRON_EDM_H

namespace softsusy
{
class QedQcd;
} // namespace softsusy

namespace flexiblesusy
{
namespace neutron_edm
{

/// hbar c [GeV cm], to convert an EDM from 1/GeV to cm
constexpr double hbarc_GeV_cm = 1.973269804e-14;

/// hadronic scale of the tensor charges [GeV]
constexpr double scale_tensor_charges = 2.;

/// hadronic scale of the QCD sum rule for the chromo-EDMs [GeV]
constexpr double scale_sum_rules = 1.;

/**
 * @brief Electric and chromo-electric dipole moments of the light quarks
 *
 * The dipole moments are defined by
 *
 * L = -i/2 d_q e qbar sigma^{mu nu} gamma_5 q F_{mu nu}
 *     -i/2 cd_q g_s qbar sigma^{mu nu} T^a gamma_5 q G^a_{mu nu}
 *
 * with the covariant derivative D = d + i e Q A + i g_s T^a G^a,
 * i.e. the same sign for the photon and the gluon couplings.  The
 * EDMs d_q are given in units of the elementary charge e (i.e. d_q
 * is the EDM divided by e), all moments are in 1/GeV.
 */
struct Quark_dipoles {
   double d_u{0.};  ///< EDM of the up quark / e
   double d_d{0.};  ///< EDM of the down quark / e
   double d_s{0.};  ///< EDM of the strange quark / e
   double cd_u{0.}; ///< chromo-EDM of the up quark
   double cd_d{0.}; ///< chromo-EDM of the down quark
   double cd_s{0.}; ///< chromo-EDM of the strange quark
};

/// strong coupling at one loop, with flavour thresholds at mc(mc), mb(mb) and
/// the top pole mass
double alpha_s_lo(double scale, const softsusy::QedQcd&);

/// leading-order QCD running of the quark (C)EDMs from scale_from to scale_to
Quark_dipoles run_dipoles(const Quark_dipoles&, double scale_from,
                          double scale_to, const softsusy::QedQcd&);

/// neutron EDM / e [1/GeV] from the quark (C)EDMs given at the scale
double calculate_neutron_edm(const Quark_dipoles&, double scale,
                             const softsusy::QedQcd&);

} // namespace neutron_edm
} // namespace flexiblesusy

#endif
