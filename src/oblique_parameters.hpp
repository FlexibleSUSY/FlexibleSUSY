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

#ifndef OBLIQUE_PARAMETERS_H
#define OBLIQUE_PARAMETERS_H

#include <Eigen/Core>

#include <array>

/**
 * @file oblique_parameters.hpp
 *
 * @brief Oblique parameters S, T, U of new physics.
 *
 * The oblique parameters are calculated at one loop from the
 * difference of the transverse gauge boson self-energies of a model
 * and of a Standard Model reference with the same gauge couplings,
 * W and Z masses, fermion masses and quark mixing, and a Higgs boson
 * with the mass of the most SM-like Higgs boson of the model.  The
 * definitions are those of the PDG review "Electroweak model and
 * constraints on new physics" (section "Constraints on new physics"),
 * with self-energies at p^2 = MZ^2 and MW^2 instead of derivatives at
 * p^2 = 0, which are also used by SARAH/SPheno.
 *
 * The self-energies are given in FlexibleSUSY's sign convention, where
 * the pole mass is M^2 = m^2 - Re Pi(M^2), which is the opposite of
 * the convention of the PDG review.  They are given in the 't
 * Hooft-Feynman gauge and in the MS-bar (rMS = 1) or DR-bar (rMS = 0)
 * scheme, as the self-energies of the generated models.
 */

namespace flexiblesusy
{
namespace oblique_parameters
{

/// transverse gauge boson self-energies (FlexibleSUSY's sign convention)
struct Gauge_self_energies {
   double zz_0{};  ///< Pi_ZZ(0)
   double zz_mz{}; ///< Pi_ZZ(p^2 = MZ^2)
   double ww_0{};  ///< Pi_WW(0)
   double ww_mw{}; ///< Pi_WW(p^2 = MW^2)
   double az_mz{}; ///< Pi_{gamma Z}(p^2 = MZ^2)
   double aa_mz{}; ///< Pi_{gamma gamma}(p^2 = MZ^2)
};

/// parameters of the Standard Model reference
struct SM_reference {
   double e{};                 ///< electromagnetic coupling
   double mw{};                ///< W boson mass (tree-level)
   double mz{};                ///< Z boson mass (tree-level)
   double mh{};                ///< Higgs boson mass
   std::array<double, 3> mu{}; ///< up-type quark masses
   std::array<double, 3> md{}; ///< down-type quark masses
   std::array<double, 3> me{}; ///< charged lepton masses
   Eigen::Matrix3d ckm2{
      Eigen::Matrix3d::Identity()}; ///< |V_ij|^2 (i = up, j = down)
   double scale{};                  ///< renormalization scale
   double rMS{};                    ///< 1 for MS-bar, 0 for DR-bar
};

/// oblique parameters S, T, U
struct Oblique_parameters {
   double S{};
   double T{};
   double U{};
};

/// Pi_ZZ(p^2) of the Standard Model reference
double sm_self_energy_zz(const SM_reference&, double p);
/// Pi_WW(p^2) of the Standard Model reference
double sm_self_energy_ww(const SM_reference&, double p);
/// Pi_{gamma gamma}(p^2) of the Standard Model reference
double sm_self_energy_aa(const SM_reference&, double p);
/// Pi_{gamma Z}(p^2) of the Standard Model reference
double sm_self_energy_az(const SM_reference&, double p);

/// self-energies of the Standard Model reference at p = 0, mz_ext and mw_ext
Gauge_self_energies calculate_sm_self_energies(const SM_reference&,
                                               double mz_ext, double mw_ext);

/**
 * Oblique parameters from the self-energies of a model and of its
 * Standard Model reference.
 *
 * @param model self-energies of the model at p = 0, mz_ext and mw_ext
 * @param sm Standard Model reference
 * @param mz_ext Z boson mass used as momentum in S and U
 * @param mw_ext W boson mass used as momentum in U
 */
Oblique_parameters
calculate_oblique_parameters(const Gauge_self_energies& model,
                             const SM_reference& sm, double mz_ext,
                             double mw_ext);

} // namespace oblique_parameters
} // namespace flexiblesusy

#endif
