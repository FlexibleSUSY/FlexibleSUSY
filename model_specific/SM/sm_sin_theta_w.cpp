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

#include "sm_sin_theta_w.hpp"
#include "Cl2.hpp"
#include "Li2.hpp"
#include "config.h"
#include "logger.hpp"
#include "sm_mw.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace flexiblesusy
{
namespace sm_sin_theta_w
{

namespace
{

constexpr double pi = std::numbers::pi;
constexpr double pi2 = pi * pi;

constexpr double sqr(double x) noexcept { return x * x; }

/// g(x) from Eq. (8) of hep-ph/9603374
double g(double x) noexcept
{
   if (x <= 4) {
      return std::sqrt(4 - x) * (pi - 2 * std::asin(std::sqrt(x / 4)));
   }
   const double s = std::sqrt(1 - 4 / x);
   return 2 * std::sqrt(x / 4 - 1) * std::log((1 - s) / (1 + s));
}

/// phi(z) from Eq. (8) of hep-ph/9603374
double phi(double z) noexcept
{
   if (std::abs(z - 1) < 1e-8) {
      return 8 * std::numbers::ln2;
   }
   if (z < 1) {
      return 4 * std::sqrt(z / (1 - z)) * Cl2(2 * std::asin(std::sqrt(z)));
   }
   const double lam = std::sqrt(1 - 1 / z);
   return (-4 * Li2((1 - lam) / 2) + 2 * sqr(std::log((1 - lam) / 2)) -
           sqr(std::log(4 * z)) + pi2 / 3) /
          lam;
}

constexpr double GF_ref = 1.1663781e-5; ///< Table 1 of arXiv:1411.7040
constexpr double MZ_ref = 91.1876;      ///< Table 1 of arXiv:1411.7040
constexpr double da5had_ref = 0.02750;  ///< Table 1 of arXiv:1411.7040

/// SM predictions for Q = MZ, parametrizations from arXiv:1411.7040
struct SM_reference {
   double alpha_em{0.};     ///< MS-bar alpha_em(MZ)
   double sin2_theta_w{0.}; ///< MS-bar sin^2(theta_W)(MZ)
   double mw{0.};           ///< W boson pole mass
   double delta_rw_ho{0.};  ///< higher orders of Delta r_W
   double y_ho{0.};         ///< higher orders of Y = 1 - 1/rho-hat
};

SM_reference calculate_reference(double mt, double mh, double as) noexcept
{
   const double log_h = std::log(mh / 125.15);
   const double log_t = std::log(mt / 173.34);
   const double dt = sqr(mt / 173.34) - 1;
   const double das = as / 0.1184 - 1;

   SM_reference r;
   r.alpha_em = 1 / 128.13385 + 1e-3 * (-0.00005246 * log_h -
                                        0.01688835 * log_t + 0.00014109 * das);
   r.sin2_theta_w = 0.2314483 + 0.0005001 * log_h - 0.0026004 * dt +
                    0.0000279 * log_h * dt + 0.0005015 * das;
   r.mw = sm_mw::calculate_mw_pole_SM_fit_MSbar(mh, mt, as, da5had_ref).first;

   const double ds = r.sin2_theta_w / 0.231 - 1;
   r.delta_rw_ho = 1e-4 * (-2.8472779 + 1.620742 * ds + 1.773226 * log_t -
                           0.364310 * log_h + 1.137797 * das);
   r.y_ho = 1e-4 * (-18.616753 + 15.972019 * ds - 16.216781 * dt +
                    0.0152367 * log_h - 13.633472 * das);

   return r;
}

} // anonymous namespace

/**
 * Calculates \f$\rho^{(2)}\f$, the 2-loop correction of
 * \f$O(G_F^2 m_t^4)\f$ to \f$\Delta\hat{\rho}\f$ for \f$M_Z \to 0\f$ and an
 * arbitrary Higgs boson mass, from the first two lines of Eq. (10b) of
 * hep-ph/9603374.
 *
 * For very light and very heavy Higgs bosons, where large terms cancel in
 * this formula, its expansions are used, Eqs. (C.7) and (C.8) of
 * hep-ph/9606211.  They are in terms of \f$r = (m_h/m_t)^2\f$, although
 * hep-ph/9606211 writes \f$\rho^{(2)}(m_h/m_t)\f$.
 *
 * @param mh_over_mt ratio of Higgs mass over top quark mass
 *
 * @return \f$\rho^{(2)}\f$
 */
double rho_2(double mh_over_mt)
{
   if (mh_over_mt <= std::numeric_limits<double>::epsilon()) {
#if defined(ENABLE_VERBOSE) || defined(ENABLE_DEBUG)
      WARNING("rho_2: invalid ratio m_h/m_t = " << mh_over_mt);
      WARNING("-> setting 2-loop corrections ~ xt^2 to 0");
#endif
      return 0.;
   }

   const double r = sqr(mh_over_mt);
   const double r2 = sqr(r);
   const double logr = std::log(r);

   if (mh_over_mt < 0.05) {
      return 19 - 16.5 * r + 43. / 12 * r2 + 7. / 120 * r2 * r -
             pi * mh_over_mt * (4 - 1.5 * r + 3. / 32 * r2 + r2 * r / 256) -
             pi2 * (2 - 2 * r + 0.5 * r2) - logr * (3 * r - 0.5 * r2);
   }

   if (mh_over_mt > 20) {
      const double rm1 = 1 / r, rm2 = sqr(rm1), rm3 = rm2 * rm1,
                   rm4 = rm3 * rm1, rm5 = rm4 * rm1;
      return sqr(logr) *
                (1.5 - 9 * rm1 - 15 * rm2 - 48 * rm3 - 168 * rm4 - 612 * rm5) -
             logr * (13.5 + 4 * rm1 - 125. / 4 * rm2 - 558. / 5 * rm3 -
                     8307. / 20 * rm4 - 109321. / 70 * rm5) +
             pi2 * (1 - 4 * rm1 - 5 * rm2 - 16 * rm3 - 56 * rm4 - 204 * rm5) +
             49. / 4 + 2. / 3 * rm1 + 1613. / 48 * rm2 + 87.57 * rm3 +
             341959. / 1200 * rm4 + 9737663. / 9800 * rm5;
   }

   return 25 - 4 * r + (0.5 - 1 / r) * pi2 + 0.5 * (r - 4) * mh_over_mt * g(r) +
          (-6 - 6 * r + 0.5 * r2) * logr +
          (6 / r - 15 + 12 * r - 3 * r2) * Li2(1 - r) +
          1.5 * (-10 + 6 * r - r2) * phi(r / 4);
}

/**
 * Calculates the higher-order SM corrections to \f$\Delta\hat{\rho}\f$ and
 * \f$\Delta\hat{r}\f$ at \f$Q = M_Z\f$ which are not contained in
 * Eqs. (C.5) and (C.6) of hep-ph/9606211 (BPMZ): the complete 2-loop
 * corrections and the leading 3-loop ones, from the parametrizations of
 * \f$\Delta\hat{r}_W\f$ and \f$\hat{Y}\f$ in arXiv:1411.7040.
 *
 * The two papers define \f$\Delta\hat{r}\f$ differently.  In
 * arXiv:1411.7040
 *
 * \f$\hat{s}^2\hat{c}^2 = \frac{\pi\hat{\alpha}}{\sqrt{2} G_F M_Z^2}
 *    \frac{1 + \Delta\hat{r}_W}{\hat{\rho}},
 *    \qquad \hat{\rho} = \frac{1}{1 - \hat{Y}}\f$
 *
 * i.e. \f$1 - \Delta\hat{r} = \hat{\rho}/(1 + \Delta\hat{r}_W)\f$, with
 * \f$\Delta\hat{r}_W = a_1 + a_2\f$ and \f$\hat{Y} = Y_1 + Y_2\f$ (1-loop
 * part and higher orders).  If \f$\hat{\rho}\f$ contains \f$Y_2\f$, the
 * 1-loop formula of BPMZ equals
 * \f$1 - \Delta\hat{r}_1 = \hat{\rho}(1 - a_1 - Y_2)\f$.  The missing part
 * of \f$\Delta\hat{r}\f$ is the difference of the two expressions; besides
 * the higher orders it contains \f$a_1^2\f$.  The 2-loop terms of BPMZ are
 * subtracted, because they are added separately with the couplings of the
 * model.
 *
 * The result depends on SM input parameters only, by construction not on
 * the parameters of a BSM model (such as its weak mixing angle or its
 * 1-loop \f$\Delta\hat{r}\f$), so that it doesn't generate higher-order
 * logarithms of heavy BSM masses, see section 2 of arXiv:2204.05285.
 *
 * The parametrizations hold near the measured values of the input
 * parameters.  Outside of 100 < mh/GeV < 150, 165 < mt/GeV < 180 and
 * 0.11 < alpha_s(MZ) < 0.13 the values at the boundary are used.
 *
 * @param in SM input parameters
 *
 * @return higher-order corrections
 */
Higher_orders calculate_higher_orders(const Inputs& in)
{
   const double mt = std::clamp(in.mt_pole, 165., 180.);
   const double mh = std::clamp(in.mh_pole, 100., 150.);
   const double as_mt = std::clamp(in.alpha_s_mt, 0.10, 0.12);
   const double as_mz = std::clamp(in.alpha_s_mz, 0.11, 0.13);

   const SM_reference ref = calculate_reference(mt, mh, as_mz);
   const double s2 = ref.sin2_theta_w;
   const double c2 = 1 - s2;
   const double mt2 = sqr(mt), mz2 = sqr(MZ_ref), mw2 = sqr(ref.mw);

   // 2-loop terms of Eqs. (C.5) and (C.6) of hep-ph/9606211
   const double qcd = ref.alpha_em * as_mt / (4 * pi2 * s2);
   const double logt = std::log(mt / MZ_ref);
   const double rho_qcd =
      qcd * (-2.145 * mt2 / mw2 + 1.262 * logt - 2.24 - 0.85 * mz2 / mt2);
   const double r_qcd =
      qcd / c2 * (2.145 * mt2 / mz2 + 0.575 * logt - 0.224 - 0.144 * mz2 / mt2);
   const double higgs =
      3 * sqr(GF_ref * mt2 / (8 * pi2 * std::numbers::sqrt2)) * rho_2(mh / mt);

   const double rho_hat = mw2 / (mz2 * c2);
   // 1 + a_1 + a_2
   const double one_plus_rw =
      std::numbers::sqrt2 * GF_ref * mw2 * s2 / (pi * ref.alpha_em);
   const double a1 = one_plus_rw - 1 - ref.delta_rw_ho;
   const double one_minus_r1 = rho_hat * (1 - a1 - ref.y_ho);
   const double r_ho = one_minus_r1 - rho_hat / one_plus_rw;

   return {ref.y_ho - rho_qcd - higgs,
           (r_ho - r_qcd) / one_minus_r1 + higgs * rho_hat};
}

} // namespace sm_sin_theta_w
} // namespace flexiblesusy
