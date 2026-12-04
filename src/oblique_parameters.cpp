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

#include "oblique_parameters.hpp"
#include "loop_libraries/loop_library.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace flexiblesusy
{
namespace oblique_parameters
{

namespace
{

constexpr double sqr(double x) noexcept { return x * x; }

constexpr double one_over_16_pi_sqr =
   1. / (16. * std::numbers::pi * std::numbers::pi);

/**
 * Loop functions as in the generated models
 * (templates/mass_eigenstates.cpp.in), so that the SM-like
 * contributions of a model and of its reference cancel exactly.
 * All arguments are squared masses and momenta.
 */
class Loop_functions
{
public:
   explicit Loop_functions(double scale) : scl2(sqr(scale)) {}

   double A0(double m) const { return Loop_library::get().A0(m, scl2).real(); }
   double B0(double p, double m1, double m2) const
   {
      return Loop_library::get().B0(p, m1, m2, scl2).real();
   }
   double B00(double p, double m1, double m2) const
   {
      return Loop_library::get().B00(p, m1, m2, scl2).real();
   }
   double G0(double p, double m1, double m2) const
   {
      return (p - m1 - m2) * Loop_library::get().B0(p, m1, m2, scl2).real() -
             Loop_library::get().A0(m1, scl2).real() -
             Loop_library::get().A0(m2, scl2).real();
   }
   double H0(double p, double m1, double m2) const
   {
      return 4.0 * Loop_library::get().B00(p, m1, m2, scl2).real() +
             G0(p, m1, m2);
   }

private:
   double scl2{};
};

/// SM couplings in SARAH's conventions (as in the generated SM)
struct Couplings {
   explicit Couplings(const SM_reference& sm)
      : e(sm.e), cw(sm.mw / sm.mz), sw(std::sqrt(1. - sqr(cw))), g(sm.e / sw),
        gc(g * cw)
   {
   }

   double e{}, cw{}, sw{}, g{}, gc{};

   /// Z coupling to a left- or right-handed fermion with charge q
   /// and weak isospin t3
   double z_ff(double q, double t3) const
   {
      return g / cw * (q * sqr(sw) - t3);
   }
   /// photon coupling to a fermion with charge q
   double a_ff(double q) const { return -e * q; }
};

struct Fermion {
   double nc{}; ///< number of colours
   double q{};  ///< electric charge
   double t3{}; ///< weak isospin of the left-handed component
   double m{};  ///< mass
};

std::array<Fermion, 12> make_fermions(const SM_reference& sm)
{
   std::array<Fermion, 12> f{};
   for (int i = 0; i < 3; ++i) {
      f[i] = Fermion{3., 2. / 3., 0.5, sm.mu[i]};
      f[3 + i] = Fermion{3., -1. / 3., -0.5, sm.md[i]};
      f[6 + i] = Fermion{1., -1., -0.5, sm.me[i]};
      f[9 + i] = Fermion{1., 0., 0.5, 0.};
   }
   return f;
}

} // anonymous namespace

double sm_self_energy_zz(const SM_reference& sm, double p)
{
   const Loop_functions lf(sm.scale);
   const Couplings c(sm);
   const double p2 = sqr(p), mw2 = sqr(sm.mw), mz2 = sqr(sm.mz),
                mh2 = sqr(sm.mh);
   const double g2 = sqr(c.g), cw2 = sqr(c.cw), sw2 = sqr(c.sw),
                gc2 = sqr(c.gc);
   const double rMS = sm.rMS;

   double result = 0.;

   // Higgs and Goldstone bosons (Goldstone masses = gauge boson masses)
   result += 0.5 * lf.A0(mz2) * 0.5 * g2 / cw2;
   result += -4. * 0.25 * g2 / cw2 * lf.B00(p2, mz2, mh2);
   result += 0.5 * lf.A0(mh2) * 0.5 * g2 / cw2;
   result += g2 * mz2 / cw2 * lf.B0(p2, mz2, mh2);
   result += -4. * sqr(0.5 * c.g / c.cw * (cw2 - sw2)) * lf.B00(p2, mw2, mw2);
   result += lf.A0(mw2) * 0.5 * g2 * sqr(cw2 - sw2) / cw2;
   result += 2. * sqr(c.e * sm.mw * c.sw / c.cw) * lf.B0(p2, mw2, mw2);

   // ghosts
   result += 2. * gc2 * lf.B00(p2, mw2, mw2);

   // W bosons
   result += -lf.A0(mw2) * (4. * (-2. * gc2) + gc2 + gc2);
   result += 2. * (-2. * gc2) * mw2 * rMS;
   result += -gc2 * (2. * lf.A0(mw2) + 10. * lf.B00(p2, mw2, mw2) +
                     2. * lf.B0(p2, mw2, mw2) * (mw2 + 2. * p2) -
                     2. * (2. * mw2 - p2 / 3.) * rMS);

   // fermions
   for (const auto& f : make_fermions(sm)) {
      const double cl = c.z_ff(f.q, f.t3);
      const double cr = c.z_ff(f.q, 0.);
      const double m2 = sqr(f.m);
      result += f.nc * ((sqr(cl) + sqr(cr)) * lf.H0(p2, m2, m2) +
                        4. * lf.B0(p2, m2, m2) * m2 * cl * cr);
   }

   return result * one_over_16_pi_sqr;
}

double sm_self_energy_ww(const SM_reference& sm, double p)
{
   const Loop_functions lf(sm.scale);
   const Couplings c(sm);
   const double p2 = sqr(p), mw2 = sqr(sm.mw), mz2 = sqr(sm.mz),
                mh2 = sqr(sm.mh);
   const double g2 = sqr(c.g), e2 = sqr(c.e), gc2 = sqr(c.gc);
   const double rMS = sm.rMS;

   double result = 0.;

   // Higgs and Goldstone bosons
   result += 0.5 * lf.A0(mz2) * 0.5 * g2;
   result += -4. * 0.25 * g2 * lf.B00(p2, mz2, mw2);
   result += g2 * mw2 * lf.B0(p2, mw2, mh2);
   result += 0.5 * lf.A0(mh2) * 0.5 * g2;
   result += -4. * 0.25 * g2 * lf.B00(p2, mh2, mw2);
   result += lf.A0(mw2) * 0.5 * g2;
   result += e2 * mw2 * lf.B0(p2, 0., mw2);
   result += sqr(c.e * sm.mw * c.sw / c.cw) * lf.B0(p2, mz2, mw2);

   // ghosts
   result += e2 * lf.B00(p2, mw2, 0.);
   result += e2 * lf.B00(p2, 0., mw2);
   result += gc2 * lf.B00(p2, mz2, mw2);
   result += gc2 * lf.B00(p2, mw2, mz2);

   // gauge bosons
   result += -lf.A0(mw2) * (2. * g2 + 4. * (-g2) + (-g2));
   result += 2. * (-g2) * mw2 * rMS;
   result += -0.5 * lf.A0(mz2) * (4. * (-2. * gc2) + gc2 + gc2);
   result += (-2. * gc2) * mz2 * rMS;
   result +=
      -e2 * (lf.A0(mw2) + 10. * lf.B00(p2, mw2, 0.) +
             lf.B0(p2, mw2, 0.) * (mw2 + 4. * p2) - 2. * (mw2 - p2 / 3.) * rMS);
   result += -gc2 * (lf.A0(mw2) + lf.A0(mz2) + 10. * lf.B00(p2, mz2, mw2) +
                     lf.B0(p2, mz2, mw2) * (mw2 + mz2 + 4. * p2) -
                     2. * (mw2 + mz2 - p2 / 3.) * rMS);

   // fermions
   for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
         result += 3. * 0.5 * g2 * sm.ckm2(i, j) *
                   lf.H0(p2, sqr(sm.md[j]), sqr(sm.mu[i]));
      }
      result += 0.5 * g2 * lf.H0(p2, sqr(sm.me[i]), 0.);
   }

   return result * one_over_16_pi_sqr;
}

double sm_self_energy_aa(const SM_reference& sm, double p)
{
   const Loop_functions lf(sm.scale);
   const Couplings c(sm);
   const double p2 = sqr(p), mw2 = sqr(sm.mw);
   const double e2 = sqr(c.e);
   const double rMS = sm.rMS;

   double result = 0.;

   // Goldstone bosons
   result += -4. * e2 * lf.B00(p2, mw2, mw2);
   result += 2. * e2 * lf.A0(mw2);
   result += 2. * e2 * mw2 * lf.B0(p2, mw2, mw2);

   // ghosts
   result += 2. * e2 * lf.B00(p2, mw2, mw2);

   // W bosons
   result += -lf.A0(mw2) * (e2 + e2 + 4. * (-2. * e2));
   result += 2. * (-2. * e2) * mw2 * rMS;
   result += -e2 * (2. * lf.A0(mw2) + 10. * lf.B00(p2, mw2, mw2) +
                    2. * lf.B0(p2, mw2, mw2) * (mw2 + 2. * p2) -
                    2. * (2. * mw2 - p2 / 3.) * rMS);

   // fermions
   for (const auto& f : make_fermions(sm)) {
      const double ca = c.a_ff(f.q);
      const double m2 = sqr(f.m);
      result += f.nc * (2. * sqr(ca) * lf.H0(p2, m2, m2) +
                        4. * lf.B0(p2, m2, m2) * m2 * sqr(ca));
   }

   return result * one_over_16_pi_sqr;
}

double sm_self_energy_az(const SM_reference& sm, double p)
{
   const Loop_functions lf(sm.scale);
   const Couplings c(sm);
   const double p2 = sqr(p), mw2 = sqr(sm.mw);
   const double e2 = sqr(c.e), cw2 = sqr(c.cw), sw2 = sqr(c.sw);
   const double egc = c.e * c.gc;
   const double rMS = sm.rMS;

   double result = 0.;

   // Goldstone bosons
   result += lf.A0(mw2) * e2 * (cw2 - sw2) / (c.sw * c.cw);
   result += -4. * lf.B00(p2, mw2, mw2) * c.e * 0.5 * c.g / c.cw * (cw2 - sw2);
   result += 4. * lf.B0(p2, mw2, mw2) * (-e2 * mw2 * c.sw / c.cw);

   // ghosts
   result += 2. * egc * lf.B00(p2, mw2, mw2);

   // W bosons
   result += -lf.A0(mw2) * (egc + 4. * (-2. * egc) + egc);
   result += 2. * (-2. * egc) * mw2 * rMS;
   result += egc * (2. * lf.A0(mw2) + 10. * lf.B00(p2, mw2, mw2) +
                    2. * lf.B0(p2, mw2, mw2) * (mw2 + 2. * p2) -
                    2. * (2. * mw2 - p2 / 3.) * rMS);

   // fermions
   for (const auto& f : make_fermions(sm)) {
      const double ca = c.a_ff(f.q);
      const double cl = c.z_ff(f.q, f.t3);
      const double cr = c.z_ff(f.q, 0.);
      const double m2 = sqr(f.m);
      result += f.nc * (ca * (cl + cr) * lf.H0(p2, m2, m2) +
                        2. * lf.B0(p2, m2, m2) * ca * (cl + cr) * m2);
   }

   return result * one_over_16_pi_sqr;
}

Gauge_self_energies calculate_sm_self_energies(const SM_reference& sm,
                                               double mz_ext, double mw_ext)
{
   Gauge_self_energies se;
   se.zz_0 = sm_self_energy_zz(sm, 0.);
   se.zz_mz = sm_self_energy_zz(sm, mz_ext);
   se.ww_0 = sm_self_energy_ww(sm, 0.);
   se.ww_mw = sm_self_energy_ww(sm, mw_ext);
   se.az_mz = sm_self_energy_az(sm, mz_ext);
   se.aa_mz = sm_self_energy_aa(sm, mz_ext);
   return se;
}

Oblique_parameters
calculate_oblique_parameters(const Gauge_self_energies& model,
                             const SM_reference& sm, double mz_ext,
                             double mw_ext)
{
   const auto ref = calculate_sm_self_energies(sm, mz_ext, mw_ext);

   // new physics contributions in the sign convention of the PDG
   // review: Pi_PDG = -Pi_FS
   const double zz_0 = -(model.zz_0 - ref.zz_0);
   const double zz_mz = -(model.zz_mz - ref.zz_mz);
   const double ww_0 = -(model.ww_0 - ref.ww_0);
   const double ww_mw = -(model.ww_mw - ref.ww_mw);
   const double az_mz = -(model.az_mz - ref.az_mz);
   const double aa_mz = -(model.aa_mz - ref.aa_mz);

   const double alpha = sqr(sm.e) / (4. * std::numbers::pi);
   const double cw2 = sqr(sm.mw / sm.mz);
   const double sw2 = 1. - cw2;
   const double sw = std::sqrt(sw2), cw = std::sqrt(cw2);
   const double mz2 = sqr(mz_ext), mw2 = sqr(mw_ext);

   const double dzz = (zz_mz - zz_0) / mz2;
   const double dww = (ww_mw - ww_0) / mw2;

   Oblique_parameters result;
   result.T = (ww_0 / sqr(sm.mw) - zz_0 / sqr(sm.mz)) / alpha;
   result.S = 4. * sw2 * cw2 / alpha *
              (dzz - (cw2 - sw2) / (sw * cw) * az_mz / mz2 - aa_mz / mz2);
   result.U =
      4. * sw2 / alpha *
      (dww - cw2 * dzz - 2. * sw * cw * az_mz / mz2 - sw2 * aa_mz / mz2);

   return result;
}

} // namespace oblique_parameters
} // namespace flexiblesusy
