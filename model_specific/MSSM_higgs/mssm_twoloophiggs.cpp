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

#include "mssm_twoloophiggs.hpp"
#include "config.h"
#include "degenerate_masses.hpp"
#include "mssm_twoloophiggs.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

#ifdef ENABLE_THREADS
   #include <mutex>
   #define LOCK_MUTEX() std::lock_guard<std::mutex> lg(mtx_mssm)
   namespace flexiblesusy {namespace mssm_twoloophiggs {
   static std::mutex mtx_mssm; /// protects the common block listderivFS
   } // namespace mssm_twoloophiggs
} // namespace flexiblesusy
#else
   #define LOCK_MUTEX()
#endif

namespace flexiblesusy {
namespace mssm_twoloophiggs {

namespace {

template <typename T> T constexpr sqr(T a) { return a * a; }
template <typename T> T sqrtabs(T a) { return std::sqrt(std::abs(a)); }

/// Pietro Slavich implementation
Eigen::Matrix<double, 2, 1> tadpole_higgs_2loop_at_as_mssm_general(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2,
   double mu, double tanb, double vev2, double gs)
{
   Eigen::Matrix<double, 2, 1> result;

   ewsb2loopfs_(&mt2, &mg, &mst12, &mst22, &sxt, &cxt, &scale2, &mu, &tanb,
                &vev2, &gs, &result(0), &result(1));

   // workaround for intel or Eigen bug causing unexpected behaviour
   // of result.allFinite()
   if (!std::isfinite(result(0)) || !std::isfinite(result(1))) {
       result.setZero();
   }

   return -result;
}

/// Pietro Slavich implementation
Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_at_as_mssm_with_tadpoles_general(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs, int scheme)
{
   Eigen::Matrix<double, 2, 2> result;

   dszhiggsfs_(&mt2, &mg, &mst12, &mst22, &sxt, &cxt, &scale2, &mu, &tanb,
               &vev2, &gs, &scheme, &result(0, 0), &result(1, 1),
               &result(0, 1));

   result(1,0) = result(0,1);

   return -result;
}

double self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles_general(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs)
{
   double result;

   dszoddfs_(&mt2, &mg, &mst12, &mst22, &sxt, &cxt, &scale2, &mu, &tanb, &vev2,
             &gs, &result);

   return -result;
}

/// elements of a 2x2 sfermion mass matrix
struct Sfermion_mass_matrix {
   double ll, rr, lr;

   Sfermion_mass_matrix(double msf12, double msf22, double sx, double cx)
      : ll(msf12 * sqr(cx) + msf22 * sqr(sx)),
        rr(msf12 * sqr(sx) + msf22 * sqr(cx)), lr((msf12 - msf22) * sx * cx)
   {
   }

   /// calculates the masses (msf12 >= msf22) and the mixing angle
   void diagonalize(double& msf12, double& msf22, double& sx, double& cx) const
   {
      const double sum = ll + rr;
      const double diff = std::hypot(ll - rr, 2 * lr);
      const double theta = 0.5 * std::atan2(2 * lr, ll - rr);
      msf12 = 0.5 * (sum + diff);
      msf22 = 0.5 * (sum - diff);
      sx = std::sin(theta);
      cx = std::cos(theta);
   }
};

/**
 * Evaluates f(msf12, msf22, sx, cx) for a function of the sfermion masses
 * and mixing angle with spurious poles at msf12 = msf22.  Such a function
 * is smooth in the elements of the sfermion mass matrix, so close to the
 * poles the LL element is moved at fixed RR and LR elements.
 */
template <typename F>
auto evaluate_near_degenerate_sfermions(double msf12, double msf22, double sx,
                                        double cx, const F& f)
   -> decltype(f(msf12, msf22, sx, cx))
{
   constexpr double step = 0.05;
   const double delta = msf12 - msf22;

   if (std::abs(delta) >= 0.5 * step * std::max(msf12, msf22)) {
      return f(msf12, msf22, sx, cx);
   }

   const Sfermion_mass_matrix matrix(msf12, msf22, sx, cx);
   constexpr std::array<Singular_pair<double>, 1> pairs = {{{0, 1}}};

   return evaluate_near_degenerate_masses(
      std::array<double, 2>{matrix.ll, matrix.rr},
      std::array<double, 2>{step, 0.}, pairs,
      [&f, &matrix](const std::array<double, 2>& m) {
         auto shifted = matrix;
         shifted.ll = m[0];
         shifted.rr = m[1];
         double m12 = 0;
         double m22 = 0;
         double s = 0;
         double c = 0;
         shifted.diagonalize(m12, m22, s, c);
         return f(m12, m22, s, c);
      });
}

/// squark masses and mixing angles, on which the O(at^2) routines depend
struct Squark_mixing {
   double mst12, mst22, msb12, msb22, sxt, cxt, sxb, cxb;
};

/**
 * Evaluates f(m) for a function of the stop and sbottom masses and
 * mixing angles with spurious poles at equal stop or sbottom masses and
 * at vanishing stop or sbottom mixing.  f is smooth in the elements of
 * the squark mass matrices.  Close to the poles, the LL and LR elements
 * are therefore moved away from them in both directions along a line,
 * and f is interpolated from 6 points, as in
 * evaluate_near_degenerate_masses().
 *
 * Moving LL and LR together keeps the mixing angle of degenerate, unmixed
 * squarks away from zero at all points.
 *
 * @param mt2 squared top mass
 * @param mb2 squared bottom mass
 * @param m squark masses and mixing angles
 * @param f function of Squark_mixing
 */
template <typename F>
auto evaluate_near_squark_poles(double mt2, double mb2, const Squark_mixing& m,
                                const F& f) -> decltype(f(m))
{
   // step sizes of LL (relative) and of X_q = LR/m_q (relative to the
   // squark mass).  Different steps for stops and sbottoms keep them apart
   // from each other when all of them are degenerate.
   constexpr double step_t = 0.05;
   constexpr double step_b = 0.035;
   constexpr double step_x = 0.1;

   const Sfermion_mass_matrix stop(m.mst12, m.mst22, m.sxt, m.cxt);
   const Sfermion_mass_matrix sbottom(m.msb12, m.msb22, m.sxb, m.cxb);

   const auto ll_step = [](double m12, double m22, double ll, double step) {
      const bool is_close =
         std::abs(m12 - m22) < 0.5 * step * std::max(m12, m22);
      return is_close ? step * ll : 0.;
   };
   const auto lr_step = [](double mq2, const Sfermion_mass_matrix& mat) {
      const double h = step_x * std::sqrt(mq2 * std::max(mat.ll, mat.rr));
      return std::abs(mat.lr) < 0.5 * h ? h : 0.;
   };

   const double dll_t = ll_step(m.mst12, m.mst22, stop.ll, step_t);
   const double dll_b = ll_step(m.msb12, m.msb22, sbottom.ll, step_b);
   const double dlr_t = lr_step(mt2, stop);
   const double dlr_b = lr_step(mb2, sbottom);

   if (dll_t == 0 && dll_b == 0 && dlr_t == 0 && dlr_b == 0) {
      return f(m);
   }

   const auto shifted = [&](int k) -> decltype(f(m)) {
      auto t = stop;
      auto b = sbottom;
      auto p = m;
      if (dll_t != 0 || dlr_t != 0) {
         t.ll += k * dll_t;
         t.lr += k * dlr_t;
         t.diagonalize(p.mst12, p.mst22, p.sxt, p.cxt);
      }
      if (dll_b != 0 || dlr_b != 0) {
         b.ll += k * dll_b;
         b.lr += k * dlr_b;
         b.diagonalize(p.msb12, p.msb22, p.sxb, p.cxb);
      }
      return f(p);
   };

   const auto even = [&](int k) -> decltype(f(m)) {
      return shifted(k) + shifted(-k);
   };

   return (15 * even(1) - 6 * even(2) + even(3)) / 20;
}

} // anonymous namespace

Eigen::Matrix<double, 2, 1> tadpole_higgs_2loop_at_as_mssm(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2,
   double mu, double tanb, double vev2, double gs)
{
   return evaluate_near_degenerate_sfermions(
      mst12, mst22, sxt, cxt,
      [&](double m12, double m22, double sx, double cx) {
         // the Fortran routine divides by sin(2 theta)
         constexpr double eps = 1e-10;
         if (std::abs(sx) < eps) {
            sx = std::copysign(eps, sx);
         } else if (std::abs(cx) < eps) {
            cx = std::copysign(eps, cx);
         }
         return tadpole_higgs_2loop_at_as_mssm_general(
            mt2, mg, m12, m22, sx, cx, scale2, mu, tanb, vev2, gs);
      });
}

Eigen::Matrix<double, 2, 1> tadpole_higgs_2loop_at_at_mssm(
   double mt2, double mb2, double mA2, double mst12,
   double mst22, double msb12, double msb22,
   double sxt, double cxt, double sxb, double cxb,
   double scale2, double mu, double tanb, double vev2)
{
   return evaluate_near_squark_poles(
      mt2, mb2, {mst12, mst22, msb12, msb22, sxt, cxt, sxb, cxb},
      [&](Squark_mixing m) {
         Eigen::Matrix<double, 2, 1> result;

         {
            LOCK_MUTEX();

            ddstadfs_(&mt2, &mb2, &mA2, &m.mst12, &m.mst22, &m.msb12, &m.msb22,
                      &m.sxt, &m.cxt, &m.sxb, &m.cxb, &scale2, &mu, &tanb,
                      &vev2, &result(0), &result(1));
         }

         // workaround for intel or Eigen bug causing unexpected behaviour
         // of result.allFinite()
         if (!std::isfinite(result(0)) || !std::isfinite(result(1))) {
            result.setZero();
         }

         return Eigen::Matrix<double, 2, 1>(-result);
      });
}

Eigen::Matrix<double, 2, 1> tadpole_higgs_2loop_ab_as_mssm(
   double mb2, double mg, double msb12, double msb22,
   double sxb, double cxb, double scale2,
   double mu, double cotb, double vev2, double gs)
{
   Eigen::Matrix<double, 2, 1> result(tadpole_higgs_2loop_at_as_mssm(
      mb2, mg, msb12, msb22, sxb, cxb, scale2,
      mu, cotb, vev2, gs));

   std::swap(result(0), result(1));

   return result;
}

Eigen::Matrix<double, 2, 1> tadpole_higgs_2loop_atau_atau_mssm(
   double mtau2, double mA2, double msv2, double mstau12,
   double mstau22, double sintau, double costau, double scale2,
   double mu, double tanb, double vev2)
{
   return evaluate_near_degenerate_sfermions(
      mstau12, mstau22, sintau, costau,
      [&](double m12, double m22, double sx, double cx) {
         Eigen::Matrix<double, 2, 1> result;

         tausqtadfs_(&mtau2, &mA2, &msv2, &m12, &m22, &sx, &cx, &scale2, &mu,
                     &tanb, &vev2, &result(0), &result(1));

         // workaround for intel or Eigen bug causing unexpected behaviour
         // of result.allFinite()
         if (!std::isfinite(result(0)) || !std::isfinite(result(1))) {
            result.setZero();
         }

         return Eigen::Matrix<double, 2, 1>(-result);
      });
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_at_as_mssm_with_tadpoles(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs, int scheme)
{
   return evaluate_near_degenerate_sfermions(
      mst12, mst22, sxt, cxt,
      [&](double m12, double m22, double sx, double cx) {
         return self_energy_higgs_2loop_at_as_mssm_with_tadpoles_general(
            mt2, mg, m12, m22, sx, cx, scale2, mu, tanb, vev2, gs, scheme);
      });
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_at_at_mssm_with_tadpoles(
   double mt2, double mb2, double mA2, double mst12,
   double mst22, double msb12, double msb22,
   double sxt, double cxt, double sxb, double cxb,
   double scale2, double mu, double tanb, double vev2)
{
   return evaluate_near_squark_poles(
      mt2, mb2, {mst12, mst22, msb12, msb22, sxt, cxt, sxb, cxb},
      [&](Squark_mixing m) {
         Eigen::Matrix<double, 2, 2> result;

         {
            LOCK_MUTEX();

            ddshiggsfs_(&mt2, &mb2, &mA2, &m.mst12, &m.mst22, &m.msb12,
                        &m.msb22, &m.sxt, &m.cxt, &m.sxb, &m.cxb, &scale2, &mu,
                        &tanb, &vev2, &result(0, 0), &result(0, 1),
                        &result(1, 1));
         }

         result(1, 0) = result(0, 1);

         return Eigen::Matrix<double, 2, 2>(-result);
      });
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_ab_as_mssm_with_tadpoles(
   double mb2, double mg, double msb12, double msb22,
   double sxb, double cxb, double scale2, double mu,
   double cotb, double vev2, double gs, int scheme)
{
   Eigen::Matrix<double, 2, 2> result(self_energy_higgs_2loop_at_as_mssm_with_tadpoles(
      mb2, mg, msb12, msb22, sxb, cxb, scale2, mu,
      cotb, vev2, gs, scheme));

   std::swap(result(0,0), result(1,1));

   return result;
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_atau_atau_mssm_with_tadpoles(
   double mtau2, double mA2, double msv2, double mstau12,
   double mstau22, double sintau, double costau, double scale2,
   double mu, double tanb, double vev2, int scheme)
{
   return evaluate_near_degenerate_sfermions(
      mstau12, mstau22, sintau, costau,
      [&](double m12, double m22, double sx, double cx) {
         Eigen::Matrix<double, 2, 2> result;

         tausqhiggsfs_(&mtau2, &mA2, &msv2, &m12, &m22, &sx, &cx, &scale2, &mu,
                       &tanb, &vev2, &scheme, &result(0, 0), &result(1, 1),
                       &result(0, 1));

         result(1, 0) = result(0, 1);

         return Eigen::Matrix<double, 2, 2>(-result);
      });
}

double self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs)
{
   return evaluate_near_degenerate_sfermions(
      mst12, mst22, sxt, cxt,
      [&](double m12, double m22, double sx, double cx) {
         return self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles_general(
            mt2, mg, m12, m22, sx, cx, scale2, mu, tanb, vev2, gs);
      });
}

double self_energy_pseudoscalar_2loop_at_at_mssm_with_tadpoles(
   double mt2, double mb2, double mA2, double mst12,
   double mst22, double msb12, double msb22,
   double sxt, double cxt, double sxb, double cxb,
   double scale2, double mu, double tanb, double vev2)
{
   return evaluate_near_squark_poles(
      mt2, mb2, {mst12, mst22, msb12, msb22, sxt, cxt, sxb, cxb},
      [&](Squark_mixing m) {
         double result = 0;

         {
            LOCK_MUTEX();

            ddsoddfs_(&mt2, &mb2, &mA2, &m.mst12, &m.mst22, &m.msb12, &m.msb22,
                      &m.sxt, &m.cxt, &m.sxb, &m.cxb, &scale2, &mu, &tanb,
                      &vev2, &result);
         }

         return -result;
      });
}

double self_energy_pseudoscalar_2loop_ab_as_mssm_with_tadpoles(
   double mb2, double mg, double msb12, double msb22,
   double sxb, double cxb, double scale2, double mu,
   double cotb, double vev2, double gs)
{
   return self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
      mb2, mg, msb12, msb22, sxb, cxb, scale2, mu,
      cotb, vev2, gs);
}

double self_energy_pseudoscalar_2loop_atau_atau_mssm_with_tadpoles(
   double mtau2, double mA2, double msv2, double mstau12,
   double mstau22, double sintau, double costau, double scale2,
   double mu, double tanb, double vev2)
{
   return evaluate_near_degenerate_sfermions(
      mstau12, mstau22, sintau, costau,
      [&](double m12, double m22, double sx, double cx) {
         double result = 0;

         tausqoddfs_(&mtau2, &mA2, &msv2, &m12, &m22, &sx, &cx, &scale2, &mu,
                     &tanb, &vev2, &result);

         return -result;
      });
}

// self-energies without tadpoles

Eigen::Matrix<double, 2, 2> rotate_scalar(
   double self_energy, double tanb)
{
   const double tanb2 = sqr(tanb);
   const double sinb = tanb / sqrtabs(1. + tanb2);
   const double cosb = 1. / sqrtabs(1. + tanb2);

   Eigen::Matrix<double, 2, 2> result;

   result(0,0) = self_energy * sqr(sinb);
   result(0,1) = - self_energy * sinb * cosb;
   result(1,0) = result(0,1);
   result(1,1) = self_energy * sqr(cosb);

   return result;
}

Eigen::Matrix<double, 2, 2> subtract_mssm_tadpoles_scalar(
   double self_energy, const Eigen::Matrix<double, 2, 1>& tadpoles,
   double tanb)
{
   return rotate_scalar(self_energy, tanb) + Eigen::Matrix<double, 2, 2>(tadpoles.asDiagonal());
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_at_as_mssm(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs, int scheme)
{
   const Eigen::Matrix<double, 2, 2> result =
      self_energy_higgs_2loop_at_as_mssm_with_tadpoles(
         mt2, mg, mst12, mst22, sxt, cxt, scale2, mu,
         tanb, vev2, gs, scheme);

   const double dMA = self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
      mt2, mg, mst12, mst22, sxt, cxt, scale2, mu,
      tanb, vev2, gs);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_at_as_mssm(
         mt2, mg, mst12, mst22, sxt, cxt, scale2, mu, tanb, vev2, gs);

   const Eigen::Matrix<double, 2, 2> tM =
      subtract_mssm_tadpoles_scalar(dMA, tadpoles, tanb);

   return result + tM;
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_at_at_mssm(
   double mt2, double mb2, double mA2, double mst12,
   double mst22, double msb12, double msb22,
   double sxt, double cxt, double sxb, double cxb,
   double scale2, double mu, double tanb, double vev2)
{
   const Eigen::Matrix<double, 2, 2> result =
      self_energy_higgs_2loop_at_at_mssm_with_tadpoles(
         mt2, mb2, mA2, mst12, mst22, msb12, msb22,
         sxt, cxt, sxb, cxb, scale2, mu, tanb, vev2);

   const double dMA = self_energy_pseudoscalar_2loop_at_at_mssm_with_tadpoles(
      mt2, mb2, mA2, mst12, mst22, msb12, msb22,
      sxt, cxt, sxb, cxb, scale2, mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_at_at_mssm(
         mt2, mb2, mA2, mst12, mst22, msb12, msb22,
         sxt, cxt, sxb, cxb, scale2, mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 2> tM =
      subtract_mssm_tadpoles_scalar(dMA, tadpoles, tanb);

   return result + tM;
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_ab_as_mssm(
   double mb2, double mg, double msb12, double msb22,
   double sxb, double cxb, double scale2, double mu,
   double cotb, double vev2, double gs, int scheme)
{
   const Eigen::Matrix<double, 2, 2> result =
      self_energy_higgs_2loop_ab_as_mssm_with_tadpoles(
         mb2, mg, msb12, msb22, sxb, cxb, scale2, mu,
         cotb, vev2, gs, scheme);

   const double dMA = self_energy_pseudoscalar_2loop_ab_as_mssm_with_tadpoles(
      mb2, mg, msb12, msb22, sxb, cxb, scale2, mu, cotb, vev2, gs);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_ab_as_mssm(
         mb2, mg, msb12, msb22, sxb, cxb, scale2, mu, cotb, vev2, gs);

   const Eigen::Matrix<double, 2, 2> tM =
      subtract_mssm_tadpoles_scalar(dMA, tadpoles, 1./cotb);

   return result + tM;
}

Eigen::Matrix<double, 2, 2> self_energy_higgs_2loop_atau_atau_mssm(
   double mtau2, double mA2, double msv2, double mstau12,
   double mstau22, double sintau, double costau, double scale2,
   double mu, double tanb, double vev2, int scheme)
{
   const Eigen::Matrix<double, 2, 2> result =
      self_energy_higgs_2loop_atau_atau_mssm_with_tadpoles(
         mtau2, mA2, msv2, mstau12, mstau22, sintau, costau, scale2,
         mu, tanb, vev2, scheme);

   const double dMA = self_energy_pseudoscalar_2loop_atau_atau_mssm_with_tadpoles(
      mtau2, mA2, msv2, mstau12, mstau22, sintau, costau, scale2,
      mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_atau_atau_mssm(
         mtau2, mA2, msv2, mstau12, mstau22, sintau, costau, scale2,
         mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 2> tM =
      subtract_mssm_tadpoles_scalar(dMA, tadpoles, tanb);

   return result + tM;
}

Eigen::Matrix<double, 2, 2> rotate_pseudoscalar(
   double self_energy, double tanb)
{
   const double tanb2 = sqr(tanb);
   const double sinb = tanb / sqrtabs(1. + tanb2);
   const double cosb = 1. / sqrtabs(1. + tanb2);

   Eigen::Matrix<double, 2, 2> result;

   // see hep-ph/0105096 Eq. (9)
   result(0,0) = self_energy * sqr(sinb);
   result(0,1) = self_energy * sinb * cosb;
   result(1,0) = result(0,1);
   result(1,1) = self_energy * sqr(cosb);

   return result;
}

Eigen::Matrix<double, 2, 2> subtract_mssm_tadpoles_pseudoscalar(
   double self_energy, const Eigen::Matrix<double, 2, 1>& tadpoles,
   double tanb)
{
   return rotate_pseudoscalar(self_energy, tanb) + Eigen::Matrix<double, 2, 2>(tadpoles.asDiagonal());
}

Eigen::Matrix<double, 2, 2> self_energy_pseudoscalar_2loop_at_as_mssm(
   double mt2, double mg, double mst12, double mst22,
   double sxt, double cxt, double scale2, double mu,
   double tanb, double vev2, double gs)
{
   const double se = self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
      mt2, mg, mst12, mst22, sxt, cxt, scale2, mu, tanb, vev2, gs);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_at_as_mssm(
         mt2, mg, mst12, mst22, sxt, cxt, scale2, mu, tanb, vev2, gs);

   return subtract_mssm_tadpoles_pseudoscalar(se, tadpoles, tanb);
}

Eigen::Matrix<double, 2, 2> self_energy_pseudoscalar_2loop_at_at_mssm(
   double mt2, double mb2, double mA2, double mst12,
   double mst22, double msb12, double msb22,
   double sxt, double cxt, double sxb, double cxb,
   double scale2, double mu, double tanb, double vev2)
{
   const double se = self_energy_pseudoscalar_2loop_at_at_mssm_with_tadpoles(
      mt2, mb2, mA2, mst12, mst22, msb12, msb22,
      sxt, cxt, sxb, cxb, scale2, mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_at_at_mssm(
         mt2, mb2, mA2, mst12, mst22, msb12, msb22,
         sxt, cxt, sxb, cxb, scale2, mu, tanb, vev2);

   return subtract_mssm_tadpoles_pseudoscalar(se, tadpoles, tanb);
}

Eigen::Matrix<double, 2, 2> self_energy_pseudoscalar_2loop_ab_as_mssm(
   double mb2, double mg, double msb12, double msb22,
   double sxb, double cxb, double scale2, double mu,
   double cotb, double vev2, double gs)
{
   const double se = self_energy_pseudoscalar_2loop_ab_as_mssm_with_tadpoles(
      mb2, mg, msb12, msb22, sxb, cxb, scale2, mu, cotb, vev2, gs);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_ab_as_mssm(
         mb2, mg, msb12, msb22, sxb, cxb, scale2, mu, cotb, vev2, gs);

   return subtract_mssm_tadpoles_pseudoscalar(se, tadpoles, 1./cotb);
}

Eigen::Matrix<double, 2, 2> self_energy_pseudoscalar_2loop_atau_atau_mssm(
   double mtau2, double mA2, double msv2, double mstau12,
   double mstau22, double sintau, double costau, double scale2,
   double mu, double tanb, double vev2)
{
   const double se = self_energy_pseudoscalar_2loop_atau_atau_mssm_with_tadpoles(
      mtau2, mA2, msv2, mstau12, mstau22, sintau, costau, scale2,
      mu, tanb, vev2);

   const Eigen::Matrix<double, 2, 1> tadpoles =
      tadpole_higgs_2loop_atau_atau_mssm(
         mtau2, mA2, msv2, mstau12, mstau22, sintau, costau, scale2,
         mu, tanb, vev2);

   return subtract_mssm_tadpoles_pseudoscalar(se, tadpoles, tanb);
}

} // namespace mssm_twoloophiggs
} // namespace flexiblesusy
