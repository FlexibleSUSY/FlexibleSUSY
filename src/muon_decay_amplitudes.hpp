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

/**
 * @file muon_decay_amplitudes.hpp
 *
 * @brief BSM vertex, box and external-leg corrections to muon decay,
 * \f$\delta_{\text{VB}}^{\text{BSM}}\f$, from the amplitudes of
 * \f$\mu\,\nu_j \to \nu_k\, e\f$ at zero external momenta, summed over
 * the neutrinos the muon can decay into.
 *
 * The amplitudes are the coefficients of the operator
 * \f$(\bar\nu_k \gamma^\mu P_L \mu)(\bar e \gamma_\mu P_L \nu_j)\f$.  With
 * the tree-level amplitude \f$T_{jk}\f$ and the 1-loop one \f$L_{jk}\f$,
 * \f[
 *    \delta_{\text{VB}}^{\text{BSM}} =
 *    \frac{\operatorname{Re} \sum_{jk} T_{jk}^* L_{jk}}{\sum_{jk} |T_{jk}|^2} ,
 * \f]
 * the relative change of the decay rate, summed over the unobserved
 * neutrinos, divided by 2.  The sum makes the result independent of the
 * basis of the (nearly) massless neutrinos, so their wave-function
 * corrections enter as the matrix \f$\Sigma_L\f$ of their self-energies:
 * the external-leg factor \f$\frac{1}{2}\delta Z_L\f$ with
 * \f$\delta Z_L = -\Sigma_L\f$ at \f$p^2 = 0\f$.
 */

#ifndef MUON_DECAY_AMPLITUDES_H
#define MUON_DECAY_AMPLITUDES_H

#include "error.hpp"

#include <Eigen/Core>

#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace flexiblesusy
{
namespace muon_decay
{

/**
 * Calculates \f$\delta_{\text{VB}}^{\text{BSM}}\f$ from the amplitudes
 * of \f$\mu\,\nu_j \to \nu_k\, e\f$, with j, k the indices of the
 * neutrinos the muon can decay into.
 *
 * @param tree tree-level amplitudes \f$T_{jk}\f$
 * @param loop 1-loop vertex, box and off-diagonal charged-lepton leg
 *        amplitudes \f$L_{jk}\f$, without the wave-function corrections
 *        of the external fields
 * @param sigma_mu \f$\Sigma_L\f$ of the muon at \f$p^2 = 0\f$
 * @param sigma_e \f$\Sigma_L\f$ of the electron at \f$p^2 = 0\f$
 * @param sigma_nu \f$\Sigma_L\f$ of the neutrinos at \f$p^2 = 0\f$:
 *        element (a, b) is the self-energy from neutrino a to neutrino b
 *
 * @return \f$\delta_{\text{VB}}^{\text{BSM}}\f$
 */
inline double delta_vb(const Eigen::MatrixXcd& tree,
                       const Eigen::MatrixXcd& loop,
                       std::complex<double> sigma_mu,
                       std::complex<double> sigma_e,
                       const Eigen::MatrixXcd& sigma_nu)
{
   const double norm = tree.squaredNorm();

   if (norm == 0.) {
      throw SetupError(
         "muon_decay::delta_vb: the tree-level muon decay amplitude is zero");
   }

   // 1/2 delta Z_L = -1/2 Sigma_L on each external leg: the muon and the
   // electron are diagonal (their off-diagonal legs are in loop), the
   // incoming neutrino j goes over into b, Sigma(j, b) T(b, k), the
   // outgoing neutrino k comes from b, T(j, b) Sigma(b, k)
   const Eigen::MatrixXcd legs =
      -0.5 * ((sigma_mu + sigma_e) * tree + sigma_nu * tree + tree * sigma_nu);

   return tree.conjugate().cwiseProduct(loop + legs).sum().real() / norm;
}

/**
 * \f$\delta_{\text{VB}}^{\text{BSM}}\f$ split into the boxes and the
 * rest (vertices and external legs).  The boxes are normalized to the
 * tree-level amplitude of the model, whose W propagator contains the
 * DR-bar (MS-bar) W mass.  The caller can renormalize them to another
 * normalization of the tree level, as the analytic calculation of
 * hep-ph/9606211 does (\f$\hat{s}^2 \hat{c}^2 M_Z^2/(2\pi\hat\alpha)\f$
 * with the pole mass \f$M_Z\f$); the vertices and the legs are ratios to
 * the same tree-level amplitude and need no such factor.
 */
struct Delta_vb {
   double box{};   ///< boxes
   double other{}; ///< vertices and external legs
   double total() const { return box + other; }
};

/**
 * Calculates \f$\operatorname{Re} \sum_{jk} T_{jk}^* X_{jk} / \sum_{jk}
 * |T_{jk}|^2\f$, the contribution of the amplitudes \f$X_{jk}\f$ (e.g.
 * the boxes) without external legs to \f$\delta_{\text{VB}}^{\text{BSM}}\f$.
 *
 * @param tree tree-level amplitudes \f$T_{jk}\f$
 * @param x 1-loop amplitudes \f$X_{jk}\f$
 *
 * @return contribution to \f$\delta_{\text{VB}}^{\text{BSM}}\f$
 */
inline double interference(const Eigen::MatrixXcd& tree,
                           const Eigen::MatrixXcd& x)
{
   const double norm = tree.squaredNorm();

   if (norm == 0.) {
      throw SetupError(
         "muon_decay::interference: the tree-level muon decay amplitude is "
         "zero");
   }

   return tree.conjugate().cwiseProduct(x).sum().real() / norm;
}

/**
 * Calculates \f$\delta_{\text{VB}}^{\text{BSM}}\f$ from functions that
 * return the amplitudes of \f$\ell_i\,\nu_j \to \nu_k\,\ell_l\f$ (the
 * coefficient of the vector operator, see delta_vb()) for the indices
 * {i, j, k, l} of the charged leptons and neutrinos, and the self-energies
 * \f$\Sigma_L\f$ from field a to field b for the indices {a, b}.  The
 * electron and the muon are the charged leptons 0 and 1, the neutrinos
 * the ones lighter than the muon.
 *
 * The vertex amplitude contains the vertex correction and the
 * off-diagonal legs at the muon - neutrino k vertex.  The ones at the
 * electron - neutrino j vertex are the complex conjugate of the vertex
 * amplitude of the reversed process \f$e\,\nu_k \to \nu_j\,\mu\f$ (the
 * loop functions are real at zero momenta).
 *
 * Only the elements the result depends on are calculated: \f$L_{jk}\f$
 * where \f$T_{jk} \neq 0\f$, and \f$\Sigma_L\f$ of the neutrinos between
 * the rows or between the columns of \f$T\f$ that aren't zero.  Without
 * neutrino mixing this leaves one \f$L_{jk}\f$ of \f$n^2\f$.  Elements
 * \f$|T_{jk}| \le 10^{-12} \max |T|\f$ count as zero, which changes the
 * result by less than \f$10^{-12} \max |L/T|\f$ per element.
 *
 * @param m_lepton charged lepton masses
 * @param m_neutrino neutrino masses
 * @param tree tree-level amplitude, (const std::array<int,4>&) -> complex
 * @param boxes box amplitude
 * @param vertex vertex amplitude
 * @param sigma_lepton \f$\Sigma_L\f$ of the charged leptons,
 *        (const std::array<int,2>&) -> complex
 * @param sigma_neutrino \f$\Sigma_L\f$ of the neutrinos
 *
 * @return \f$\delta_{\text{VB}}^{\text{BSM}}\f$, boxes and the rest
 */
template <class Masses1, class Masses2, class Tree, class Boxes, class Vertex,
          class SigmaLepton, class SigmaNeutrino>
Delta_vb delta_vb(const Masses1& m_lepton, const Masses2& m_neutrino, Tree tree,
                  Boxes boxes, Vertex vertex, SigmaLepton sigma_lepton,
                  SigmaNeutrino sigma_neutrino)
{
   constexpr int e = 0;
   constexpr int mu = 1;

   if (m_lepton.size() < 2) {
      throw SetupError("muon_decay::delta_vb: less than 2 charged leptons");
   }

   std::vector<int> nu;
   for (int i = 0; i < static_cast<int>(m_neutrino.size()); i++) {
      if (m_neutrino[i] < m_lepton[mu]) {
         nu.push_back(i);
      }
   }

   const int n = static_cast<int>(nu.size());

   if (n == 0) {
      throw SetupError(
         "muon_decay::delta_vb: no neutrino lighter than the muon");
   }

   Eigen::MatrixXcd t(n, n);

   for (int j = 0; j < n; j++) {
      for (int k = 0; k < n; k++) {
         t(j, k) = tree(std::array<int, 4>{mu, nu[j], nu[k], e});
      }
   }

   // the result depends on L(j, k) only where T(j, k) != 0, and on
   // Sigma(a, b) only for a, b both in the non-zero rows of T, (Sigma T),
   // or both in its non-zero columns, (T Sigma)
   constexpr double zero_threshold = 1e-12;
   const double t_min = zero_threshold * t.cwiseAbs().maxCoeff();
   const auto is_nonzero = [&](int j, int k) {
      return std::abs(t(j, k)) > t_min;
   };
   std::vector<bool> row(n, false), col(n, false);

   Eigen::MatrixXcd b = Eigen::MatrixXcd::Zero(n, n);
   Eigen::MatrixXcd l = Eigen::MatrixXcd::Zero(n, n);
   Eigen::MatrixXcd s = Eigen::MatrixXcd::Zero(n, n);

   for (int j = 0; j < n; j++) {
      for (int k = 0; k < n; k++) {
         if (is_nonzero(j, k)) {
            const std::array<int, 4> idx{mu, nu[j], nu[k], e};
            const std::array<int, 4> reversed{e, nu[k], nu[j], mu};
            b(j, k) = boxes(idx);
            l(j, k) = vertex(idx) + std::conj(vertex(reversed));
            row[j] = true;
            col[k] = true;
         }
      }
   }

   for (int a = 0; a < n; a++) {
      for (int b = 0; b < n; b++) {
         if ((row[a] && row[b]) || (col[a] && col[b])) {
            s(a, b) = sigma_neutrino(std::array<int, 2>{nu[a], nu[b]});
         }
      }
   }

   return {interference(t, b),
           delta_vb(t, l, sigma_lepton(std::array<int, 2>{mu, mu}),
                    sigma_lepton(std::array<int, 2>{e, e}), s)};
}

} // namespace muon_decay
} // namespace flexiblesusy

#endif
