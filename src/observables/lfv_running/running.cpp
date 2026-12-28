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

#include "observables/lfv_running/running.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include "error.hpp"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace flexiblesusy::lfv_running
{

namespace detail
{

void throw_invalid_flavours(int f)
{
   throw SetupError("lfv_running: invalid number of quark flavours " +
                    std::to_string(f));
}

void throw_invalid_sector() { throw SetupError("lfv_running: invalid sector"); }

} // namespace detail

double Parameters::mass(Mass m) const
{
   switch (m) {
   case Mass::u:
      return m_u;
   case Mass::d:
      return m_d;
   case Mass::s:
      return m_s;
   case Mass::c:
      return m_c;
   case Mass::b:
      return m_b;
   case Mass::e:
      return m_e;
   case Mass::mu:
      return m_mu;
   case Mass::tau:
      return m_tau;
   }
   return 0.;
}

namespace
{

using detail::Entry;
using detail::Sector_data;

int find(std::span<const std::string_view> names, std::string_view name)
{
   for (std::size_t i = 0; i < names.size(); ++i) {
      if (names[i] == name) {
         return static_cast<int>(i);
      }
   }
   return -1;
}

Coefficients multiply(std::span<const Entry> m, const Coefficients& c)
{
   Coefficients res = Coefficients::Zero(n_operators);
   for (const auto& e : m) {
      res(e.i) += e.value * c(e.j);
   }
   return res;
}

/// indices of the operators that exist for f quark flavours
std::vector<int> permissible(const Sector_data& data, int f)
{
   if (f < data.min_flavours || f > 5) {
      detail::throw_invalid_flavours(f);
   }
   std::span<const int> perm;
   if (f == 3) {
      perm = data.permissible_3;
   } else if (f == 4) {
      perm = data.permissible_4;
   }
   if (f == 5) {
      std::vector<int> all(n_operators);
      for (int i = 0; i < n_operators; ++i) {
         all[i] = i;
      }
      return all;
   }
   return {perm.begin(), perm.end()};
}

/// normalization of the coefficients in wilson's anomalous dimensions
/// (rge.scale_C): the dipoles are multiplied by g_s^2/(e m)
double scale_factor(const Sector_data& data, int op, const Parameters& p)
{
   for (std::size_t k = 0; k < data.dipoles.size(); ++k) {
      if (data.dipoles[k] == op) {
         const double g2 = 4 * std::numbers::pi * p.alpha_s;
         const double e = std::sqrt(4 * std::numbers::pi * p.alpha_e);
         return g2 / (e * p.mass(data.dipole_masses[k]));
      }
   }
   return 1.;
}

/// sub-matrix of the rows and columns idx
Matrix restrict(const Matrix& m, const std::vector<int>& idx)
{
   const auto n = static_cast<Eigen::Index>(idx.size());
   Matrix res(n, n);
   for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = 0; j < n; ++j) {
         res(i, j) = m(idx[i], idx[j]);
      }
   }
   return res;
}

} // anonymous namespace

int index_jms(Sector sector, std::string_view name)
{
   return find(detail::get_sector_data(sector).jms_names, name);
}

int index_flavio(Sector sector, std::string_view name)
{
   return find(detail::get_sector_data(sector).flavio_names, name);
}

Coefficients flavio_to_jms(Sector sector, const Coefficients& c)
{
   return multiply(detail::get_sector_data(sector).flavio_to_jms, c);
}

Coefficients jms_to_flavio(Sector sector, const Coefficients& c)
{
   return multiply(detail::get_sector_data(sector).jms_to_flavio, c);
}

double alpha_s_clock_log(int f, const Parameters& p_in, const Parameters& p_out)
{
   const double b0 = 11. - 2. * f / 3.;
   return 2 * std::numbers::pi / b0 * (1 / p_out.alpha_s - 1 / p_in.alpha_s);
}

Coefficients run_segment(Sector sector, const Coefficients& c, int f,
                         const Parameters& p_in, const Parameters& p_out,
                         double qed_factor)
{
   using Cmatrix = Eigen::MatrixXcd;
   using Cvector = Eigen::VectorXcd;

   const auto& data = detail::get_sector_data(sector);
   const auto perm = permissible(data, f);
   const auto n = static_cast<Eigen::Index>(perm.size());

   Cvector c_scaled(n);
   for (Eigen::Index i = 0; i < n; ++i) {
      c_scaled(i) = c(perm[i]) * scale_factor(data, perm[i], p_in);
   }

   Coefficients result = Coefficients::Zero(n_operators);

   if (c_scaled.isZero(0.)) {
      return result;
   }

   // QCD: U_s = V diag(eta^a) V^-1 with the eigen-decomposition of gamma_s^T
   Matrix gamma_s(n_operators, n_operators);
   data.fill_qcd(f, p_in, gamma_s);
   const Matrix gs = restrict(gamma_s, perm);

   const Eigen::EigenSolver<Matrix> es(gs.transpose());
   const Cmatrix v = es.eigenvectors();
   const Cmatrix v_inv = v.inverse();
   const double b0 = 11. - 2. * f / 3.;
   const Cvector a = es.eigenvalues() / (2 * b0);
   const double eta = p_in.alpha_s / p_out.alpha_s;

   Cvector eta_a(n);
   for (Eigen::Index i = 0; i < n; ++i) {
      eta_a(i) = std::pow(std::complex<double>(eta), a(i));
   }
   const Cmatrix us = v * eta_a.asDiagonal() * v_inv;

   // QED to first order in alpha_e (rge.getUe)
   Matrix gamma_e = Matrix::Zero(n_operators, n_operators);
   for (const auto& e : data.qed) {
      gamma_e(e.i, e.j) = e.value;
   }
   const Matrix ge = restrict(gamma_e, perm);

   Cmatrix k = v_inv * ge.transpose() * v;
   for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = 0; j < n; ++j) {
         const auto d = a(i) - a(j) - 1.;
         if (std::abs(d) > 1e-10) {
            k(i, j) *=
               (std::pow(std::complex<double>(eta), a(j) + 1.) - eta_a(i)) / d;
         } else {
            k(i, j) *= eta_a(i) * std::log(1. / eta);
         }
      }
   }
   const Cmatrix ue =
      -qed_factor * p_in.alpha_e / (2 * b0 * p_in.alpha_s) * v * k * v_inv;

   const Cvector c_out = (us + ue) * c_scaled;

   for (Eigen::Index i = 0; i < n; ++i) {
      result(perm[i]) = c_out(i) / scale_factor(data, perm[i], p_out);
   }

   return result;
}

Coefficients run(Sector sector, const Coefficients& c, double scale_in,
                 double scale_out, int f_out,
                 const Parameter_function& parameters,
                 const Thresholds& thresholds, QED_log qed_log)
{
   const auto& data = detail::get_sector_data(sector);

   if (scale_out > scale_in) {
      throw SetupError("lfv_running: the coefficients can only be run down");
   }

   int f = 3;
   if (scale_in > thresholds.m_b) {
      f = 5;
   } else if (scale_in > thresholds.m_c) {
      f = 4;
   }

   if (f_out < data.min_flavours || f_out > f) {
      detail::throw_invalid_flavours(f_out);
   }

   Coefficients result = c;
   double scale = scale_in;

   while (true) {
      const double boundary = f == 5 ? thresholds.m_b : thresholds.m_c;
      const double target = f == f_out ? scale_out : boundary;
      if (target != scale) {
         const auto p_in = parameters(scale, f);
         const auto p_out = parameters(target, f);
         double qed_factor = 1.;
         if (qed_log == QED_log::exact) {
            qed_factor =
               std::log(target / scale) / alpha_s_clock_log(f, p_in, p_out);
         }
         result = run_segment(sector, result, f, p_in, p_out, qed_factor);
      }
      if (f == f_out) {
         break;
      }
      // integrate out a quark: drop the operators that don't exist below
      const auto perm = permissible(data, f - 1);
      Coefficients matched = Coefficients::Zero(n_operators);
      for (const int i : perm) {
         matched(i) = result(i);
      }
      result = matched;
      scale = boundary;
      --f;
   }

   return result;
}

namespace
{

/// whether the operator contains only leptons and photons (no quarks)
bool is_leptonic(std::string_view name)
{
   return name.starts_with("egamma") || name.starts_with("Vee") ||
          name.starts_with("See");
}

} // anonymous namespace

Coefficients run_qed_leptonic(Sector sector, const Coefficients& c,
                              double scale_in, double scale_out,
                              const Parameters& p)
{
   const auto& data = detail::get_sector_data(sector);
   const double log_ratio = std::log(scale_out / scale_in);
   const double e = std::sqrt(4 * std::numbers::pi * p.alpha_e);

   // leptonic operators of the theory with the fewest quarks (no tau
   // operators below the c threshold)
   std::vector<bool> leptonic(n_operators, false);
   for (const int i : permissible(data, data.min_flavours)) {
      leptonic[i] = is_leptonic(data.jms_names[i]);
   }

   // dC_j/dlnmu = sum_i gamma[i][j] C_i
   Matrix gamma = Matrix::Zero(n_operators, n_operators);
   for (const auto& entry : data.qed) {
      gamma(entry.i, entry.j) =
         p.alpha_e / (4 * std::numbers::pi) * entry.value;
   }

   // mixing into the dipoles from the QCD ADM (normalized dipoles
   // C g_s^2/(e m)): (alpha_s/(4 pi)) (e m/g_s^2) gamma_s = e m gamma_s/(16
   // pi^2)
   Matrix gamma_s(n_operators, n_operators);
   data.fill_qcd(data.min_flavours, p, gamma_s);
   for (std::size_t k = 0; k < data.dipoles.size(); ++k) {
      const int j = data.dipoles[k];
      const double m = p.mass(data.dipole_masses[k]);
      for (int i = 0; i < n_operators; ++i) {
         if (i != j && leptonic[i]) {
            gamma(i, j) += e * m * gamma_s(i, j) /
                           (16 * std::numbers::pi * std::numbers::pi);
         }
      }
   }

   Coefficients result = Coefficients::Zero(n_operators);
   for (int j = 0; j < n_operators; ++j) {
      if (!leptonic[j]) {
         continue;
      }
      std::complex<double> sum = c(j);
      for (int i = 0; i < n_operators; ++i) {
         if (leptonic[i]) {
            sum += log_ratio * gamma(i, j) * c(i);
         }
      }
      result(j) = sum;
   }

   return result;
}

} // namespace flexiblesusy::lfv_running
