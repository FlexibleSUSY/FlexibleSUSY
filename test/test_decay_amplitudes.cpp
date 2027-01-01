#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_decay_amplitudes

#include <boost/test/unit_test.hpp>

#include "decays/decay_amplitudes.hpp"

#include <cmath>
#include <complex>

using namespace flexiblesusy;

namespace {

double square_FFS(double m_decay, double m_fermion, double m_scalar,
                  std::complex<double> left, std::complex<double> right)
{
   return Decay_amplitude_FFS{m_decay, m_fermion, m_scalar, left, right}.square();
}

} // anonymous namespace

// The spin-averaged |M|^2 of F(M) -> F(m) S(ms) with the vertex L P_L + R P_R is
//
//    (M^2 + m^2 - ms^2)/2 (|L|^2 + |R|^2) + 2 M m Re(L R^*)
//
// Same as SquareAmp_FtoFS * helfactor in SARAH 4.15.5, and consistent with
// FermionToFermionScalar in SPheno 4.0.7.

BOOST_AUTO_TEST_CASE(test_FFS_interference_term)
{
   BOOST_CHECK_CLOSE_FRACTION(square_FFS(500., 100., 50., 1., 1.), 357500., 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(square_FFS(500., 100., 50., 0.3, -0.7), 53675., 1e-14);
}

BOOST_AUTO_TEST_CASE(test_FFS_massless_scalar_keeps_interference_term)
{
   BOOST_CHECK_CLOSE_FRACTION(square_FFS(500., 100., 0., 1., 1.), 360000., 1e-14);
}

BOOST_AUTO_TEST_CASE(test_FFS_no_interference_with_relative_phase)
{
   const std::complex<double> i(0., 1.);

   BOOST_CHECK_CLOSE_FRACTION(square_FFS(500., 100., 50., 1., i), 257500., 1e-14);
}

// Decays of a vector boson V(M), averaged over its 3 polarizations.  The
// reference values follow from VectorBosonToTwoScalars,
// VectorBosonToTwoFermionsC, VectorBosonToScalarAndVectorBoson and
// VectorBosonToTwoVectorBosons in SPheno 4.0.7, whose widths are
// sqrt(lambda)/(48 Pi M^3) times the polarization-summed |M|^2.

BOOST_AUTO_TEST_CASE(test_VSS_square)
{
   Decay_amplitude_VSS amp;
   amp.m_decay = 3000.;
   amp.m_scalar_1 = 500.;
   amp.m_scalar_2 = 300.;
   amp.form_factor = 0.4;

   // |g|^2 lambda(M^2, m1^2, m2^2) / (3 M^2)
   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 443885.037037037, 1e-14);
}

BOOST_AUTO_TEST_CASE(test_VFF_square)
{
   Decay_amplitude_VFF amp;
   amp.m_decay = 3000.;
   amp.m_fermion_1 = 173.;
   amp.m_fermion_2 = 4.;
   amp.form_factor_left = 0.3;
   amp.form_factor_right = std::complex<double>(-0.2, 0.1);

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 838431.84702742, 1e-14);

   // no interference with a relative phase of i
   amp.form_factor_right = std::complex<double>(0., 0.3);
   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 1078197.3347495398, 1e-14);

   // massless fermions: 2 M^2 (|L|^2 + |R|^2) / 3
   amp.m_fermion_1 = 0.;
   amp.m_fermion_2 = 0.;
   amp.form_factor_right = -0.2;
   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 780000., 1e-14);
}

BOOST_AUTO_TEST_CASE(test_VVS_square)
{
   Decay_amplitude_VVS amp;
   amp.m_decay = 3000.;
   amp.m_vector = 91.;
   amp.m_scalar = 125.;
   amp.form_factor = 50.;

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 227719.22656039931, 1e-14);

   amp.m_vector = 0.;
   BOOST_CHECK_EQUAL(amp.square(), 0.);
}

BOOST_AUTO_TEST_CASE(test_VVV_square)
{
   Decay_amplitude_VVV amp;
   amp.m_decay = 3000.;
   amp.m_vector_1 = 80.;
   amp.m_vector_2 = 90.;
   amp.form_factor = 0.01;

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 118692738.56017244, 1e-13);

   amp.m_vector_2 = 0.;
   BOOST_CHECK_EQUAL(amp.square(), 0.);
}

// The 1-loop amplitudes of vector decays are squared by an explicit sum
// over the polarizations (or a trace over the fermion spins), which must
// reproduce the analytic tree-level results.
BOOST_AUTO_TEST_CASE(test_VFF_square_by_trace)
{
   Decay_amplitude_VFF amp;
   amp.m_decay = 3000.;
   amp.m_fermion_1 = 173.;
   amp.m_fermion_2 = 4.;
   amp.form_factor_left = 0.3;
   amp.form_factor_right = std::complex<double>(-0.2, 0.1);

   BOOST_CHECK_CLOSE_FRACTION(amp.square_by_trace(), amp.square(), 1e-13);

   amp.form_factor_right = std::complex<double>(0., 0.3);
   BOOST_CHECK_CLOSE_FRACTION(amp.square_by_trace(), amp.square(), 1e-13);

   amp.m_fermion_1 = 0.;
   amp.m_fermion_2 = 0.;
   BOOST_CHECK_CLOSE_FRACTION(amp.square_by_trace(), amp.square(), 1e-13);

   // closed channel
   amp.m_fermion_1 = 2000.;
   amp.m_fermion_2 = 1500.;
   BOOST_CHECK_EQUAL(amp.square_by_trace(), 0.);
}

// ubar(p1) eps.p1 (a P_L + b P_R) v(p2) with massless fermions: the spin
// sum is (|a|^2 + |b|^2) 2 p1.p2 (eps.p1)^2, and the sum over the
// polarizations of the vector at rest gives sum (eps.p1)^2 = |p1|^2 = M^2/4
BOOST_AUTO_TEST_CASE(test_VFF_square_momentum_form_factors)
{
   Decay_amplitude_VFF amp;
   amp.m_decay = 1000.;
   amp.m_fermion_1 = 0.;
   amp.m_fermion_2 = 0.;
   amp.form_factor_p_left = std::complex<double>(1e-3, 2e-3);
   amp.form_factor_p_right = -3e-3;

   const double M = amp.m_decay;
   const double p_sq = 0.25 * M * M; // |p1|^2
   const double p1p2 = 0.5 * M * M;
   const double expected =
      (std::norm(amp.form_factor_p_left) + std::norm(amp.form_factor_p_right)) *
      2. * p1p2 * p_sq / 3.;

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), expected, 1e-13);
}

BOOST_AUTO_TEST_CASE(test_VVS_square_by_helicity_sum)
{
   Decay_amplitude_VVS amp;
   amp.m_decay = 3000.;
   amp.m_vector = 91.;
   amp.m_scalar = 125.;
   amp.form_factor = std::complex<double>(50., -20.);

   BOOST_CHECK_CLOSE_FRACTION(amp.square_by_helicity_sum(), amp.square(),
                              1e-12);
}

// V(p) -> V1(p1) S(p2) is S(-p2) -> V1(p1) V(-p) crossed: with the
// structures of Decay_amplitude_SVV, form_factor_g = form_factor,
// form_factor_21 = -form_factor_p and form_factor_eps = form_factor_eps,
// and the sum over all polarizations is the same polynomial in the
// masses as in Decay_amplitude_SVV::square(), which itself returns 0 here
// because S -> V1 V is closed.
BOOST_AUTO_TEST_CASE(test_VVS_square_crossing)
{
   Decay_amplitude_VVS amp;
   amp.m_decay = 1000.;
   amp.m_vector = 91.;
   amp.m_scalar = 125.;
   amp.form_factor = std::complex<double>(0.5, -0.2);
   amp.form_factor_p = std::complex<double>(1e-6, 3e-6);
   amp.form_factor_eps = std::complex<double>(-2e-6, 1e-6);

   const auto ff_g = amp.form_factor;
   const auto ff_21 = -amp.form_factor_p;
   const auto ff_eps = amp.form_factor_eps;

   // Decay_amplitude_SVV::square() with m_s = m_scalar, m_1 = m_vector,
   // m_2 = m_decay
   const double m_s_sq = std::pow(amp.m_scalar, 2);
   const double m_s_4 = std::pow(amp.m_scalar, 4);
   const double m_1_sq = std::pow(amp.m_vector, 2);
   const double m_1_4 = std::pow(amp.m_vector, 4);
   const double m_2_sq = std::pow(amp.m_decay, 2);
   const double m_2_4 = std::pow(amp.m_decay, 4);

   const double mgg = 0.25 * std::norm(ff_g) *
                      (m_s_4 + m_1_4 + m_2_4 + 10. * m_1_sq * m_2_sq -
                       2. * m_s_sq * (m_1_sq + m_2_sq)) /
                      (m_1_sq * m_2_sq);
   const double m33 = 0.0625 *
                      std::pow(m_s_4 + std::pow(m_1_sq - m_2_sq, 2) -
                                  2. * m_s_sq * (m_1_sq + m_2_sq),
                               2) *
                      std::norm(ff_21) / (m_1_sq * m_2_sq);
   const double mepseps =
      std::norm(ff_eps) *
      (0.5 * std::pow(m_s_sq - m_1_sq - m_2_sq, 2) - 2. * m_1_sq * m_2_sq);
   const double mg3 =
      0.25 *
      (m_s_4 * m_s_sq - 3. * m_s_4 * (m_1_sq + m_2_sq) -
       std::pow(m_1_sq - m_2_sq, 2) * (m_1_sq + m_2_sq) +
       m_s_sq * (3. * m_1_4 + 2. * m_1_sq * m_2_sq + 3. * m_2_4)) *
      std::real(ff_g * std::conj(ff_21)) / (m_1_sq * m_2_sq);

   BOOST_CHECK_CLOSE_FRACTION(3. * amp.square(), mgg + m33 + mepseps + mg3,
                              1e-10);
}

// with a massless vector the g form factor is replaced by the one of the
// Ward identity, -p1.p2 form_factor_p
BOOST_AUTO_TEST_CASE(test_VVS_square_massless_vector)
{
   Decay_amplitude_VVS amp;
   amp.m_decay = 1000.;
   amp.m_vector = 0.;
   amp.m_scalar = 125.;
   amp.form_factor_p = std::complex<double>(1e-6, 3e-6);
   amp.form_factor_eps = std::complex<double>(-2e-6, 1e-6);

   const double sq = amp.square();
   amp.form_factor = 123.;
   BOOST_CHECK_EQUAL(amp.square(), sq);

   // sum over the 2 polarizations of the massless vector:
   // (|F_p|^2 + |F_eps|^2) (p1.p2)^2 (2 transverse states of V) / 3
   const double p1p2 = 0.5 * (1000. * 1000. - 125. * 125.);
   const double expected =
      (std::norm(amp.form_factor_p) + std::norm(amp.form_factor_eps)) * 2. *
      p1p2 * p1p2 / 3.;
   BOOST_CHECK_CLOSE_FRACTION(sq, expected, 1e-12);
}

BOOST_AUTO_TEST_CASE(test_VVV_square_by_helicity_sum)
{
   Decay_amplitude_VVV amp;
   amp.m_decay = 3000.;
   amp.m_vector_1 = 80.;
   amp.m_vector_2 = 90.;
   amp.form_factor = std::complex<double>(0.006, 0.008);

   BOOST_CHECK_CLOSE_FRACTION(amp.square_by_helicity_sum(), amp.square(),
                              1e-11);

   // the tree-level structure in terms of the 1-loop ones
   Decay_amplitude_VVV loop;
   loop.m_decay = amp.m_decay;
   loop.m_vector_1 = amp.m_vector_1;
   loop.m_vector_2 = amp.m_vector_2;
   loop.form_factor_g12 = 2. * amp.form_factor;
   loop.form_factor_g13 = -2. * amp.form_factor;
   loop.form_factor_g23 = -2. * amp.form_factor;

   BOOST_CHECK_CLOSE_FRACTION(loop.square(), amp.square(), 1e-11);
}

// the P-odd and P-even structures don't interfere in the width
BOOST_AUTO_TEST_CASE(test_VVV_square_no_parity_interference)
{
   Decay_amplitude_VVV even, odd, both;
   for (auto* a : {&even, &odd, &both}) {
      a->m_decay = 2000.;
      a->m_vector_1 = 91.;
      a->m_vector_2 = 300.;
   }
   even.form_factor_g12 = both.form_factor_g12 = std::complex<double>(0.1, 0.2);
   even.form_factor_ppp = both.form_factor_ppp =
      std::complex<double>(1e-7, -2e-7);
   odd.form_factor_eps_2 = both.form_factor_eps_2 =
      std::complex<double>(0.3, -0.1);
   odd.form_factor_eps_13 = both.form_factor_eps_13 =
      std::complex<double>(2e-7, 1e-7);

   BOOST_CHECK_CLOSE_FRACTION(both.square(), even.square() + odd.square(),
                              1e-12);
}

// F(M) -> F(m) V(mV) with the vertex gamma^mu (L P_L + R P_R): the
// spin-averaged |M|^2 is the bracket of FermionToFermionVectorBoson in
// SPheno 4.0.5 (width = sqrt(lambda)/(16 Pi M^3) |M|^2),
//
//    (|L|^2 + |R|^2) ((M^2 - m^2)^2/mV^2 + M^2 + m^2 - 2 mV^2)/2
//    - 6 M m Re(L^* R)
BOOST_AUTO_TEST_CASE(test_FFV_square_massive)
{
   Decay_amplitude_FFV amp;
   amp.m_decay = 500.;
   amp.m_fermion = 100.;
   amp.m_vector = 80.;
   amp.form_factor_gam_left = {0.3, 0.1};
   amp.form_factor_gam_right = {-0.7, 0.2};

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 2969868., 1e-14);
}

// F -> F gamma with an amplitude that fulfils the Ward identity: the
// p-form factors are fixed by k_mu Gamma^mu = 0.  The value follows from the
// trace with the polarization sum -g_{mu nu}, and is the mV -> 0 limit of
// the massive result.
BOOST_AUTO_TEST_CASE(test_FFV_square_massless_gauge_invariant)
{
   const double m_decay = 500.;
   const double m_fermion = 100.;
   const std::complex<double> left{0.3, 0.1};
   const std::complex<double> right{-0.2, 0.05};
   const double p_dot_k = 0.5 * (m_decay * m_decay - m_fermion * m_fermion);

   Decay_amplitude_FFV amp;
   amp.m_decay = m_decay;
   amp.m_fermion = m_fermion;
   amp.m_vector = 0.;
   amp.form_factor_gam_left = left;
   amp.form_factor_gam_right = right;
   amp.form_factor_p_1 = (left * m_fermion - right * m_decay) / p_dot_k;
   amp.form_factor_p_2 = (right * m_fermion - left * m_decay) / p_dot_k;

   BOOST_CHECK_CLOSE_FRACTION(amp.square(), 48050., 1e-13);

   // massive result for a tiny vector mass, with the p-form factors
   // fixed for that mass
   const double m_vector = 1e-2;
   const double p_dot_k_massive = p_dot_k + 0.5 * m_vector * m_vector;
   Decay_amplitude_FFV amp_massive = amp;
   amp_massive.m_vector = m_vector;
   amp_massive.form_factor_p_1 =
      (left * m_fermion - right * m_decay) / p_dot_k_massive;
   amp_massive.form_factor_p_2 =
      (right * m_fermion - left * m_decay) / p_dot_k_massive;

   BOOST_CHECK_CLOSE_FRACTION(amp_massive.square(), amp.square(), 1e-6);
}

// multiplying an amplitude by a factor multiplies |M|^2 by |factor|^2 and
// keeps the masses and the threshold for massless vectors
BOOST_AUTO_TEST_CASE(test_amplitude_times_factor)
{
   const std::complex<double> factor{0.6, -0.8}; // |factor| = 1
   const std::complex<double> factor2{1.5, 2.};  // |factor2|^2 = 6.25

   Decay_amplitude_SSV ssv;
   ssv.m_decay = 500.;
   ssv.m_scalar = 100.;
   ssv.m_vector = 80.;
   ssv.massless_vector_threshold = 1.;
   ssv.form_factor = 0.3;
   BOOST_CHECK_EQUAL((factor * ssv).massless_vector_threshold, 1.);
   BOOST_CHECK_EQUAL((ssv * factor).massless_vector_threshold, 1.);
   BOOST_CHECK_CLOSE_FRACTION((factor2 * ssv).square(), 6.25 * ssv.square(),
                              1e-14);

   const Decay_amplitude_FFS ffs{.m_decay = 500.,
                                 .m_fermion = 100.,
                                 .m_scalar = 50.,
                                 .form_factor_left = {0.3, 0.1},
                                 .form_factor_right = {-0.7, 0.2}};
   BOOST_CHECK_CLOSE_FRACTION((factor2 * ffs).square(), 6.25 * ffs.square(),
                              1e-14);
   BOOST_CHECK_CLOSE_FRACTION((ffs * factor2).square(), 6.25 * ffs.square(),
                              1e-14);

   Decay_amplitude_FFV ffv;
   ffv.m_decay = 500.;
   ffv.m_fermion = 100.;
   ffv.m_vector = 80.;
   ffv.massless_vector_threshold = 1.;
   ffv.form_factor_gam_left = {0.3, 0.1};
   ffv.form_factor_gam_right = {-0.7, 0.2};
   ffv.form_factor_p_1 = {1e-3, 2e-4};
   ffv.form_factor_p_2 = {-5e-4, 1e-3};
   BOOST_CHECK_EQUAL((factor * ffv).massless_vector_threshold, 1.);
   BOOST_CHECK_CLOSE_FRACTION((factor2 * ffv).square(), 6.25 * ffv.square(),
                              1e-14);
   BOOST_CHECK_CLOSE_FRACTION((ffv * factor2).square(), 6.25 * ffv.square(),
                              1e-14);
}

namespace
{

/// loop-induced S -> V V amplitude with form_factor_g = -factor (p1.p2)
/// form_factor_21
Decay_amplitude_SVV make_svv(double m_s, double m_v2, double factor)
{
   Decay_amplitude_SVV a;
   a.m_decay = m_s;
   a.m_vector_1 = 0.;
   a.m_vector_2 = m_v2;
   a.massless_vector_threshold = 1e-3;
   a.form_factor_21 = {2e-5, -1e-5};
   a.form_factor_eps = {3e-6, 1e-6};
   const double p1p2 = 0.5 * (m_s * m_s - m_v2 * m_v2);
   a.form_factor_g = -factor * p1p2 * a.form_factor_21;
   return a;
}

} // anonymous namespace

// the Ward identity form_factor_g = -(p1.p2) form_factor_21 makes the two
// forms of the squared amplitude equal; a violation is measured, not printed
BOOST_AUTO_TEST_CASE(test_SVV_ward_identity_violation)
{
   for (const double m_v2 : {0., 91.2}) {
      // the identity holds
      const auto exact = make_svv(125., m_v2, 1.);
      BOOST_CHECK_SMALL(exact.ward_identity_violation(), 1e-14);

      // form_factor_g 20 % too large: |g|^2 enters only the second form
      const auto violated = make_svv(125., m_v2, 1.2);
      const double f21_sq = std::norm(violated.form_factor_21);
      const double eps_sq = std::norm(violated.form_factor_eps);
      const double pre = m_v2 == 0.
                            ? 0.25 * std::pow(125., 4)
                            : 0.25 * std::pow(125. * 125. - m_v2 * m_v2, 2);
      const double res1 = 2. * pre * (f21_sq + eps_sq);
      const double res2 = 2. * (1.44 * pre * f21_sq + pre * eps_sq);
      BOOST_CHECK_CLOSE_FRACTION(violated.ward_identity_violation(),
                                 std::abs(1. - res1 / res2), 1e-12);
      BOOST_CHECK_GT(violated.ward_identity_violation(), 0.1);

      // the squared amplitude uses the first form (form_factor_g eliminated)
      BOOST_CHECK_CLOSE_FRACTION(violated.square(), res1, 1e-12);
   }

   // tree-level amplitude (form_factor_21 = 0): not checked
   auto tree = make_svv(125., 0., 1.);
   tree.form_factor_21 = 0.;
   BOOST_CHECK_EQUAL(tree.ward_identity_violation(), 0.);

   // two massive vectors: not checked
   auto massive = make_svv(300., 91.2, 1.2);
   massive.m_vector_1 = 80.4;
   BOOST_CHECK_EQUAL(massive.ward_identity_violation(), 0.);
}
