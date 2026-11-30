#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_NMSSM_twoloophiggs_reference

#include <boost/test/unit_test.hpp>
#include "nmssm_twoloophiggs.hpp"

#include <Eigen/Core>
#include <array>
#include <cmath>

using namespace flexiblesusy::nmssm_twoloophiggs;

namespace {

/// input of the built-in functions, squared masses in GeV^2 except the quark
/// masses mt and mb, amu = -mu_eff (DSZ sign), svev = vS/sqrt(2)
struct Input {
   double scale2, tanb, vev2, mt, mb, mg, mst12, mst22, sxt, msb12, msb22, sxb,
      amu, lam, svev, gs;
};

/// tadpoles over the VEVs (Hd, Hu, S), CP-even and CP-odd self-energy without
/// tadpoles, each as the upper triangle 00, 01, 02, 11, 12, 22
using Correction = std::array<double, 15>;

enum Order : int { at_as, ab_as };

struct Reference_point {
   Input input;
   std::array<Correction, 2> correction; ///< indexed by Order
};

/**
 * Two-loop tadpoles and self-energies of the generated (SARAH) Landau-gauge
 * lowNMSSM in the exact gaugeless limit, per built-in order, from
 * 2L_HiggsMass/theory_calc/NMSSM2L_test_reference.wls.  Points (lambda = 3/10
 * or -3/10, kappa = 7 lambda/10): generic; s_t = 0; s_t = 0 and mst1 = mst2;
 * tanb = 1860/61 with mu_eff < 0 and lambda < 0; generic at a low scale.
 */
const std::array<Reference_point, 5> reference_points{{
   {{2.2500000000000000e6, 10.476190476190476, 60516.000000000000, 160.00000000000000, 3.0000000000000000, 2000.0000000000000, 2.8900000000000000e6, 5.2900000000000000e6, 0.60000000000000000, 3.6100000000000000e6, 4.4104448400000000e6, 0.38461538461538462, -900.00000000000000, 0.30000000000000000, 3000.0000000000000, 1.0500000000000000},
    {{{-13149.582211578270, -3294.0460336232851, -0.39917534180993078, -162.01201234095207, -1227.4149179048778, -73.342539968343184, -5902.8575969128263, -6.7626556338700370, -0.0049181182613217145, -167.68677073324498, 1239.1809284442978, 71.526007269976871, -3175.7605813626931, 6.8274825121341559, -0.0050903840857779284},
      {-62146.599562911706, -63.299362785693867, -0.21089091034127750, -55755.707094218236, -595.27017684520973, -34.359227146986206, -6.3212216700721127, -4.0185273317390285, -0.021060057065405504, -55894.936271492066, 596.74967781732933, 34.444624521057011, -6.3368935394942485, 3.2878959770099874, -0.021112270147239731}}}},
   {{2.2500000000000000e6, 10.476190476190476, 60516.000000000000, 160.00000000000000, 3.0000000000000000, 2000.0000000000000, 2.8900000000000000e6, 5.2900000000000000e6, 0., 2.5600000000000000e6, 4.6178048400000000e6, 0.38461538461538462, -900.00000000000000, 0.30000000000000000, 3000.0000000000000, 1.0500000000000000},
    {{{904.16619273178563, 6083.4927294158110, 0.027447324426695606, -163.37397239305001, 67.873040373846956, 4.0815233783797695, 3950.1308246064499, 0.37395830226307901, -0.0049594626067602313, -163.37397239305001, -101.90156121646158, -5.8817979207773559, 6073.7657622087851, -0.56144434698329307, -0.0049594626067602313},
      {-273765.55416645851, -100.69546800302044, -0.33548140107339915, -250223.24802981210, -964.31899073676664, -55.660868851981498, -3.7121349332575710, -6.0264476278185116, -0.012367510207563698, -263142.55592672384, 1014.0134683383100, 58.529253512055343, -3.9032732979999419, 5.5868832897871010, -0.013004315097340123}}}},
   {{2.2500000000000000e6, 10.476190476190476, 60516.000000000000, 160.00000000000000, 3.0000000000000000, 2000.0000000000000, 2.8900000000000000e6, 2.8900000000000000e6, 0., 2.5600000000000000e6, 4.6178048400000000e6, 0.38461538461538462, -900.00000000000000, 0.30000000000000000, 3000.0000000000000, 1.0500000000000000},
    {{{-1122.9656386348767, 5158.3055549926977, -0.034089310628301856, 26.156955974190938, -151.89829945965502, -6.0430579006924611, 3106.6356361573373, -0.83691005839292132, 0.00079403373230454743, 26.156955974190938, 109.68897493995646, 6.3312904830138396, 5168.7758662369663, 0.60435045519677560, 0.00079403373230454743},
      {-273765.55416645851, -100.69546800302044, -0.33548140107339915, -250223.24802981210, -964.31899073676664, -55.660868851981498, -3.7121349332575710, -6.0264476278185116, -0.012367510207563698, -263142.55592672384, 1014.0134683383100, 58.529253512055343, -3.9032732979999419, 5.5868832897871010, -0.013004315097340123}}}},
   {{2.2500000000000000e6, 30.491803278688525, 60516.000000000000, 160.00000000000000, 3.0000000000000000, 2000.0000000000000, 2.8900000000000000e6, 5.2900000000000000e6, 0.60000000000000000, 3.6100000000000000e6, 4.4104448400000000e6, 0.38461538461538462, 700.00000000000000, -0.30000000000000000, 2333.3333333333333, 1.0500000000000000},
    {{{29530.777433075150, -3418.4353276172948, 0.17633091135909385, -97.226790480175448, 962.17468824715889, 71.923272768750566, -6152.7793397067439, 2.3511520371531625, -0.00058054985557837812, -100.63233144754492, -971.78279335262602, -72.406757611235009, -3450.3056235283218, -2.3746302227340514, -0.00060088464506395435},
      {-712833.89065872929, 142.15504066995345, 0.78919087312510851, -872781.24895598057, 5303.7209133759685, 395.17599739297130, -32.136546169950763, 8.1973899090473748, -0.17840991646558901, -874955.58254297675, -5316.8941962038144, -396.15752814571222, -32.216220603397448, -12.992263019832498, -0.17885223870334578}}}},
   {{25600.000000000000, 10.476190476190476, 60516.000000000000, 160.00000000000000, 3.0000000000000000, 2000.0000000000000, 2.8900000000000000e6, 5.2900000000000000e6, 0.60000000000000000, 3.6100000000000000e6, 4.4104448400000000e6, 0.38461538461538462, -900.00000000000000, -0.30000000000000000, -3000.0000000000000, 1.0500000000000000},
    {{{595959.21565988477, 588037.39107871218, 18.091238169251303, 5964.1439908376734, 56210.380767634328, -3316.4012754938685, 584012.88397869208, -309.70085391261448, 0.18105055946568559, 5992.5155737635672, -56315.003190038842, 3250.5239833188331, 582661.86804693574, 310.27728931679771, 0.18191182152937005},
      {2.3799951784129958e6, 2357.9952156269885, 7.8559994243155560, 2.1466413416477667e6, 22279.011319858291, -1285.9532365726782, 231.43794490455086, -149.46309357570418, 0.77106872392507197, 2.1466031930588509e6, -22278.325874713835, 1285.9136724111743, 231.42774576794065, 122.74630509379391, 0.77103474403791727}}}}
}};

/// results of the built-in functions
struct Builtin {
   Eigen::Matrix<double, 3, 1> tadpole;
   Eigen::Matrix<double, 3, 3> self_energy;
   Eigen::Matrix<double, 3, 3> self_energy_with_tadpoles;
   Eigen::Matrix<double, 3, 3> pseudoscalar;
   Eigen::Matrix<double, 3, 3> pseudoscalar_with_tadpoles;
};

Builtin builtin(const Input& p, Order order)
{
   const double as = p.gs*p.gs/(4*M_PI);

   if (order == at_as) {
      const double cxt = std::sqrt(1 - p.sxt*p.sxt);
      return {
         tadpole_higgs_2loop_at_as_nmssm(p.mt*p.mt, p.mg, p.mst12, p.mst22, p.sxt,
                                         cxt, p.scale2, p.amu, p.tanb, p.vev2,
                                         p.gs, p.svev),
         self_energy_higgs_2loop_at_as_nmssm(p.mt, p.mg, p.mst12, p.mst22, p.sxt,
                                             cxt, p.scale2, p.tanb, p.vev2, p.lam,
                                             p.svev, as, p.amu),
         self_energy_higgs_2loop_at_as_nmssm_with_tadpoles(
            p.mt, p.mg, p.mst12, p.mst22, p.sxt, cxt, p.scale2, p.tanb, p.vev2,
            p.lam, p.svev, as),
         self_energy_pseudoscalar_2loop_at_as_nmssm(
            p.mt, p.mg, p.mst12, p.mst22, p.sxt, cxt, p.scale2, p.tanb, p.vev2,
            p.lam, p.svev, as, p.amu),
         self_energy_pseudoscalar_2loop_at_as_nmssm_with_tadpoles(
            p.mt, p.mg, p.mst12, p.mst22, p.sxt, cxt, p.scale2, p.tanb, p.vev2,
            p.lam, p.svev, as)};
   }

   const double cxb = std::sqrt(1 - p.sxb*p.sxb);
   const double cotb = 1/p.tanb;
   return {
      tadpole_higgs_2loop_ab_as_nmssm(p.mb*p.mb, p.mg, p.msb12, p.msb22, p.sxb, cxb,
                                      p.scale2, p.amu, cotb, p.vev2, p.gs, p.svev),
      self_energy_higgs_2loop_ab_as_nmssm(p.mb, p.mg, p.msb12, p.msb22, p.sxb, cxb,
                                          p.scale2, cotb, p.vev2, p.lam, p.svev,
                                          as, p.amu),
      self_energy_higgs_2loop_ab_as_nmssm_with_tadpoles(
         p.mb, p.mg, p.msb12, p.msb22, p.sxb, cxb, p.scale2, cotb, p.vev2, p.lam,
         p.svev, as),
      self_energy_pseudoscalar_2loop_ab_as_nmssm(
         p.mb, p.mg, p.msb12, p.msb22, p.sxb, cxb, p.scale2, cotb, p.vev2, p.lam,
         p.svev, as, p.amu),
      self_energy_pseudoscalar_2loop_ab_as_nmssm_with_tadpoles(
         p.mb, p.mg, p.msb12, p.msb22, p.sxb, cxb, p.scale2, cotb, p.vev2, p.lam,
         p.svev, as)};
}

/// symmetric matrix from the upper triangle c[first], ..., c[first + 5]
Eigen::Matrix<double, 3, 3> symmetric(const Correction& c, std::size_t first)
{
   Eigen::Matrix<double, 3, 3> result;
   result << c[first], c[first + 1], c[first + 2],
             c[first + 1], c[first + 3], c[first + 4],
             c[first + 2], c[first + 4], c[first + 5];
   return result;
}

/**
 * Relative tolerance per order and point index.  effpot (nmssm2loop.f) replaces
 * s_t -> 1e-5 and T1 -> T2 (1 +- 1e-5) internally, and its 1/s2t^3 and
 * 1/(T1 - T2)^2 terms cancel with a loss of precision near these values.  At
 * the points 2 (s_t = 0) and 3 (s_t = 0, mst1 = mst2) this limits the O(at as)
 * self-energies to O(1e-4) and O(1e-2), mainly in the direction of the heavy
 * doublet.  The tadpoles are the MSSM ones with analytic limits.
 */
double tolerance(Order order, std::size_t point, bool tadpole)
{
   if (order == at_as && !tadpole) {
      if (point == 1) {
         return 2e-4;
      }
      if (point == 2) {
         return 2e-2;
      }
   }
   return 1e-9;
}

/// |a - b| <= eps*scale element-wise
template <typename T>
void check_close(const T& a, const T& b, double scale, double eps)
{
   BOOST_CHECK_SMALL(((a - b)/scale).cwiseAbs().maxCoeff(), eps);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_NMSSM_twoloophiggs_vs_generated )
{
   for (std::size_t n = 0; n < reference_points.size(); ++n) {
      for (int o = at_as; o <= ab_as; ++o) {
         // Arrange
         const auto order = static_cast<Order>(o);
         const Reference_point& ref = reference_points[n];
         const Correction& c = ref.correction[order];
         const Eigen::Matrix<double, 3, 1> tadpole(c[0], c[1], c[2]);
         const Eigen::Matrix<double, 3, 3> tadpoles = tadpole.asDiagonal();
         const Eigen::Matrix<double, 3, 3> self_energy = symmetric(c, 3);
         const Eigen::Matrix<double, 3, 3> pseudoscalar = symmetric(c, 9);
         const double eps = tolerance(order, n, false);
         BOOST_TEST_MESSAGE("point " << n + 1 << ", order " << o);

         // Act
         const Builtin b = builtin(ref.input, order);

         // Assert
         check_close(b.tadpole, tadpole, tadpole.cwiseAbs().maxCoeff(),
                     tolerance(order, n, true));
         check_close(b.self_energy, self_energy, self_energy.cwiseAbs().maxCoeff(),
                     eps);
         check_close(b.pseudoscalar, pseudoscalar,
                     pseudoscalar.cwiseAbs().maxCoeff(), eps);
         check_close(b.self_energy_with_tadpoles, Eigen::Matrix<double, 3, 3>(
                        self_energy - tadpoles), self_energy.cwiseAbs().maxCoeff(),
                     eps);
         check_close(b.pseudoscalar_with_tadpoles, Eigen::Matrix<double, 3, 3>(
                        pseudoscalar - tadpoles),
                     pseudoscalar.cwiseAbs().maxCoeff(), eps);
      }
   }
}