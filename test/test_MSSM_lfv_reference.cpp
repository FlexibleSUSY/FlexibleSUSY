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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_lfv_reference

#include <boost/test/unit_test.hpp>

#include "MSSM_mass_eigenstates.hpp"
#include "observables/MSSM_br_l_to_3l.hpp"
#include "observables/MSSM_br_l_to_l_gamma.hpp"
#include "observables/MSSM_l_to_l_conversion.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"

#include <Eigen/Core>

#include <complex>

using namespace flexiblesusy;

namespace
{

/**
 * MSSM point with e-mu slepton mixing ((ml2)_12 = 3000 GeV^2,
 * (me2)_12 = 2000 GeV^2, tan(beta) = 10, M1 = 300, M2 = 600 GeV at the
 * input scale): DR-bar parameters at the scale of the LFV observables
 * (the lightest charged sparticle mass), from run_MSSM.x.
 */
MSSM_mass_eigenstates make_model()
{
   MSSM_mass_eigenstates model;
   model.set_scale(450.80061449904764);
   model.set_loops(2);
   model.set_precision(1e-4);
   model.set_g1(0.46410775557892);
   model.set_g2(0.638343642053346);
   model.set_g3(1.057517892029027);
   model.set_vd(25.06720027074157);
   model.set_vu(244.9484397900127);
   model.set_Mu(735.5749108284724);
   model.set_BMu(128352.68163466798);
   model.set_mHd2(248123.02818537786);
   model.set_mHu2(-861518.5765356604);
   model.set_MassB(295.1188036249832);
   model.set_MassWB(595.6021841504883);
   model.set_MassG(2062.918387299551);
   Eigen::Matrix<double, 3, 3> Ye;
   Ye << 2.9208898086146512e-05, 0.0, 0.0, 0.0, 0.006037696083999975, 0.0, 0.0,
      0.0, 0.10151964685712611;
   model.set_Ye(Ye);
   Eigen::Matrix<double, 3, 3> TYe;
   TYe << -0.00024536304135645837, 0.0, 0.0, 0.0, 0.5531000064811409, 0.0, 0.0,
      0.0, 29.596341439557243;
   model.set_TYe(TYe);
   Eigen::Matrix<double, 3, 3> ml2;
   ml2 << 253295.95990937555, 2999.9994481477165, 0.0, 2999.9994481477165,
      283295.68297614664, 0.0, 0.0, 0.0, 303204.4407482819;
   model.set_ml2(ml2);
   Eigen::Matrix<double, 3, 3> me2;
   me2 << 201501.1135260299, 1999.999254295579, 0.0, 1999.999254295579,
      221500.55378900096, 0.0, 0.0, 0.0, 251316.58231973328;
   model.set_me2(me2);
   Eigen::Matrix<double, 3, 3> Yu;
   Yu << 7.490153833935457e-06, 0.0, 0.0, 0.0, 0.003425178956227264, 0.0, 0.0,
      0.0, 0.8612367736028895;
   model.set_Yu(Yu);
   Eigen::Matrix<double, 3, 3> TYu;
   TYu << -0.00066957765575948, 0.0, 0.0, 0.0, -0.3061917209254739, 0.0, 0.0,
      0.0, -1341.0510216163245;
   model.set_TYu(TYu);
   Eigen::Matrix<double, 3, 3> Yd;
   Yd << 0.00014567287305542598, 0.0, 0.0, 0.0, 0.0031894706708802717, 0.0, 0.0,
      0.0, 0.13917155449691496;
   model.set_Yd(Yd);
   Eigen::Matrix<double, 3, 3> TYd;
   TYd << -0.018186796616782446, 0.0, 0.0, 0.0, -0.3981952613238622, 0.0, 0.0,
      0.0, -15.887467861669455;
   model.set_TYd(TYd);
   Eigen::Matrix<double, 3, 3> mq2;
   mq2 << 4230180.623608331, 0.0, 0.0, 0.0, 4230178.978037348, 0.0, 0.0, 0.0,
      4161808.2302492433;
   model.set_mq2(mq2);
   Eigen::Matrix<double, 3, 3> mu2;
   mu2 << 4227461.432848433, 0.0, 0.0, 0.0, 4227459.772469562, 0.0, 0.0, 0.0,
      4091399.3600807628;
   model.set_mu2(mu2);
   Eigen::Matrix<double, 3, 3> md2;
   md2 << 4228748.882227903, 0.0, 0.0, 0.0, 4228747.224326396, 0.0, 0.0, 0.0,
      4225614.188762075;
   model.set_md2(md2);
   model.calculate_DRbar_masses();
   model.reorder_DRbar_masses();
   return model;
}

softsusy::QedQcd make_qedqcd()
{
   softsusy::QedQcd qedqcd;
   qedqcd.setMass(softsusy::mElectron, 0.51099895e-3);
   qedqcd.setMass(softsusy::mMuon, 0.1056583755);
   return qedqcd;
}

struct Results {
   double br_meg{}, br_3e{}, cr{};
   Eigen::Array<std::complex<double>, 13, 1> mu3e, conv;
};

Results calculate(bool run_to_msusy)
{
   const auto model = make_model();
   const auto qedqcd = make_qedqcd();
   Results r;
   r.br_meg = MSSM_br_l_to_l_gamma::calculate_Fe_to_Fe_VP(
      1, 0, model, qedqcd, Physical_input{}, run_to_msusy);
   r.mu3e = MSSM_br_l_to_3l::calculate_Fe_to_FeFebarFe_for_All_1loop(
      1, 0, 0, model, qedqcd, run_to_msusy);
   r.conv = MSSM_l_to_l_conversion::calculate_FeFe_forAll_1loop(
      1, 0, MSSM_l_to_l_conversion::Nucleus::Al, model,
      LToLConversion_settings{}, qedqcd, run_to_msusy);
   r.br_3e = r.mu3e[0].real();
   r.cr = r.conv[0].real();
   return r;
}

} // anonymous namespace

// Reference: Hisano et al., hep-ph/9510309, with three corrections: the
// neutralino Z penguin halved (their erratum, PLB 397 (1997) 357, checked
// with an own calculation of the generic Z penguin), the m_e insertion in
// the dipole added, and the dipole term of the mu -> 3e rate with the
// constant of Kuno and Okada (16/3 ln(m_mu/m_e) - 22/3). Calculated from the
// parameters above, independently of FlexibleSUSY's loop functions and
// vertices. The Higgs penguins (not in the reference) shift the mu -> 3e
// coefficients by about 5e-6 and CR by 2e-4.
BOOST_AUTO_TEST_CASE(test_reference)
{
   Loop_library::set(1);
   const auto r = calculate(false);

   // with the dipoles run together with the four-lepton and the
   // semileptonic coefficients to m_mu (#984): +0.42% w.r.t. the leading QED
   // logarithm alone (5.6168182536e-10); the semileptonic ones add 1e-6
   BOOST_CHECK_CLOSE_FRACTION(r.br_meg, 5.6405452842e-10, 1e-6);

   // mu -> 3e: dipoles and vector coefficients at the matching scale (VLL,
   // VLR, VRL, VRR; VLR and VRL are smaller than VLL by cancellations, so
   // all are compared with the largest), BR
   BOOST_CHECK_CLOSE_FRACTION(r.mu3e[1].real(), -1.3807773960e-12, 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(r.mu3e[2].real(), -1.3751754323e-11, 1e-6);
   const double vref[4] = {-5.6966540882e-13, -2.7161925240e-14,
                           -3.0557804595e-13, -3.9875921047e-13};
   for (int i = 0; i < 4; i++) {
      BOOST_TEST_MESSAGE("V" << i << ": " << r.mu3e[7 + i].real() << " vs "
                             << vref[i]);
      BOOST_CHECK_SMALL(r.mu3e[7 + i].real() - vref[i], 1e-5 * 5.7e-13);
   }
   // BR with the coefficients run with QED and QCD to m_mu (#984): 0.801
   // times the value at the matching scale (4.4214979066e-12, Hisano et al.);
   // the semileptonic coefficients of mu -> e conversion, run together with
   // the leptonic ones, give -7e-4; flavio, running the same coefficients
   // itself, agrees on the running to 7e-4
   BOOST_CHECK_CLOSE_FRACTION(r.br_3e, 3.5413097091e-12, 1e-5);

   // mu -> e conversion in Al: vector coefficients of the u quark
   // ((C_VLL + C_VLR)/2 and (C_VRL + C_VRR)/2) at the matching scale, CR
   // with the coefficients run with QED and QCD to 1 GeV (#984) and the
   // u, d, s masses at 1 GeV: 0.883 times the value at the matching scale
   // (1.7753161498e-12), of which the
   // four-lepton coefficients of mu -> 3e, run together with the
   // semileptonic ones, give +4e-3; flavio, running the same coefficients
   // itself, agrees on the running to 2e-4
   BOOST_CHECK_CLOSE_FRACTION(0.5 * (r.conv[7] + r.conv[8]).real(),
                              3.8368061039e-13, 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(0.5 * (r.conv[9] + r.conv[10]).real(),
                              2.1447864789e-13, 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(r.cr, 1.5674067763e-12, 1e-5);
}

// The observables run the model to the mass of the lightest charged
// sparticle themselves if they are not given a model at that scale. The
// model must then not be changed otherwise: until #960 they re-solved the
// EWSB with loop tadpoles, which shifted mu by 0.3% and the observables by
// 0.1-6%. The input scale above is that scale to 1e-4.
BOOST_AUTO_TEST_CASE(test_run_to_msusy)
{
   Loop_library::set(1);
   const auto r0 = calculate(false);
   const auto r1 = calculate(true);

   BOOST_CHECK_CLOSE_FRACTION(r1.br_meg, r0.br_meg, 1e-4);
   BOOST_CHECK_CLOSE_FRACTION(r1.br_3e, r0.br_3e, 1e-4);
   BOOST_CHECK_CLOSE_FRACTION(r1.cr, r0.cr, 1e-4);
}
