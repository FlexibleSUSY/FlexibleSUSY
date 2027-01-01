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

// Checks that the 1-loop gluon self-energy is transverse, Pi_VG(0) = 0,
// which fixes the colour factor of the squark and sgluon (real colour
// octet) seagull diagrams.  SARAH writes a placeholder (999) for it,
// which was copied into the generated code before.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MRSSM2_gluon_self_energy

#include <boost/test/unit_test.hpp>

#include "MRSSM2_mass_eigenstates.hpp"
#include "loop_libraries/loop_library.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>
#include <algorithm>
#include <cmath>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_gluon_self_energy_transverse)
{
   Loop_library::set(0);

   const double g3 = 1.1;
   const double mg = 1500.;  // Dirac gluino mass
   const double msq = 2000.; // largest squark mass

   Eigen::Matrix3d mq2, mu2, md2, Yu, Yd;
   mq2 << Sqr(1000.), 0, 0, 0, Sqr(1200.), 0, 0, 0, Sqr(msq);
   mu2 << Sqr(900.), 0, 0, 0, Sqr(1100.), 0, 0, 0, Sqr(1300.);
   md2 << Sqr(800.), 0, 0, 0, Sqr(1400.), 0, 0, 0, Sqr(1700.);
   Yu << 0.01, 0, 0, 0, 0.1, 0, 0, 0, 0.9;
   Yd << 0.001, 0, 0, 0, 0.02, 0, 0, 0, 0.1;

   MRSSM2_mass_eigenstates m;
   m.set_scale(1000.);
   m.set_g3(g3);
   m.set_vd(25.);
   m.set_vu(240.);
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_mq2(mq2);
   m.set_mu2(mu2);
   m.set_md2(md2);
   m.set_MDGoc(mg);
   m.set_moc2(Sqr(1800.));
   m.calculate_MVG();
   m.calculate_MGlu();
   m.calculate_MFu();
   m.calculate_MFd();
   m.calculate_MSu();
   m.calculate_MSd();
   m.calculate_MphiO();
   m.calculate_MsigmaO();

   // size of a single contribution (e.g. a squark or sgluon loop)
   const double mmax = std::max(msq, m.get_MphiO());
   const double scale = Sqr(g3) * Sqr(mmax) * oneOver16PiSqr;
   const auto pi0 = m.self_energy_VG_1loop(0.);

   BOOST_TEST_MESSAGE("Pi_VG(0) = " << pi0 << ", scale = " << scale);
   BOOST_CHECK_SMALL(std::abs(pi0) / scale, 1e-12);
}
