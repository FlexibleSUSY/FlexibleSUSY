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

#ifndef LOOP_LIBRARY_INTERFACE_H
#define LOOP_LIBRARY_INTERFACE_H

#include <boost/preprocessor/seq/enum.hpp>
#include <boost/preprocessor/seq/for_each.hpp>
#include <boost/preprocessor/seq/size.hpp>
#include <boost/preprocessor/seq/transform.hpp>
#include <array>
#include <complex>
#include <limits>

#define ARGS_TYPE(R, COMMA, ELEM) std::complex<double> ELEM,
#define VIRTUAL(R, ARGS, NAME) virtual std::complex<double> NAME ARGS = 0;

#define A_ARGS_SEQ (m02_in)
#define B_ARGS_SEQ (p10_in)(m02_in)(m12_in)
#define DB_ARGS_SEQ B_ARGS_SEQ
#define C_ARGS_SEQ (p10_in)(p21_in)(p20_in)(m02_in)(m12_in)(m22_in)
#define D_ARGS_SEQ                                                             \
   (p10_in)(p21_in)(p32_in)(p30_in)(p20_in)(p31_in)(m02_in)(m12_in)(m22_in)(   \
      m32_in)

#define A_ARGS BOOST_PP_SEQ_FOR_EACH(ARGS_TYPE, , A_ARGS_SEQ) double scl2_in
#define B_ARGS BOOST_PP_SEQ_FOR_EACH(ARGS_TYPE, , B_ARGS_SEQ) double scl2_in
#define DB_ARGS B_ARGS
#define C_ARGS BOOST_PP_SEQ_FOR_EACH(ARGS_TYPE, , C_ARGS_SEQ) double scl2_in
#define D_ARGS BOOST_PP_SEQ_FOR_EACH(ARGS_TYPE, , D_ARGS_SEQ) double scl2_in

#define A_CSEQ (0)
#define B_CSEQ (0)(1)(00)
#define DB_CSEQ (0)(1)(00)
#define C_CSEQ (0)(1)(2)(00)(11)(12)(22)
#define D_CSEQ (0)(1)(2)(3)(00)(11)(12)(13)(22)(23)(33)

#define A_N BOOST_PP_SEQ_SIZE(A_CSEQ)
#define B_N BOOST_PP_SEQ_SIZE(B_CSEQ)
#define DB_N BOOST_PP_SEQ_SIZE(DB_CSEQ)
#define C_N BOOST_PP_SEQ_SIZE(C_CSEQ)
#define D_N BOOST_PP_SEQ_SIZE(D_CSEQ)

#define APPEND(s, data, elem) data##elem
#define A_SEQ BOOST_PP_SEQ_TRANSFORM(APPEND, A, A_CSEQ)
#define B_SEQ BOOST_PP_SEQ_TRANSFORM(APPEND, B, B_CSEQ)
#define DB_SEQ BOOST_PP_SEQ_TRANSFORM(APPEND, DB, DB_CSEQ)
#define C_SEQ BOOST_PP_SEQ_TRANSFORM(APPEND, C, C_CSEQ)
#define D_SEQ BOOST_PP_SEQ_TRANSFORM(APPEND, D, D_CSEQ)

namespace flexiblesusy
{
namespace looplibrary
{

using Acoeff_t = std::array<std::complex<double>, A_N>;
using Bcoeff_t = std::array<std::complex<double>, B_N>;
using DBcoeff_t = std::array<std::complex<double>, DB_N>;
using Ccoeff_t = std::array<std::complex<double>, C_N>;
using Dcoeff_t = std::array<std::complex<double>, D_N>;
/// rank-3 coefficients of the three-point function, see C3()
using C3coeff_t = std::array<std::complex<double>, 6>;

constexpr int aa0  = 0;

constexpr int bb0  = 0;
constexpr int bb1  = 1;
constexpr int bb00 = 2;

constexpr int cc0  = 0;
constexpr int cc1  = 1;
constexpr int cc2  = 2;
constexpr int cc00 = 3;
constexpr int cc11 = 4;
constexpr int cc12 = 5;
constexpr int cc22 = 6;

/// indices of the rank-3 coefficients in C3coeff_t
constexpr int cc001 = 0;
constexpr int cc002 = 1;
constexpr int cc111 = 2;
constexpr int cc112 = 3;
constexpr int cc122 = 4;
constexpr int cc222 = 5;

constexpr int dd0  = 0;
constexpr int dd1  = 1;
constexpr int dd2  = 2;
constexpr int dd3  = 3;
constexpr int dd00 = 4;
constexpr int dd11 = 5;
constexpr int dd12 = 6;
constexpr int dd13 = 7;
constexpr int dd22 = 8;
constexpr int dd23 = 9;
constexpr int dd33 = 10;

enum Acoeffs : int {
   BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, a, A_CSEQ))
};
enum Bcoeffs : int {
   BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, b, B_CSEQ))
};
enum DBcoeffs : int {
   BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, db, DB_CSEQ))
};
enum Ccoeffs : int {
   BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, c, C_CSEQ))
};
enum Dcoeffs : int {
   BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, d, D_CSEQ))
};

/**
 * @class Loop_library_interface
 * @brief interface for different one loop function libraries with
 * conventions of DE == [arXiv:0709.1075],
 * arguments order as in LT ==
 * [http://www.feynarts.de/looptools/LT215Guide.pdf], filling of given arrays as
 * in CO == [arXiv:1604.06792].
 *
 * Loop_library_interface is the abstract base class for one loop functions.
 * It defines the following set of loop functions names:
 *    one-point ones:   A, A0
 *    two-point ones:   B, B0, B1, B00, DB0, DB1, DB00
 *    three-point ones: C, C0, C1, C2, C00, C11, C12, C22
 *    four-point ones:  D, D0, D1, D2, D3, D00, D11, D12, D13, D22, D23, D33.
 *
 * For making the notation a little bit shorter the following abbreviations for
 * input momenta and masses are used:
 *  A_ARGS means a single std::complex<double> m02 - squared mass of particle
 *  in a loop (see sec. 1.3.1 of [LT]; name is different).
 *
 *  B_ARGS means a set of std::complex<double> p10, m02, m12 - squared momenta
 * and masses of particle in a loop (see sec. 1.3.2 of [LT]; names are
 * different, order is the same).
 *
 *  C_ARGS means a set of std::complex<double> p10, p21, p20, m02, m12, m22 -
 *  squared momenta and masses of particle in a loop (see sec. 1.3.4 of [LT];
 *  names are different, order is the same).
 *
 *  D_ARGS means a set of std::complex<double> p10, p21, p32, p30, p20, p31,
 * m02, m12, m22, m32 - squared momenta and masses of particle in a loop (see
 * sec. 1.3.5 of [LT]; names are different, order is the same).
 *
 * Functions with numeric indices return std::complex<double> of corresponding
 * Passarino-Veltman coefficient (see r.h.s. of eq. (4.4) in [DE]). Ti and Tij
 * functions accept T_ARGS, scl2  as arguments, where scl2 is squared scale
 * (squared mu of eq. (4.1) in [DE]).
 *
 * Example 1: B0(B_ARGS, scl2) means B0(p10, m02, m12, scl2) with:
 *            p10, m02, m12 being of std::complex<double> type;
 *            scl2 being of double type;
 *            p10 is p^2 from section 1.3.2 of [LT],
 *            m02 is m1^2 from section 1.3.2 of [LT],
 *            m12 is m2^2 from section 1.3.2 of [LT] - order is as in [LT];
 *            scl2 is squared scale (squared mu of eq. (4.1) in [DE]);
 *            returns T^1_0 from eq. (4.4) in [DE] of std::complex<double> type.
 *
 * A, B, DB, C, D functions return void, their first arguments are
 * std::complex<double> arrays of fixed length (passed by a reference), which
 * equals to 1, 3, 3, 7, 11. They fill given array with values of Passarino-Veltman
 * coefficients (inspect table 3 of [CO]). After the first argument goes T_ARGS
 * sequence, then scl2, which is described by the following example:
 *
 * Example 2: C(c, C_ARGS, scl2) means C(c, p10, p21, p20, m02, m12, m22, scl2)
 * with: c being array of std::complex<double> of fixed length 7 filled by C
 * function with C0, C1, C2, C00, C11, C12, C22 coefficients (order is defined
 * by table 3 of [CO], coefficients are defined by r.h.s. of eq. (4.4) in [DE]);
 *            p10 is p1^2 from section 1.3.4 of [LT],
 *            p21 is p2^2 from section 1.3.4 of [LT],
 *            p20 is (p1+p2)^2 from section 1.3.4 of [LT],
 *            m02 is m1^2 from section 1.3.4 of [LT],
 *            m12 is m2^2 from section 1.3.4 of [LT],
 *            m22 is m3^2 from section 1.3.4 of [LT] - order is as in [LT];
 *            scl2 is squared scale (squared mu of eq. (4.1) in [DE]);
 *            returns void.
 */
class Loop_library_interface
{
public:
   BOOST_PP_SEQ_FOR_EACH(VIRTUAL, (A_ARGS), A_SEQ)
   BOOST_PP_SEQ_FOR_EACH(VIRTUAL, (B_ARGS), B_SEQ)
   BOOST_PP_SEQ_FOR_EACH(VIRTUAL, (DB_ARGS), DB_SEQ)
   BOOST_PP_SEQ_FOR_EACH(VIRTUAL, (C_ARGS), C_SEQ)
   BOOST_PP_SEQ_FOR_EACH(VIRTUAL, (D_ARGS), D_SEQ)
   virtual void A(Acoeff_t&, A_ARGS) = 0;
   virtual void B(Bcoeff_t&, B_ARGS) = 0;
   virtual void DB(DBcoeff_t&, DB_ARGS) = 0;
   virtual void C(Ccoeff_t&, C_ARGS) = 0;
   virtual void D(Dcoeff_t&, D_ARGS) = 0;
   /**
    * Fills c with the rank-3 Passarino-Veltman coefficients C001, C002,
    * C111, C112, C122, C222 (in this order, see cc001, ...; conventions as
    * for C()), which the 1-loop decays of vectors need.  Only COLLIER and
    * LoopTools provide them; the other libraries fill c with NaN, as
    * loop-induced decays are only calculated with COLLIER or LoopTools.
    */
   virtual void C3(C3coeff_t& c, C_ARGS) noexcept
   {
      (void)p10_in;
      (void)p21_in;
      (void)p20_in;
      (void)m02_in;
      (void)m12_in;
      (void)m22_in;
      (void)scl2_in;
      c.fill(std::complex<double>(std::numeric_limits<double>::quiet_NaN(),
                                  std::numeric_limits<double>::quiet_NaN()));
   }
   /**
    * Sets the UV-divergent constant Delta = 2/(4-D) - gamma_E + log(4 pi)
    * that the loop functions contain (0 in MS-bar/DR-bar, the default).
    * Only for tests of UV finiteness: a finite quantity must not depend
    * on Delta.  Returns false if the library doesn't support it.
    */
   virtual bool set_delta_uv(double /* delta */) noexcept { return false; }
   virtual ~Loop_library_interface() {}
};
} // namespace looplibrary
} // namespace flexiblesusy

#endif // LOOP_LIBRARY_INTERFACE_H
