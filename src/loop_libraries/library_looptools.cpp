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

#include "library_looptools.hpp"
#include "clooptools.h"
#include "fortran_utils.hpp"
#include "loop_library_interface.hpp"
#include "zero_momentum.hpp"
#include <boost/preprocessor/seq/elem.hpp>
#include <boost/preprocessor/seq/for_each.hpp>
#include <boost/preprocessor/seq/for_each_i.hpp>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>

#define A_PAIR (A)(aa)
#define B_PAIR (B)(bb)
#define C_PAIR (C)(cc)
#define D_PAIR (D)(dd)

#define REAL(R, DUMMY, ELEM) , ELEM.real()
#define PASS(R, DUMMY, ELEM) , ELEM

#define CAT_(a, b) a##b
#define CAT(a, b) CAT_(a, b)

#define LIB(PAIR) BOOST_PP_SEQ_ELEM(0, PAIR)
#define LT(PAIR) BOOST_PP_SEQ_ELEM(1, PAIR)

#define LIB_NAME(PAIR, INDEX) CAT(LIB(PAIR), INDEX)
#define LIB_ARGS(PAIR) CAT(LIB(PAIR), _ARGS)

#define LT_ARGS(PAIR) CAT(LIB(PAIR), _ARGS_SEQ)
#define LT_NAME(PAIR) CAT(LIB(PAIR), 0i)
#define LT_IDX(PAIR, INDEX) CAT(LT(PAIR), INDEX)

#define LT_ONE(_, PAIR, I, INDEX)                                              \
   std::complex<double> Looptools::LIB_NAME(PAIR,                              \
                                            INDEX)(LIB_ARGS(PAIR)) noexcept    \
   {                                                                           \
      std::complex<double> res{};                                              \
      if (zero_momentum(LT_IDX(PAIR, INDEX),                                   \
                        res BOOST_PP_SEQ_FOR_EACH(PASS, , LT_ARGS(PAIR)),      \
                        scl2_in, delta_uv)) {                                  \
         return res;                                                           \
      }                                                                        \
      set_mu2_uv(scl2_in);                                                     \
      return LT_NAME(PAIR)(LT_IDX(PAIR, INDEX)                                 \
                              BOOST_PP_SEQ_FOR_EACH(REAL, , LT_ARGS(PAIR)));   \
   }

#define LT_ONE_DERIVATIVE(_, PAIR, I, INDEX)                                   \
   std::complex<double> Looptools::CAT(D, LIB_NAME(PAIR, INDEX))(              \
      LIB_ARGS(PAIR)) noexcept                                                 \
   {                                                                           \
      set_mu2_uv(scl2_in);                                                     \
      return LT_NAME(PAIR)(CAT(CAT(d, LT(PAIR)), INDEX)                        \
                              BOOST_PP_SEQ_FOR_EACH(REAL, , LT_ARGS(PAIR)));   \
   }

#define LT_ALL(PAIR)                                                           \
   void Looptools::LIB(PAIR)(CAT(LIB(PAIR), coeff_t) & arr,                    \
                             CAT(LIB(PAIR), _ARGS)) noexcept                   \
   {                                                                           \
      const int coeffs[] = {BOOST_PP_SEQ_ENUM(                                 \
         BOOST_PP_SEQ_TRANSFORM(APPEND, LT(PAIR), CAT(LIB(PAIR), _CSEQ)))};    \
      if (zero_momentum(                                                       \
             arr BOOST_PP_SEQ_FOR_EACH(PASS, , CAT(LIB(PAIR), _ARGS_SEQ)),     \
             scl2_in, delta_uv)) {                                             \
         return;                                                               \
      }                                                                        \
      ComplexType res[CAT(N, LT(PAIR))];                                       \
      set_mu2_uv(scl2_in);                                                     \
                                                                               \
      CAT(LIB(PAIR),                                                           \
          put)(res BOOST_PP_SEQ_FOR_EACH(REAL, , CAT(LIB(PAIR), _ARGS_SEQ)));  \
      for (int i = 0; i < CAT(LIB(PAIR), _N); ++i) {                           \
         arr.at(i) = res[coeffs[i]];                                           \
      }                                                                        \
   }

#define LT_ALL_DERIVATIVE(PAIR)                                                           \
   void Looptools::CAT(D, LIB(PAIR))(CAT(LIB(PAIR), coeff_t) & \
                                arr,                                           \
                             CAT(LIB(PAIR), _ARGS)) noexcept                   \
   {                                                                           \
      const int coeffs[] = {BOOST_PP_SEQ_ENUM(                                 \
         BOOST_PP_SEQ_TRANSFORM(APPEND, CAT(d, LT(PAIR)), CAT(LIB(PAIR), _CSEQ)))};    \
      ComplexType res[CAT(N, LT(PAIR))];                                       \
      set_mu2_uv(scl2_in);                                                     \
                                                                               \
      CAT(LIB(PAIR), put)                                                      \
      (res BOOST_PP_SEQ_FOR_EACH(REAL, , CAT(LIB(PAIR), _ARGS_SEQ)));          \
      for (int i = 0; i < CAT(CAT(D, LIB(PAIR)), _N); ++i) {                           \
         arr.at(i) = res[coeffs[i]];                                           \
      }                                                                        \
   }

namespace flexiblesusy
{
namespace looplibrary
{

namespace
{

using cd = std::complex<double>;

/// no closed form for these functions
template <class... Args>
bool zero_momentum(int /* index */, cd& /* res */, Args... /* args */) noexcept
{
   return false;
}

/// no closed form for these functions
template <class T, class... Args>
bool zero_momentum(T& /* coeffs */, Args... /* args */) noexcept
{
   return false;
}

/**
 * LoopTools' tensor reduction breaks down at vanishing external momenta
 * (vanishing Gram determinant): C00 is NaN, and with two massless
 * propagators C0 is NaN too (ffcc0p).  All coefficients are calculated in
 * closed form instead.
 */
bool zero_momentum(Ccoeff_t& c, cd p10, cd p21, cd p20, cd m02, cd m12, cd m22,
                   double scl2, double delta_uv) noexcept
{
   return zero_momentum_C(c, p10, p21, p20, m02, m12, m22, scl2, delta_uv);
}

/**
 * LoopTools' tensor reduction breaks down at vanishing external momenta
 * (vanishing Gram determinant): D_i and D_ij are NaN there, and D0 is wrong
 * if three masses are equal.  All coefficients are calculated in closed
 * form instead.
 */
bool zero_momentum(Dcoeff_t& d, cd p10, cd p21, cd p32, cd p30, cd p20, cd p31,
                   cd m02, cd m12, cd m22, cd m32, double scl2,
                   double /* delta_uv */) noexcept
{
   return zero_momentum_D(d, p10, p21, p32, p30, p20, p31, m02, m12, m22, m32,
                          scl2);
}

/**
 * Sets res to the coefficient with LoopTools' index (cc0, ..., dd33) from
 * the array arr.
 *
 * @return whether the index has been found
 */
template <class Arr, std::size_t N>
bool coefficient(int index, cd& res, const Arr& arr,
                 const std::array<int, N>& indices) noexcept
{
   for (std::size_t i = 0; i < indices.size(); i++) {
      if (indices[i] == index) {
         res = arr[i];
         return true;
      }
   }
   return false;
}

/// C coefficient at vanishing external momenta, see zero_momentum()
bool zero_momentum(int index, cd& res, cd p10, cd p21, cd p20, cd m02, cd m12,
                   cd m22, double scl2, double delta_uv) noexcept
{
   Ccoeff_t c{};
   static constexpr std::array<int, C_N> indices{
      BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, cc, C_CSEQ))};
   return zero_momentum_C(c, p10, p21, p20, m02, m12, m22, scl2, delta_uv) &&
          coefficient(index, res, c, indices);
}

/// D coefficient at vanishing external momenta, see zero_momentum()
bool zero_momentum(int index, cd& res, cd p10, cd p21, cd p32, cd p30, cd p20,
                   cd p31, cd m02, cd m12, cd m22, cd m32, double scl2,
                   double /* delta_uv */) noexcept
{
   Dcoeff_t d{};
   static constexpr std::array<int, D_N> indices{
      BOOST_PP_SEQ_ENUM(BOOST_PP_SEQ_TRANSFORM(APPEND, dd, D_CSEQ))};
   return zero_momentum_D(d, p10, p21, p32, p30, p20, p31, m02, m12, m22, m32,
                          scl2) &&
          coefficient(index, res, d, indices);
}

} // anonymous namespace

Looptools::Looptools() : current_mu2_uv(1.0)
{
   futils::swap();
   ltini();
   futils::flush();
   futils::swap();
}

bool Looptools::set_delta_uv(double delta) noexcept
{
   setdelta(delta);
   delta_uv = delta;
   clearcache();
   return true;
}

void Looptools::set_mu2_uv(double scl2_in) noexcept
{
   if (std::abs(scl2_in - this->current_mu2_uv) >
       std::numeric_limits<double>::epsilon()) {
      setmudim(scl2_in);
      this->current_mu2_uv = scl2_in;
   }
}

BOOST_PP_SEQ_FOR_EACH_I(LT_ONE, A_PAIR, A_CSEQ)
BOOST_PP_SEQ_FOR_EACH_I(LT_ONE, B_PAIR, B_CSEQ)
BOOST_PP_SEQ_FOR_EACH_I(LT_ONE_DERIVATIVE, B_PAIR, DB_CSEQ)
BOOST_PP_SEQ_FOR_EACH_I(LT_ONE, C_PAIR, C_CSEQ)
BOOST_PP_SEQ_FOR_EACH_I(LT_ONE, D_PAIR, D_CSEQ)

void Looptools::C3(C3coeff_t& c, C_ARGS) noexcept
{
   // here cc001, ... are LoopTools' indices (macros of clooptools.h, which
   // replace the constants of the same names of loop_library_interface.hpp)
   constexpr int coeffs[] = {cc001, cc002, cc111, cc112, cc122, cc222};
   ComplexType res[Ncc];
   set_mu2_uv(scl2_in);
   Cput(res, p10_in.real(), p21_in.real(), p20_in.real(), m02_in.real(),
        m12_in.real(), m22_in.real());
   for (int i = 0; i < 6; ++i) {
      c.at(i) = res[coeffs[i]];
   }
}

LT_ALL(A_PAIR)
LT_ALL(B_PAIR)
LT_ALL_DERIVATIVE(B_PAIR)
LT_ALL(C_PAIR)
LT_ALL(D_PAIR)

} // namespace looplibrary
} // namespace flexiblesusy
