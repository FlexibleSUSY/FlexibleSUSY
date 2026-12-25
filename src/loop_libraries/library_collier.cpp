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

#include "library_collier.hpp"
#include "fortran_utils.hpp"
#include "logger.hpp"
#include "loop_library_interface.hpp"
#include <boost/preprocessor/arithmetic/sub.hpp>
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/repetition/repeat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <new>
#include <sstream>

#define A_ARGS_N BOOST_PP_SUB(BOOST_PP_SEQ_SIZE(A_ARGS_SEQ), 1)
#define B_ARGS_N BOOST_PP_SUB(BOOST_PP_SEQ_SIZE(B_ARGS_SEQ), 1)
#define DB_ARGS_N BOOST_PP_SUB(BOOST_PP_SEQ_SIZE(DB_ARGS_SEQ), 1)
#define C_ARGS_N BOOST_PP_SUB(BOOST_PP_SEQ_SIZE(C_ARGS_SEQ), 1)
#define D_ARGS_N BOOST_PP_SUB(BOOST_PP_SEQ_SIZE(D_ARGS_SEQ), 1)

#define COLLIER_TYPE(Z, N, TEXT) const std::complex<double>*,
#define COLLIER_ARGS(N)                                                        \
   BOOST_PP_REPEAT(N, COLLIER_TYPE, ) const std::complex<double>*
#define IMPL(R, ARGS, NAME)                                                    \
   void BOOST_PP_CAT(NAME, _impl)(std::complex<double>*, COLLIER_ARGS(ARGS));

// Imaginary parts of momentum invariants are not suppoted by COLLIER 1.2.4
#define COLLIER_DB(R, ARGS, NAME)                                              \
   std::complex<double> Collier::NAME ARGS noexcept                            \
   {                                                                           \
      const std::complex<double> p10(p10_in.real(), 0.);                       \
      const std::complex<double> m02 = m02_in;                                 \
      const std::complex<double> m12 = m12_in;                                 \
      std::complex<double> res = 0.0;                                          \
      set_mu2_uv(scl2_in);                                                     \
      BOOST_PP_CAT(NAME, _impl)(&res, &p10, &m02, &m12);                       \
      check_error(BOOST_PP_STRINGIZE(NAME), {p10, m02, m12});                  \
      return res;                                                              \
   }
#define COLLIER_C(R, ARGS, NAME)                                               \
   std::complex<double> Collier::NAME ARGS noexcept                            \
   {                                                                           \
      const std::complex<double> p10(p10_in.real(), 0.);                       \
      const std::complex<double> p21(p21_in.real(), 0.);                       \
      const std::complex<double> p20(p20_in.real(), 0.);                       \
      const std::complex<double> m02 = m02_in;                                 \
      const std::complex<double> m12 = m12_in;                                 \
      const std::complex<double> m22 = m22_in;                                 \
      std::complex<double> res = 0.0;                                          \
      set_mu2_uv(scl2_in);                                                     \
      BOOST_PP_CAT(NAME, _impl)(&res, &p10, &p21, &p20, &m02, &m12, &m22);     \
      check_error(BOOST_PP_STRINGIZE(NAME), {p10, p21, p20, m02, m12, m22});   \
      return res;                                                              \
   }
#define COLLIER_D(R, ARGS, NAME)                                               \
   std::complex<double> Collier::NAME ARGS noexcept                            \
   {                                                                           \
      const std::complex<double> p10(p10_in.real(), 0.);                       \
      const std::complex<double> p21(p21_in.real(), 0.);                       \
      const std::complex<double> p32(p32_in.real(), 0.);                       \
      const std::complex<double> p30(p30_in.real(), 0.);                       \
      const std::complex<double> p20(p20_in.real(), 0.);                       \
      const std::complex<double> p31(p31_in.real(), 0.);                       \
      const std::complex<double> m02 = m02_in;                                 \
      const std::complex<double> m12 = m12_in;                                 \
      const std::complex<double> m22 = m22_in;                                 \
      const std::complex<double> m32 = m32_in;                                 \
      std::complex<double> res = 0.0;                                          \
      set_mu2_uv(scl2_in);                                                     \
      BOOST_PP_CAT(NAME, _impl)                                                \
      (&res, &p10, &p21, &p32, &p30, &p20, &p31, &m02, &m12, &m22, &m32);      \
      check_error(BOOST_PP_STRINGIZE(NAME), {p10, p21, p32, p30, p20, p31,     \
                                             m02, m12, m22, m32});             \
      return res;                                                              \
   }

// Fortran wrapper routines
extern "C" {
void initialize_collier_impl();
void set_mu2_uv_impl(double*);
void set_delta_uv_impl(double*);
void get_and_reset_error_flag_impl(int*);

BOOST_PP_SEQ_FOR_EACH(IMPL, A_ARGS_N, A_SEQ)
void B0_impl(std::complex<double>*, COLLIER_ARGS(B_ARGS_N));
BOOST_PP_SEQ_FOR_EACH(IMPL, DB_ARGS_N, DB_SEQ)
BOOST_PP_SEQ_FOR_EACH(IMPL, C_ARGS_N, C_SEQ)
BOOST_PP_SEQ_FOR_EACH(IMPL, D_ARGS_N, D_SEQ)

void get_A_impl(const std::complex<double>[A_N], COLLIER_ARGS(A_ARGS_N));
void get_B_impl(const std::complex<double>[B_N], COLLIER_ARGS(B_ARGS_N));
void get_DB_impl(const std::complex<double>[DB_N], COLLIER_ARGS(DB_ARGS_N));
void get_C_impl(const std::complex<double>[C_N], COLLIER_ARGS(C_ARGS_N));
void get_C3_impl(const std::complex<double>[6], COLLIER_ARGS(C_ARGS_N));
void get_D_impl(const std::complex<double>[D_N], COLLIER_ARGS(D_ARGS_N));
}

namespace flexiblesusy
{
namespace looplibrary
{

template <std::size_t N, typename Coeff>
std::size_t Tensor_cache<N, Coeff>::slot_index(const Key& key) noexcept
{
   // std::hash<double> calls an out-of-line byte hash for each element,
   // which costs more than the lookup itself; mixing the bit patterns
   // with a multiplication is enough here
   std::uint64_t seed = 0;
   for (const double x : key) {
      // -0.0 == 0.0, so both must have the same slot
      const double y = x == 0.0 ? 0.0 : x;
      std::uint64_t bits = 0;
      std::memcpy(&bits, &y, sizeof(bits));
      seed = (seed ^ bits) * 0x9e3779b97f4a7c15ULL;
   }
   seed ^= seed >> 32U;
   return static_cast<std::size_t>(seed) & (n_slots - 1);
}

template <std::size_t N, typename Coeff>
const Coeff* Tensor_cache<N, Coeff>::find(const Key& key) const noexcept
{
   if (slots.empty()) {
      return nullptr;
   }
   const Slot& slot = slots[slot_index(key)];
   return slot.used && slot.key == key ? &slot.coeff : nullptr;
}

template <std::size_t N, typename Coeff>
void Tensor_cache<N, Coeff>::insert(const Key& key, const Coeff& coeff) noexcept
{
   if (slots.empty()) {
      try {
         slots.resize(n_slots);
      } catch (const std::bad_alloc&) {
         // the cache is optional: continue without it
         return;
      }
   }
   slots[slot_index(key)] = Slot{key, coeff, true};
}

template <std::size_t N, typename Coeff>
void Tensor_cache<N, Coeff>::clear() noexcept
{
   for (auto& slot : slots) {
      slot.used = false;
   }
}

void Collier::initialize() noexcept
{
   futils::swap();
   initialize_collier_impl();
   futils::flush();
   futils::swap();
}

bool Collier::set_delta_uv(double delta) noexcept
{
   set_delta_uv_impl(&delta);
   b0_cache.clear();
   b_cache.clear();
   c_cache.clear();
   d_cache.clear();
   return true;
}

void Collier::set_mu2_uv(double scl2_in) noexcept
{
   double scl2 = scl2_in;
   if (std::abs(scl2 - this->current_mu2_uv) >
       std::numeric_limits<double>::epsilon()) {
      set_mu2_uv_impl(&scl2);
      this->current_mu2_uv = scl2;
   }
}

namespace
{

/// meaning of COLLIER's error flags (COLLIER 1.2, PropagateErrFlag_cll)
const char* collier_error_description(int flag) noexcept
{
   switch (flag) {
   case -1:
      return "internal check failed";
   case -4:
      return "argument on the cut of a log or dilog";
   case -5:
      return "wrong exit of a reduction loop";
   case -6:
      return "no reduction method works, or inconsistent momenta";
   case -7:
      return "specific numerical problem";
   case -9:
      return "internal inconsistency";
   case -10:
      return "case not supported";
   default:
      break;
   }
   return "unknown error";
}

} // anonymous namespace

/**
 * Reads COLLIER's error flag after a call and resets it.  COLLIER
 * reports errors only through this flag (FlexibleSUSY switches off its
 * output files), and returns 0 for the coefficients it can't compute.
 * Each error flag is reported once, with the arguments of the first
 * call that set it.
 *
 * @param function name of the loop function
 * @param args arguments passed to COLLIER (momenta, masses)
 */
void Collier::check_error(
   const char* function,
   std::initializer_list<std::complex<double>> args) noexcept
{
   int flag = 0;
   get_and_reset_error_flag_impl(&flag);

   if (flag >= 0) {
      return;
   }

   const auto idx = static_cast<std::size_t>(-flag);
   if (idx < error_reported.size()) {
      if (error_reported[idx]) {
         return;
      }
      error_reported[idx] = true;
   }

   try {
      std::ostringstream arg_str;
      for (const auto* it = args.begin(); it != args.end(); ++it) {
         arg_str << (it == args.begin() ? "" : ", ") << it->real();
         if (it->imag() != 0.) {
            arg_str << (it->imag() > 0. ? "+" : "") << it->imag() << "i";
         }
      }
      WARNING("COLLIER error "
              << flag << " (" << collier_error_description(flag) << ") in "
              << function << "(" << arg_str.str()
              << ") at Q^2 = " << current_mu2_uv
              << ": the result may be wrong (COLLIER returns 0 for"
                 " coefficients it can't compute).  Further COLLIER errors "
              << flag << " are not reported.");
   } catch (...) { // NOLINT(bugprone-empty-catch)
      // reporting must not throw from this noexcept function
   }
}

std::complex<double> Collier::A0(A_ARGS) noexcept
{
   const std::complex<double> m02 = m02_in;
   std::complex<double> res = 0.0;
   set_mu2_uv(scl2_in);
   A0_impl(&res, &m02);
   check_error("A0", {m02});
   return res;
}

std::complex<double> Collier::B0(B_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;
   const decltype(b0_cache)::Key key{p10.real(), m02.real(), m02.imag(),
                                     m12.real(), m12.imag(), scl2_in};

   if (const auto* cached = b0_cache.find(key)) {
      return *cached;
   }

   std::complex<double> res = 0.0;
   set_mu2_uv(scl2_in);
   B0_impl(&res, &p10, &m02, &m12);
   check_error("B0", {p10, m02, m12});
   b0_cache.insert(key, res);
   return res;
}

/**
 * B1 and B00 are taken from the cached B tensor: COLLIER computes the
 * whole tensor (up to rank 2) for each of them anyway, and the
 * self-energies ask for the same B1 and B00 many times (e.g. the left-
 * and right-handed parts of a fermion self-energy).
 */
std::complex<double> Collier::B1(B_ARGS) noexcept
{
   Bcoeff_t b{};
   B(b, p10_in, m02_in, m12_in, scl2_in);
   return b[b1];
}

std::complex<double> Collier::B00(B_ARGS) noexcept
{
   Bcoeff_t b{};
   B(b, p10_in, m02_in, m12_in, scl2_in);
   return b[b00];
}

BOOST_PP_SEQ_FOR_EACH(COLLIER_DB, (DB_ARGS), DB_SEQ)
BOOST_PP_SEQ_FOR_EACH(COLLIER_C, (C_ARGS), C_SEQ)
BOOST_PP_SEQ_FOR_EACH(COLLIER_D, (D_ARGS), D_SEQ)

void Collier::A(Acoeff_t& a, A_ARGS) noexcept
{
   const std::complex<double> m02 = m02_in;

   set_mu2_uv(scl2_in);
   get_A_impl(a.data(), &m02);
   check_error("A", {m02});
}

void Collier::B(Bcoeff_t& b, B_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;
   const decltype(b_cache)::Key key{p10.real(), m02.real(), m02.imag(),
                                    m12.real(), m12.imag(), scl2_in};

   if (const auto* cached = b_cache.find(key)) {
      b = *cached;
      return;
   }

   set_mu2_uv(scl2_in);
   get_B_impl(b.data(), &p10, &m02, &m12);
   check_error("B", {p10, m02, m12});
   b_cache.insert(key, b);
}

void Collier::DB(DBcoeff_t& db, DB_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;

   set_mu2_uv(scl2_in);
   get_DB_impl(db.data(), &p10, &m02, &m12);
   check_error("DB", {p10, m02, m12});
}

void Collier::C(Ccoeff_t& c, C_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> p21(p21_in.real(), 0.);
   const std::complex<double> p20(p20_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;
   const std::complex<double> m22 = m22_in;
   const decltype(c_cache)::Key key{
      p10.real(), p21.real(), p20.real(), m02.real(), m02.imag(),
      m12.real(), m12.imag(), m22.real(), m22.imag(), scl2_in};

   if (const auto* cached = c_cache.find(key)) {
      c = *cached;
      return;
   }

   set_mu2_uv(scl2_in);
   get_C_impl(c.data(), &p10, &p21, &p20, &m02, &m12, &m22);
   check_error("C", {p10, p21, p20, m02, m12, m22});
   c_cache.insert(key, c);
}

void Collier::C3(C3coeff_t& c, C_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> p21(p21_in.real(), 0.);
   const std::complex<double> p20(p20_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;
   const std::complex<double> m22 = m22_in;

   set_mu2_uv(scl2_in);
   get_C3_impl(c.data(), &p10, &p21, &p20, &m02, &m12, &m22);
   check_error("C3", {p10, p21, p20, m02, m12, m22});
}

void Collier::D(Dcoeff_t& d, D_ARGS) noexcept
{
   const std::complex<double> p10(p10_in.real(), 0.);
   const std::complex<double> p21(p21_in.real(), 0.);
   const std::complex<double> p32(p32_in.real(), 0.);
   const std::complex<double> p30(p30_in.real(), 0.);
   const std::complex<double> p20(p20_in.real(), 0.);
   const std::complex<double> p31(p31_in.real(), 0.);
   const std::complex<double> m02 = m02_in;
   const std::complex<double> m12 = m12_in;
   const std::complex<double> m22 = m22_in;
   const std::complex<double> m32 = m32_in;
   const decltype(d_cache)::Key key{
      p10.real(), p21.real(), p32.real(), p30.real(), p20.real(),
      p31.real(), m02.real(), m02.imag(), m12.real(), m12.imag(),
      m22.real(), m22.imag(), m32.real(), m32.imag(), scl2_in};

   if (const auto* cached = d_cache.find(key)) {
      d = *cached;
      return;
   }

   set_mu2_uv(scl2_in);
   get_D_impl(d.data(), &p10, &p21, &p32, &p30, &p20, &p31, &m02, &m12, &m22,
              &m32);
   check_error("D", {p10, p21, p32, p30, p20, p31, m02, m12, m22, m32});
   d_cache.insert(key, d);
}

} // namespace looplibrary
} // namespace flexiblesusy
