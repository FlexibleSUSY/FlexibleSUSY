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

#ifndef LOOP_LIBRARY_COLLIER_H
#define LOOP_LIBRARY_COLLIER_H

#include "loop_library_interface.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <vector>

#define REDEFINE(R, ARGS, NAME)                                                \
   std::complex<double> NAME ARGS noexcept override;

namespace flexiblesusy
{
namespace looplibrary
{

/**
 * Remembers tensor coefficients by the arguments passed to COLLIER
 * (momenta, masses and the renormalization scale).  The generated 1-loop
 * decay amplitudes ask for the same B and C tensors many times (MSSM:
 * 80% of the B and 30% of the C calls repeat), and the self-energies
 * for the same B0, B1 and B00 (MSSM: 41% of the B0, 54% of the B1 and
 * B00 calls).  COLLIER's own global cache doesn't fit: it identifies
 * integrals by their position in a fixed sequence of calls.
 *
 * The cache is a direct-mapped table of fixed size: a new entry replaces
 * the one in its slot.  So a lookup costs a hash and one comparison, and
 * nothing is allocated after the table.  Like COLLIER itself, it isn't
 * thread-safe.
 */
template <std::size_t N, typename Coeff>
class Tensor_cache
{
public:
   using Key = std::array<double, N>;

   /// returns the cached coefficients, or nullptr
   const Coeff* find(const Key&) const noexcept;
   /// stores the coefficients; does nothing if memory can't be allocated
   void insert(const Key&, const Coeff&) noexcept;
   /// removes all entries
   void clear() noexcept;

private:
   /// number of slots, a power of 2
   static constexpr std::size_t n_slots = 2048;

   struct Slot {
      Key key{};
      Coeff coeff{};
      bool used{false};
   };

   /// allocated at the first insertion
   std::vector<Slot> slots{};

   static std::size_t slot_index(const Key&) noexcept;
};

class Collier : public Loop_library_interface
{
private:
   double current_mu2_uv;
   Tensor_cache<6, std::complex<double>> b0_cache{};
   Tensor_cache<6, Bcoeff_t> b_cache{};
   Tensor_cache<10, Ccoeff_t> c_cache{};
   Tensor_cache<15, Dcoeff_t> d_cache{};
   /// error flags of COLLIER (-1 to -10) that have been reported
   std::array<bool, 11> error_reported{};
   void initialize() noexcept;
   void set_mu2_uv(double) noexcept;
   void check_error(const char*,
                    std::initializer_list<std::complex<double>>) noexcept;

public:
   Collier() : current_mu2_uv(1.0) { initialize(); }
   BOOST_PP_SEQ_FOR_EACH(REDEFINE, (A_ARGS), A_SEQ)
   BOOST_PP_SEQ_FOR_EACH(REDEFINE, (B_ARGS), B_SEQ)
   BOOST_PP_SEQ_FOR_EACH(REDEFINE, (DB_ARGS), DB_SEQ)
   BOOST_PP_SEQ_FOR_EACH(REDEFINE, (C_ARGS), C_SEQ)
   BOOST_PP_SEQ_FOR_EACH(REDEFINE, (D_ARGS), D_SEQ)
   void A(Acoeff_t&, A_ARGS) noexcept override;
   void B(Bcoeff_t&, B_ARGS) noexcept override;
   void DB(DBcoeff_t&, DB_ARGS) noexcept override;
   void C(Ccoeff_t&, C_ARGS) noexcept override;
   void C3(C3coeff_t&, C_ARGS) noexcept override;
   void D(Dcoeff_t&, D_ARGS) noexcept override;
   bool set_delta_uv(double delta) noexcept override;
   ~Collier() noexcept override{};
};
} // namespace looplibrary
} // namespace flexiblesusy

#endif // LOOP_LIBRARY_COLLIER_H
