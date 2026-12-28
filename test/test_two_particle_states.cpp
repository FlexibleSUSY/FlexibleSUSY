/**
 * Numbering of two-particle states and filling of a hermitian 2 -> 2
 * scattering matrix.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_two_particle_states

#include <boost/test/unit_test.hpp>

#include "cxx_qft/two_particle_states.hpp"

#include <Eigen/Core>

#include <complex>
#include <vector>

using flexiblesusy::cxx_diagrams::Field_pair;
using flexiblesusy::cxx_diagrams::set_scattering_block;
using flexiblesusy::cxx_diagrams::Two_particle_states;

namespace
{

struct A {
   static constexpr int numberOfGenerations = 3;
};
struct B {
   static constexpr int numberOfGenerations = 2;
};
struct C {
   static constexpr int numberOfGenerations = 1;
};

static_assert(Field_pair<A, A>::size == 6);
static_assert(Field_pair<A, B>::size == 6);
static_assert(Field_pair<B, B>::size == 3);
static_assert(Field_pair<C, A>::size == 3);
static_assert(Field_pair<C, C>::size == 1);

using States = Two_particle_states<Field_pair<A, A>, Field_pair<A, B>,
                                   Field_pair<C, A>, Field_pair<C, C>>;

static_assert(States::size == 16);
static_assert(States::offset<Field_pair<A, A>>() == 0);
static_assert(States::offset<Field_pair<A, B>>() == 6);
static_assert(States::offset<Field_pair<C, A>>() == 12);
static_assert(States::offset<Field_pair<C, C>>() == 15);

static_assert(Two_particle_states<>::size == 0);

/// each state has its own index in [0, size)
template <class Pair>
void check_numbering()
{
   std::vector<int> count(Pair::size, 0);
   Pair::for_each_state([&count](int i, int j) {
      BOOST_TEST_CONTEXT("i = " << i << ", j = " << j)
      {
         BOOST_CHECK(!Pair::identical || i <= j);
         ++count.at(Pair::index(i, j));
      }
   });
   for (const int c : count) {
      BOOST_CHECK_EQUAL(c, 1);
   }
}

/// hermitian in (in1, in2) <-> (out1, out2)
std::complex<double> diagonal_amplitude(int in1, int in2, int out1, int out2)
{
   const int in = 10 * in1 + in2;
   const int out = 10 * out1 + out2;
   return {1. + in + out, static_cast<double>(in - out)};
}

std::complex<double> amplitude(int in1, int in2, int out1, int out2)
{
   return {1. + in1 + 10. * in2, 1. + 100. * out1 + 1000. * out2};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_state_numbering)
{
   check_numbering<Field_pair<A, A>>();
   check_numbering<Field_pair<A, B>>();
   check_numbering<Field_pair<B, A>>();
   check_numbering<Field_pair<C, A>>();
   check_numbering<Field_pair<A, C>>();
   check_numbering<Field_pair<C, C>>();
}

BOOST_AUTO_TEST_CASE(test_diagonal_block)
{
   using Pair = Field_pair<A, A>;
   constexpr int offset = States::offset<Pair>();

   Eigen::MatrixXcd m = Eigen::MatrixXcd::Zero(States::size, States::size);
   set_scattering_block<States, Pair, Pair>(m, diagonal_amplitude);

   Pair::for_each_state([&m](int in1, int in2) {
      Pair::for_each_state([&m, in1, in2](int out1, int out2) {
         BOOST_CHECK_EQUAL(
            m(offset + Pair::index(in1, in2), offset + Pair::index(out1, out2)),
            diagonal_amplitude(in1, in2, out1, out2));
      });
   });

   // the rest of the matrix isn't touched
   BOOST_CHECK_EQUAL(m.rightCols(States::size - Pair::size).norm(), 0.);
   BOOST_CHECK_EQUAL(m.bottomRows(States::size - Pair::size).norm(), 0.);
}

BOOST_AUTO_TEST_CASE(test_off_diagonal_block)
{
   using In = Field_pair<A, B>;
   using Out = Field_pair<C, A>;

   Eigen::MatrixXcd m = Eigen::MatrixXcd::Zero(States::size, States::size);
   set_scattering_block<States, In, Out>(m, amplitude);

   In::for_each_state([&m](int in1, int in2) {
      Out::for_each_state([&m, in1, in2](int out1, int out2) {
         const int row = States::offset<In>() + In::index(in1, in2);
         const int col = States::offset<Out>() + Out::index(out1, out2);
         const auto expected = amplitude(in1, in2, out1, out2);
         BOOST_CHECK_EQUAL(m(row, col), expected);
         BOOST_CHECK_EQUAL(m(col, row), std::conj(expected));
      });
   });

   BOOST_CHECK_EQUAL((m.cwiseAbs().array() > 0.).count(),
                     2 * In::size * Out::size);
}
