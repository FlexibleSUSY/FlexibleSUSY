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

#ifndef WRAPPERS_H
#define WRAPPERS_H

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <numeric>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <concepts>
#include <Eigen/Core>

#include "eigen_tensor.hpp"
#include "error.hpp"
#include "logger.hpp"
#include "if.hpp"
#include "sum.hpp"
#include "which.hpp"

namespace flexiblesusy {

// Constants ///////////////////////////////////////////////////////////

static constexpr double Pi             = std::numbers::pi;
static constexpr double oneOver16Pi    = 1/(16*Pi);
static constexpr double oneOver16PiSqr = 6.332573977646110963e-03;
static constexpr double oneOver4Pi     = 1/(4*Pi);
static constexpr double oneLoop        = 6.332573977646110963e-03;
static constexpr double twoLoop        = 4.010149318236068752e-05;
static constexpr double threeLoop      = 2.539456721913701978e-07;
static constexpr double fourLoop       = 1.608129755454920543e-09;
static constexpr double fiveLoop       = 1.018360064207223307e-11;
static constexpr bool   True           = true;
static constexpr double zeta2          = 1.6449340668482264; // Zeta[2]
static constexpr double zeta3          = 1.2020569031595943; // Zeta[3]
static constexpr double zeta4          = 1.0823232337111382; // Zeta[4]
static constexpr double zeta5          = 1.0369277551433699; // Zeta[5]
static constexpr double ln2            = 0.69314718055994531;
static constexpr double sqrt2          = 1.4142135623730950; // Sqrt[2]
static constexpr double oneOverSqrt2   = 0.70710678118654752; // 1/Sqrt[2]

// Abs /////////////////////////////////////////////////////////////////

inline int         Abs(int x)                              noexcept { return std::abs(x); }
inline long        Abs(long x)                             noexcept { return std::abs(x); }
inline long long   Abs(long long x)                        noexcept { return std::abs(x); }
inline float       Abs(float x)                            noexcept { return std::abs(x); }
inline double      Abs(double x)                           noexcept { return std::abs(x); }
inline long double Abs(long double x)                      noexcept { return std::abs(x); }
inline float       Abs(const std::complex<float>& x)       noexcept { return std::abs(x); }
inline double      Abs(const std::complex<double>& x)      noexcept { return std::abs(x); }
inline long double Abs(const std::complex<long double>& x) noexcept { return std::abs(x); }

template <typename Derived>
auto Abs(const Eigen::ArrayBase<Derived>& x) -> decltype(x.cwiseAbs().eval())
{
   return x.cwiseAbs();
}

template <typename Derived>
auto Abs(const Eigen::MatrixBase<Derived>& x) -> decltype(x.cwiseAbs().eval())
{
   return x.cwiseAbs();
}

// AbsSqr //////////////////////////////////////////////////////////////

inline int         AbsSqr(int x)                              noexcept { return x*x; }
inline long        AbsSqr(long x)                             noexcept { return x*x; }
inline long long   AbsSqr(long long x)                        noexcept { return x*x; }
inline float       AbsSqr(float x)                            noexcept { return x*x; }
inline double      AbsSqr(double x)                           noexcept { return x*x; }
inline long double AbsSqr(long double x)                      noexcept { return x*x; }
inline float       AbsSqr(const std::complex<float>& x)       noexcept { return std::norm(x); }
inline double      AbsSqr(const std::complex<double>& x)      noexcept { return std::norm(x); }
inline long double AbsSqr(const std::complex<long double>& x) noexcept { return std::norm(x); }

template <typename Derived>
auto AbsSqr(const Eigen::ArrayBase<Derived>& x) -> decltype(x.cwiseAbs().eval().square().eval())
{
   return x.eval().cwiseAbs().square();
}

template <typename Derived>
auto AbsSqr(const Eigen::MatrixBase<Derived>& x) -> decltype(AbsSqr(x.array()).matrix().eval())
{
   return AbsSqr(x.array()).matrix().eval();
}

// AbsSqrt /////////////////////////////////////////////////////////////

inline double AbsSqrt(double x) noexcept { return std::sqrt(std::abs(x)); }

inline double AbsSqrt(const std::complex<double>& x) noexcept { return std::sqrt(std::abs(x)); }

template <typename Derived>
auto AbsSqrt(const Eigen::ArrayBase<Derived>& x) -> decltype(x.cwiseAbs().cwiseSqrt())
{
   return x.cwiseAbs().cwiseSqrt();
}

template <typename Derived>
auto AbsSqrt(const Eigen::MatrixBase<Derived>& x) -> decltype(x.cwiseAbs().cwiseSqrt())
{
   return x.cwiseAbs().cwiseSqrt();
}

// ArcCos //////////////////////////////////////////////////////////////

inline double               ArcCos(double x)                      noexcept { return std::acos(x); }
inline std::complex<double> ArcCos(const std::complex<double>& x) noexcept { return std::acos(x); }

// ArcSin //////////////////////////////////////////////////////////////

inline double               ArcSin(double x)                      noexcept { return std::asin(x); }
inline std::complex<double> ArcSin(const std::complex<double>& x) noexcept { return std::asin(x); }

// ArcTan //////////////////////////////////////////////////////////////

inline double               ArcTan(double x)                      noexcept { return std::atan(x); }
inline std::complex<double> ArcTan(const std::complex<double>& x) noexcept { return std::atan(x); }

// Arg /////////////////////////////////////////////////////////////////

inline double Arg(double x)                      noexcept { return std::arg(x); }
inline double Arg(const std::complex<double>& x) noexcept { return std::arg(x); }

// Cbrt ////////////////////////////////////////////////////////////////

inline double Cbrt(double x) noexcept { return std::cbrt(x); }

// Conj ////////////////////////////////////////////////////////////////

inline int                       Conj(int x)                              noexcept { return x; }
inline long                      Conj(long x)                             noexcept { return x; }
inline long long                 Conj(long long x)                        noexcept { return x; }
inline float                     Conj(float x)                            noexcept { return x; }
inline double                    Conj(double x)                           noexcept { return x; }
inline long double               Conj(long double x)                      noexcept { return x; }
inline std::complex<float>       Conj(const std::complex<float>& x)       noexcept { return std::conj(x); }
inline std::complex<double>      Conj(const std::complex<double>& x)      noexcept { return std::conj(x); }
inline std::complex<long double> Conj(const std::complex<long double>& x) noexcept { return std::conj(x); }

template <typename Derived>
auto Conj(const Eigen::ArrayBase<Derived>& x) -> decltype(x.conjugate())
{
   return x.conjugate();
}

template <typename Derived>
auto Conj(const Eigen::MatrixBase<Derived>& x) -> decltype(x.conjugate())
{
   return x.conjugate();
}

#define Conjugate(x) Conj(x)

// Cube ////////////////////////////////////////////////////////////////

template <typename T>
constexpr T Cube(T a) noexcept
{
   return a * a * a;
}

// Exp /////////////////////////////////////////////////////////////////

template <typename T>
T Exp(T z) noexcept
{
   return std::exp(z);
}

// Trigonometric function //////////////////////////////////////////////

double Tan(double a) noexcept;
double Cot(double a) noexcept;
double Cos(double x) noexcept;
double Sin(double x) noexcept;
double Sec(double x) noexcept;
double Csc(double x) noexcept;

// Delta ///////////////////////////////////////////////////////////////

constexpr int Delta(int i, int j) noexcept { return i == j; }

// Flag a pre-defined problem //////////////////////////////////////////

#define FSFlagProblem(p) [&](){ (p); return 0.; }()

// Flag a pre-defined warning //////////////////////////////////////////

#define FSFlagWarning(p) [&](){ (p); return 0.; }()

// IsClose /////////////////////////////////////////////////////////////

inline bool
IsClose(double a, double b,
        double eps = std::numeric_limits<double>::epsilon()) noexcept
{
   return std::abs(a - b) < eps;
}

// IsCloseRel //////////////////////////////////////////////////////////

bool IsCloseRel(double, double, double eps = std::numeric_limits<double>::epsilon()) noexcept;

// IsFinite ////////////////////////////////////////////////////////////

inline bool IsFinite(double x) noexcept { return std::isfinite(x); }

inline bool IsFinite(const std::complex<double>& x) noexcept
{
   return std::isfinite(x.real()) && std::isfinite(x.imag());
}

template <class Derived>
bool IsFinite(const Eigen::DenseBase<Derived>& m)
{
   // workaround for intel compiler / Eigen bug that causes unexpected
   // behavior from allFinite()
   const auto nr = m.rows();
   const auto nc = m.cols();

   for (int r = 0; r < nr; r++) {
      for (int c = 0; c < nc; c++) {
         if (!std::isfinite(m(r,c))) {
            return false;
         }
      }
   }

   return true;
}

// KroneckerDelta //////////////////////////////////////////////////////

constexpr int KroneckerDelta(int i, int j) noexcept { return i == j; }

// Diag ////////////////////////////////////////////////////////////////

template <class Derived>
typename Eigen::MatrixBase<Derived>::PlainObject Diag(const Eigen::MatrixBase<Derived>& m)
{
   if (m.rows() != m.cols()) {
      throw SetupError("Diag is only defined for squared matrices");
   }

   typename Eigen::MatrixBase<Derived>::PlainObject diag(m);

   for (Eigen::Index i = 0; i < m.rows(); ++i) {
      for (Eigen::Index k = i + 1; k < m.cols(); ++k) {
         diag(i,k) = 0.0;
      }
   }

   for (Eigen::Index i = 0; i < m.rows(); ++i) {
      for (Eigen::Index k = 0; k < i; ++k) {
         diag(i,k) = 0.0;
      }
   }

   return diag;
}

// ComplexLog //////////////////////////////////////////////////////////

std::complex<double> ComplexLog(double a) noexcept;
std::complex<double> ComplexLog(const std::complex<double>& z) noexcept;

// FiniteLog ///////////////////////////////////////////////////////////

double FiniteLog(double a) noexcept;

// Hermitianize ////////////////////////////////////////////////////////

/**
 * Fills lower triangle of hermitian matrix from values
 * in upper triangle.
 *
 * @param m matrix
 */
template <typename Derived>
void Hermitianize(Eigen::PlainObjectBase<Derived>& m)
{
   if (m.rows() != m.cols()) {
      throw SetupError("Hermitianize is only defined for squared matrices");
   }

   for (Eigen::Index i = 0; i < m.rows(); ++i) {
      for (Eigen::Index k = 0; k < i; ++k) {
         m(i,k) = Conj(m(k,i));
      }
   }
}

///////////////////////// logger commands /////////////////////////

namespace {

template <typename Printer>
void PrintTo(std::stringstream& ostr, Printer&& printer)
{
   printer(ostr.str());
}

template <typename Printer, typename T0, typename... Ts>
void PrintTo(std::stringstream& ostr, Printer&& printer, T0&& v, Ts&&... vs)
{
   ostr << v;
   PrintTo(ostr, printer, std::forward<Ts>(vs)...);
}

} // anonymous namespace

/// print debug information to cerr
template<typename... Ts>
double PrintDEBUG(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { DEBUG_MSG(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

/// print error to cerr
template<typename... Ts>
double PrintERROR(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { ERROR(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

/// print error to cerr and stop program
template<typename... Ts>
double PrintFATAL(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { FATAL(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

/// print an information message
template<typename... Ts>
double PrintINFO(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { INFO(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

/// print verbose information to cerr
template<typename... Ts>
double PrintVERBOSE(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { VERBOSE_MSG(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

/// print warning to cerr
template<typename... Ts>
double PrintWARNING(Ts&&... vs)
{
   std::stringstream ss;
   PrintTo(ss, [] (const std::string& s) { WARNING(s); }, std::forward<Ts>(vs)...);
   return 0.;
}

///////////////////////// end of logger commands /////////////////////////

double Log(double a) noexcept;

// MaxRelDiff //////////////////////////////////////////////////////////

double MaxRelDiff(double, double) noexcept;

double MaxRelDiff(const std::complex<double>&, const std::complex<double>&) noexcept;

/**
 * Largest relative difference of the elements of two matrices or
 * vectors, or NaN if one of the differences is NaN (so that a
 * convergence test of the form MaxRelDiff(a,b) < eps fails).
 */
template <class Derived>
auto MaxRelDiff(const Eigen::PlainObjectBase<Derived>& a,
                const Eigen::PlainObjectBase<Derived>& b)
   -> decltype(MaxRelDiff(a.data()[0], b.data()[0]))
{
   if (a.rows() != b.rows() || a.cols() != b.cols()) {
      throw SetupError("MaxRelDiff: Matrices/Vectors have different size!");
   }

   using Scalar_t = decltype(MaxRelDiff(a.data()[0], b.data()[0]));

   Scalar_t max = 0;

   for (Eigen::Index i = 0; i < a.size(); i++) {
      const Scalar_t diff = MaxRelDiff(a.data()[i], b.data()[i]);
      if (std::isnan(diff)) {
         return diff;
      }
      max = std::max(max, diff);
   }

   return max;
}

/**
 * Largest element of a non-empty range of numbers, or NaN if one of
 * them is NaN.  (std::max_element ignores a NaN, unless it's the first
 * element.)
 */
template <class Range>
double MaxOrNaN(const Range& range) noexcept
{
   double max = -std::numeric_limits<double>::infinity();

   for (const double x : range) {
      if (std::isnan(x)) {
         return x;
      }
      max = std::max(max, x);
   }

   return max;
}

/**
 * Relative difference of two matrices or vectors in the Frobenius
 * norm, |a - b| / max(|a|, |b|), or 0 if both vanish.  Unlike
 * MaxRelDiff() it isn't sensitive to the rounding noise of entries
 * that are much smaller than the largest one (e.g. off-diagonal
 * entries of Yukawa matrices).
 */
template <class DerivedA, class DerivedB>
double RelDiffNorm(const Eigen::MatrixBase<DerivedA>& a,
                   const Eigen::MatrixBase<DerivedB>& b)
{
   if (a.rows() != b.rows() || a.cols() != b.cols()) {
      throw SetupError("RelDiffNorm: Matrices/Vectors have different size!");
   }

   const double norm = std::max(a.norm(), b.norm());

   if (norm == 0.) {
      return 0.;
   }

   return (a - b).norm() / norm;
}

// MaxAbsValue /////////////////////////////////////////////////////////

inline double MaxAbsValue(double x) noexcept { return Abs(x); }

inline double MaxAbsValue(const std::complex<double>& x) noexcept
{
   return Abs(x);
}

template <class Derived>
auto MaxAbsValue(const Eigen::MatrixBase<Derived>& x) noexcept -> decltype(x.cwiseAbs().maxCoeff())
{
   return x.cwiseAbs().maxCoeff();
}

template <class Derived>
auto MaxAbsValue(const Eigen::ArrayBase<Derived>& x) noexcept -> decltype(x.cwiseAbs().maxCoeff())
{
   return x.cwiseAbs().maxCoeff();
}

// Max /////////////////////////////////////////////////////////////////

template <typename T>
T Max(const T& t) noexcept
{
   return t;
}

template <typename T0, typename T1, typename... Ts>
std::common_type_t<T0, T1, Ts...> Max(const T0& val1, const T1& val2, const Ts&... vs) noexcept
{
   if (val2 < val1)
      return Max(val1, vs...);
   else
      return Max(val2, vs...);
}

template <typename T>
T Min(const T& t) noexcept
{
   return t;
}

template <typename T0, typename T1, typename... Ts>
std::common_type_t<T0, T1, Ts...> Min(const T0& val1, const T1& val2, const Ts&... vs) noexcept
{
   if (val2 < val1)
      return Min(val2, vs...);
   else
      return Min(val1, vs...);
}

// Sign /////////////////////////////////////////////////////////////////

constexpr int Sign(double x) noexcept { return (x >= 0.0 ? 1 : -1); }
constexpr int Sign(int x) noexcept { return (x >= 0 ? 1 : -1); }

// PolyLog /////////////////////////////////////////////////////////////

/**
 * Real part of the polylogarithm Li_n(x).  Li_n(x) is real except for
 * n >= 1 and x > 1, where the imaginary part is dropped (as by Li2, Li3
 * and Li4); use the complex overload to get it.  Poles: x = 1 for
 * n <= 1 (Li_1(1) = inf).
 */
double PolyLog(int n, double x) noexcept;

/// complex polylogarithm
std::complex<double> PolyLog(int, const std::complex<double>&) noexcept;

// Power functions /////////////////////////////////////////////////////

template <typename Base, typename Exponent>
Base Power(Base base, Exponent exp) noexcept
{
   return std::pow(base, exp);
}

template <typename Base>
constexpr Base Power2(Base b) noexcept
{
   return b * b;
}

template <typename Base>
constexpr Base Power3(Base b) noexcept
{
   return b * b * b;
}

template <typename Base>
constexpr Base Power4(Base b) noexcept
{
   return Power2(Power2(b));
}

template <typename Base>
constexpr Base Power5(Base b) noexcept
{
   return Power4(b) * b;
}

template <typename Base>
constexpr Base Power6(Base b) noexcept
{
   return Power2(Power2(b)*b);
}

template <typename Base>
constexpr Base Power7(Base b) noexcept
{
   return Power6(b) * b;
}

template <typename Base>
constexpr Base Power8(Base b) noexcept
{
   return Power2(Power4(b));
}

template <typename Base>
constexpr Base Power9(Base b) noexcept
{
   return Power8(b) * b;
}

template <typename Base>
constexpr Base Power10(Base b) noexcept
{
   return Power2(Power4(b)*b);
}

template <typename Base>
constexpr Base Power11(Base b) noexcept
{
   return Power10(b) * b;
}

template <typename Base>
constexpr Base Power12(Base b) noexcept
{
   return Power2(Power6(b));
}

template <typename T>
constexpr T Quad(T a) noexcept
{
   return Power2(Power2(a));
}

// Re //////////////////////////////////////////////////////////////////

constexpr double Re(double x) noexcept { return x; }

constexpr double Re(const std::complex<double>& x) noexcept { return x.real(); }

template<class Derived>
auto Re(const Eigen::MatrixBase<Derived>& x) noexcept -> decltype(x.real().eval())
{
   return x.real().eval();
}

// Im //////////////////////////////////////////////////////////////////

constexpr double Im(double /* x */) noexcept { return 0.; }

constexpr double Im(const std::complex<double>& x) noexcept { return x.imag(); }

template<class Derived>
auto Im(const Eigen::MatrixBase<Derived>& x) noexcept -> decltype(x.imag().eval())
{
   return x.imag().eval();
}

// Round ///////////////////////////////////////////////////////////////

constexpr int Round(double a) noexcept
{
   return static_cast<int>(a >= 0. ? a + 0.5 : a - 0.5);
}

// SignedAbsSqrt ///////////////////////////////////////////////////////

/// signed square root of absolute
double SignedAbsSqrt(double a) noexcept;

/// component-wise signed square root of absolute
template <typename Derived>
auto SignedAbsSqrt(const Eigen::ArrayBase<Derived>& a) noexcept -> typename Derived::PlainObject
{
   using Scalar = typename Derived::PlainObject::Scalar;
   return a.unaryExpr([](Scalar a) -> Scalar { return SignedAbsSqrt(a); });
}

// Sqrt ////////////////////////////////////////////////////////////////

std::floating_point auto Sqrt(std::floating_point auto a) noexcept
{
   return std::sqrt(a);
}

double Sqrt(std::integral auto a) noexcept
{
   return std::sqrt(static_cast<double>(a));
}

/// component-wise square root
template <typename Derived>
auto Sqrt(const Eigen::ArrayBase<Derived>& a) noexcept -> typename Derived::PlainObject
{
   using Scalar = typename Derived::PlainObject::Scalar;
   return a.unaryExpr([](Scalar a) -> Scalar { return Sqrt(a); });
}

// Sqr /////////////////////////////////////////////////////////////////

template <typename T>
constexpr std::complex<T> Sqr(const std::complex<T>& a) noexcept
{
   return a * a;
}

template <typename T>
requires std::is_arithmetic_v<T>
constexpr T Sqr(T a) noexcept
{
   return a * a;
}

/// component-wise square
template <typename Derived>
auto Sqr(const Eigen::ArrayBase<Derived>& a) noexcept -> typename Derived::PlainObject
{
   using Scalar = typename Derived::PlainObject::Scalar;
   return a.unaryExpr([](Scalar a) -> Scalar { return Sqr(a); });
}

/// matrix square
template <typename Derived>
auto Sqr(const Eigen::MatrixBase<Derived>& a) noexcept -> typename Derived::PlainObject
{
   return a * a;
}

// arithmetic operators for integer and complex numbers ////////////////

#define DEFINE_COMMUTATIVE_OPERATOR_COMPLEX_INT(op)                     \
   template <typename T>                                                \
   std::complex<T> operator op(const std::complex<T>& lhs, int rhs)     \
   {                                                                    \
      return lhs op static_cast<T>(rhs);                                \
   }                                                                    \
                                                                        \
   template <typename T>                                                \
   std::complex<T> operator op(int lhs, const std::complex<T>& rhs)     \
   {                                                                    \
      return static_cast<T>(lhs) op rhs;                                \
   }

DEFINE_COMMUTATIVE_OPERATOR_COMPLEX_INT(*)
DEFINE_COMMUTATIVE_OPERATOR_COMPLEX_INT(/)
DEFINE_COMMUTATIVE_OPERATOR_COMPLEX_INT(+)
DEFINE_COMMUTATIVE_OPERATOR_COMPLEX_INT(-)

/**
 * Fills lower triangle of symmetric matrix from values in upper
 * triangle.
 *
 * @param m matrix
 */
template <typename Derived>
void Symmetrize(Eigen::PlainObjectBase<Derived>& m)
{
   if (m.rows() != m.cols()) {
      throw SetupError("Symmetrize is only defined for squared matrices");
   }

   for (Eigen::Index i = 0; i < m.rows(); ++i) {
      for (Eigen::Index k = 0; k < i; ++k) {
         m(i,k) = m(k,i);
      }
   }
}

#define UNITMATRIX(rows)             Eigen::Matrix<double,rows,rows>::Identity()
#define ZEROMATRIX(rows,cols)        Eigen::Matrix<double,rows,cols>::Zero()
#define ZEROTENSOR3(d1,d2,d3)        ZeroTensor3<double,d1,d2,d3>()
#define ZEROTENSOR4(d1,d2,d3,d4)     ZeroTensor4<double,d1,d2,d3,d4>()
#define ZEROVECTOR(rows)             Eigen::Matrix<double,rows,1>::Zero()
#define ZEROARRAY(rows)              Eigen::Array<double,rows,1>::Zero()
#define UNITMATRIXCOMPLEX(rows)      Eigen::Matrix<std::complex<double>,rows,rows>::Identity()
#define ZEROMATRIXCOMPLEX(rows,cols) Eigen::Matrix<std::complex<double>,rows,cols>::Zero()
#define ZEROVECTORCOMPLEX(rows)      Eigen::Matrix<std::complex<double>,rows,1>::Zero()
#define ZEROTENSOR3COMPLEX(d1,d2,d3) ZeroTensor3<std::complex<double>,d1,d2,d3>()
#define ZEROTENSOR4COMPLEX(d1,d2,d3,d4) ZeroTensor4<std::complex<double>,d1,d2,d3,d4>()
#define ZEROARRAYCOMPLEX(rows)       Eigen::Array<std::complex<double>,rows,1>::Zero()

// MxN matrix projection operator, which projects on the (X,Y)
// component
#define PROJECTOR Proj
#define DEFINE_PROJECTOR(M,N,X,Y)                                       \
   Eigen::Matrix<double,M,N> Proj(Eigen::Matrix<double,M,N>::Zero());   \
   Proj((X)-1,(Y)-1) = 1;

inline double FSThrow(const std::string& s)
{
   throw PhysicalError(s);
   return 0.;
}

template<class Scalar, int M>
Eigen::Matrix<Scalar,M,M> ToMatrix(const Eigen::Array<Scalar,M,1>& a) noexcept
{
   return Eigen::Matrix<Scalar,M,M>(a.matrix().asDiagonal());
}

template<class Scalar, int M, int N>
Eigen::Matrix<Scalar,M,N> ToMatrix(const Eigen::Matrix<Scalar,M,N>& a) noexcept
{
   return a;
}

// ToString ////////////////////////////////////////////////////////////

std::string ToString(char);

std::string ToString(unsigned char);
std::string ToString(unsigned short);
std::string ToString(unsigned int);
std::string ToString(unsigned long);
std::string ToString(unsigned long long);

std::string ToString(signed char);
std::string ToString(signed short);
std::string ToString(signed int);
std::string ToString(signed long);
std::string ToString(signed long long);

std::string ToString(double);
std::string ToString(const std::complex<double>&);

// Total ///////////////////////////////////////////////////////////////

/// sum of all arguments
constexpr double Total(double a) noexcept { return a; }

/// sum of all arguments
constexpr std::complex<double> Total(const std::complex<double>& a) noexcept
{
   return a;
}

/// sum of elements
template <typename Derived>
auto Total(const Eigen::DenseBase<Derived>& a) noexcept -> typename Derived::Scalar
{
   return a.sum();
}

// UnitVector //////////////////////////////////////////////////////////

/// unit vector of length N into direction i
template <int N, int i, typename Scalar = double>
constexpr auto UnitVector() noexcept -> Eigen::Matrix<Scalar,N,1>
{
   return Eigen::Matrix<Scalar,N,1>::Unit(i);
}

/// unit vector of length N into direction i
template <int N, typename Scalar = double>
constexpr auto UnitVector(int i) noexcept -> Eigen::Matrix<Scalar,N,1>
{
   return Eigen::Matrix<Scalar,N,1>::Unit(i);
}

/// unit vector of length N into direction i
Eigen::VectorXd UnitVector(int N, int i) noexcept;

// MatrixProjector /////////////////////////////////////////////////////

/// matrix projector of size MxN into direction i, j
template <int M, int N, int i, int j, typename Scalar = double>
auto MatrixProjector() noexcept -> Eigen::Matrix<Scalar,M,N>
{
   Eigen::Matrix<Scalar,M,N> proj(Eigen::Matrix<Scalar,M,N>::Zero());
   proj(i,j) = 1;

   return proj;
}

/// matrix projector of size MxN into direction i, j
template <int M, int N, typename Scalar = double>
auto MatrixProjector(int i, int j) noexcept -> Eigen::Matrix<Scalar,M,N>
{
   Eigen::Matrix<Scalar,M,N> proj(Eigen::Matrix<Scalar,M,N>::Zero());
   proj(i,j) = 1;

   return proj;
}

/// unit matrix projector of size MxN into direction i, j
Eigen::MatrixXd MatrixProjector(int M, int N, int i, int j) noexcept;

// UnitStep ////////////////////////////////////////////////////////////

/// step function (0 for x < 0, 1 otherwise)
template <typename T>
constexpr int UnitStep(T x) noexcept
{
   return x < T() ? 0 : 1;
}

// ZeroSqrt ////////////////////////////////////////////////////////////

/// sqrt(x) for x >= 0; 0 for x < 0
double ZeroSqrt(double x) noexcept;

/// sqrt(x) for x >= 0; 0 for x < 0
template <typename Derived>
Derived ZeroSqrt(const Eigen::ArrayBase<Derived>& m) noexcept
{
   return m.unaryExpr([](double a){ return ZeroSqrt(a); });
}

template<typename T>
T KallenLambda(T x, T y, T z) noexcept {
   return Sqr(x-y-z) - 4*y*z;
}

} // namespace flexiblesusy

#endif
