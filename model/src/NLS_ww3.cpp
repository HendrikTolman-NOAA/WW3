/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NLS_ww3.cpp
 * @brief Implementation of the high-frequency filter based on the nonlinear
 * interactions of an unresolved quadruplet (NLS) for WAVEWATCH IV (WW4).
 * @details Translation of W3SNLS (with the embedded routine EXPAND) and
 * INSNLS of w3snlsmd.F90 (declarations in NLS_ww3.h). The Fortran routines
 * W3SNLS and INSNLS are wrappers of the C interfaces.
 *
 * Method: the interactions are computed for a quadruplet that is too small
 * to be resolved by the spectral grid (sigma_1 = sigma_2 = sigma,
 * sigma_3,4 = (1 +/- lambda) sigma with lambda = a34 (XFR - 1), and the
 * directions of components 3 and 4 offset by b3 and b4 directional
 * increments). The spectral densities of components 3 and 4 are linear
 * interpolations of the grid point and its neighbors in frequency and
 * direction, so that the source term reduces to a five-point stencil with
 * the weights of INSNLS (a table for 100 relative depths k d from 0.25 to
 * 10). Two mirror images of the quadruplet are used. The interactions are
 * multiplied with a frequency filter exp(-c1 / (sigma / (c2 sigma_p))**c3),
 * with the peak frequency sigma_p from the 1-D spectrum, the frequency at
 * which the phase speed is the wind speed, or the deep water value for weak
 * winds. The time integration is embedded: the change of each quadruplet in
 * one time step is limited to the fraction CNLSFM of the spectrum, so that
 * for large time steps or strong interactions the scheme reduces to a filter.
 * The routine returns the source term SNL and/or the filtered spectrum AA.
 *
 * Input and output spectrum: A(k,theta) is the wave action density spectrum
 * used internally by WW3, in Fortran order (1-D index ith + nth * ik, both
 * 0-based). SNL and AA have the same layout.
 *
 * Changes from the Fortran code:
 * - The wavenumbers and group velocities of the two extra frequencies NFR+1
 *   and NFR+2 are computed by the Fortran wrapper with WAVNU1 of W3DISPMD and
 *   passed in, so that the dispersion relation of W3SNLS stays with W3DISPMD
 *   (as for NL3). INSNLS uses WAVNU2, which is translated here as a local
 *   function (as in NL3_ww3.cpp; only the wavenumber, for EPS = 1E-6 and
 *   NMAX = 25; the convergence flag is not used by INSNLS).
 * - The work arrays are zero at the start, instead of undefined. The
 *   undefined values of the Fortran code (the expanded spectrum divided by
 *   the wavenumber below the first frequency, and the interactions of the
 *   frequency NFR+2) only enter results that are set to zero or not used,
 *   so this does not change the results.
 * - The interactions of the frequencies at or below IFRMN2 are not computed,
 *   as the Fortran code sets them to zero before they are used.
 * - The filtered spectrum is computed from the copy of A in the expanded
 *   spectrum. The Fortran code reads A after writing other elements of AA,
 *   which works because W3SRCE passes the same array for A and AA and each
 *   element of A is read before the same element of AA is written.
 * - The S and T switch code (subroutine tracing, the test output of the T,
 *   T1 and T2 switches, and the STOP after the first call with the T switch)
 *   is removed.
 * - If the work arrays cannot be allocated, the C interface returns an error
 *   code; the Fortran wrapper writes a message and stops.
 * - INSNLS: the error message for a34, b3 or b4 out of range is written by
 *   the Fortran wrapper with the original format, from the values returned.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug (tested): the angles of components 3 and 4 are computed
 *   with the law of cosines in single precision, which loses its accuracy
 *   for small offsets. For a34 below about 0.02, the argument of ACOS
 *   exceeds 1 for some relative depths, so that b3, b4 and the weights are
 *   NaN; NaN passes the range check of INSNLS. a34 = 0 is accepted by
 *   ww3_grid (A34 is limited to 0 to ABMAX) and gives MC = 2 a34 + b3 + b4 =
 *   0, by which the limiter of the time integration divides. In both cases
 *   the interactions are NaN, and the filtered spectrum is set to zero by
 *   MAX(0., ...) at the affected frequencies (in the unit test, most of the
 *   active part of the spectrum for a34 = 0). The default a34 = 0.05 is not
 *   affected.
 * - Possible bug: if the filter is not below 1E-10 down to the first
 *   frequency (IFRMIN = 1), the interactions of the quadruplets of the first
 *   frequency are computed (from the undefined expanded spectrum below the
 *   first frequency) and then set to zero, so that the first frequency only
 *   receives the contributions of the quadruplets of the second frequency.
 *   For IFRMIN > 1, the frequencies from IFRMIN up are active.
 * - Possible bug (Fortran wrapper, tested): with the ST4 switch, INSNLS
 *   used NKD = 1300 of W3GDATMD (the dimension of the ST4 dissipation
 *   tables, through USE W3GDATMD without ONLY) instead of NKD = 100 of
 *   W3SNLSMD, as INSNL3 of NL3. The table then has 1300 relative depths from
 *   kd = 0.25 to 10, but W3SNLS limits the index to 100, so that kd is at
 *   most about 0.3 and the weights of shallow water are used for all
 *   depths. The wrapper keeps this to keep the results unchanged.
 * - The source term SNL is not requested anywhere in WW3 (W3SRCE only uses
 *   the filtered spectrum AA); it is converted and tested in a unit test.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**CNLSC3) are evaluated with std::pow in
 * single precision (powf), x**2 as x * x and the constant integer powers with
 * the multiplications of gfortran (x**4 = (x * x) * (x * x) and x**8 =
 * ((x * x) * (x * x)) * ((x * x) * (x * x))). TPI**9 is passed in as the
 * Fortran parameter, as gfortran evaluates it at compile time. SUM is a
 * sequential loop, NINT is std::lround and SIGN is std::copysign. MAX and
 * MIN are std::max and std::min with the operands in the order of the
 * Fortran code. For NaN arguments the result of MAX and MIN is not defined
 * by gfortran and depends on the generated code; MAX(0., x) of the filtered
 * spectrum gives zero for a NaN x in W3SNLS (tested), as std::max(0.0F, x). The
 * order of the operations follows the Fortran expressions. gfortran evaluates
 * SITMIN and SITMAX of INSNLS at compile time, as their arguments are
 * parameters; the C++ code evaluates them at run time, which gives the same
 * values (tested).
 *
 * References:
 * - Tolman, H. L., 2008: A mosaic approach to wind wave modeling. Ocean
 *   Modelling, 25, 35-47 (for the approach of the unresolved quadruplet
 *   filter as introduced in the research version of WAVEWATCH III).
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section NLS.
 *
 * @copyright © 2026 National Weather Service, National Oceanic and Atmospheric
 * Administration. WAVEWATCH IV (TM) and WW4 (TM) are trademarks of the National
 * Weather Service.
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3snlsmd.F90
 * (W3SNLS, EXPAND, INSNLS) by H. L. Tolman, and WAVNU2 of w3dispmd.F90.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */

// Local
#include "NLS_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_nls {

namespace {

/// Relative accuracy of the dispersion relation in INSNLS (WAVNU2 EPS).
constexpr float kDispersionAccuracy = 1.0E-6F;
/// Largest number of iterations of the dispersion relation (WAVNU2 NMAX).
constexpr int kDispersionIterations = 25;
/// Limit on k h above which WAVNU2 uses the deep water derivative.
constexpr float kDeepLimit = 25.0F;
/// Number of weights per relative depth in SNSST.
constexpr int kWeights = 6;
/// Value of the frequency filter below which the frequencies are inactive.
constexpr float kFilterMinimum = 1.0E-10F;
/// Lower limit of the spectrum and of the change in the limiter.
constexpr float kLimiterMinimum = 1.0E-10F;
/// Lower limit of the denominator of the parabolic fit of the peak.
constexpr float kDenominatorMinimum = 1.0E-15F;
/// Lower limit of the wind speed for weak winds.
constexpr float kWindMinimum = 0.01F;

// --- wavnu2 -----------------------------------------------------------------
/**
 * @brief Wavenumber from the dispersion relation with Newton iterations
 * (WAVNU2 of w3dispmd.F90).
 * @details Translation of the wavenumber of WAVNU2 for the arguments used by
 * INSNLS (EPS = 1E-6, NMAX = 25), as in NL3_ww3.cpp. The group velocity and
 * the convergence flag are not computed, as INSNLS does not use them.
 * @param w Radian frequency.
 * @param h Water depth.
 * @param grav Acceleration of gravity.
 * @return The wavenumber.
 */
float wavnu2(const float w, const float h, const float grav) noexcept {
  float kold = 0.0F;
  const float w0 = std::abs(w);
  // 1st approach
  float k = 0.0F;
  if (w0 < std::sqrt(grav / h)) {
    k = w0 / std::sqrt(grav * h);
  } else {
    k = (w0 * w0) / grav;
  }
  // Refinement
  for (int i = 1; i <= kDispersionIterations; ++i) {
    const float dif = std::abs(k - kold);
    const float rdif = (k != 0.0F) ? dif / k : 0.0F;
    if (dif < kDispersionAccuracy && rdif < kDispersionAccuracy) {
      break;
    }
    kold = k;
    const float f = ((grav * kold) * std::tanh(kold * h)) - (w0 * w0);
    float fd = 0.0F;
    if (kold * h > kDeepLimit) {
      fd = grav * std::tanh(kold * h);
    } else {
      const float c = std::cosh(kold * h);
      fd = (grav * std::tanh(kold * h)) + (((grav * kold) * h) / (c * c));
    }
    k = kold - (f / fd);
  }
  return w < 0.0F ? -k : k;
}

// --- spectral_index ---------------------------------------------------------
/**
 * @brief 1-D index of A(ith, ifr) in Fortran order.
 * @param ith The direction index (1 to NTH).
 * @param ifr The frequency index (1 to NFR).
 * @param nth Number of directions.
 * @return The 0-based index.
 */
std::size_t spectral_index(const int ith, const int ifr,
                           const int nth) noexcept {
  return static_cast<std::size_t>(ith - 1) +
         (static_cast<std::size_t>(nth) * static_cast<std::size_t>(ifr - 1));
}

// --- Series -----------------------------------------------------------------
/**
 * @brief One-dimensional array with the one-based index of the Fortran code.
 * @tparam T Type of the values.
 */
template <typename T> class Series {
public:
  /**
   * @brief Series of a value.
   * @param size Number of values (indices 1 to size, and 0).
   * @param value The initial value.
   */
  Series(const int size, const T value)
      : data_(static_cast<std::size_t>(size) + 1U, value) {}

  /**
   * @brief Value with a one-based index.
   * @param index The index (0 to size).
   * @return Reference to the value.
   */
  [[nodiscard]] T &operator()(const int index) noexcept {
    return data_[static_cast<std::size_t>(index)];
  }

  /**
   * @brief Value with a one-based index.
   * @param index The index (0 to size).
   * @return The value.
   */
  [[nodiscard]] T operator()(const int index) const noexcept {
    return data_[static_cast<std::size_t>(index)];
  }

private:
  std::vector<T> data_; ///< The values.
};

// --- Expanded ---------------------------------------------------------------
/**
 * @brief Expanded spectral array with the 1-D index ISPX of the Fortran code
 * (NSPL = -NTHX to NSPH = NFRX NTHX - 1).
 * @details Element (ith, ifr) with ith = 0 to NTH+1 and ifr = 0 to NFR+2 has
 * the index (ifr - 1) NTHX + ith, with NTHX = NTH + 2.
 */
class Expanded {
public:
  /**
   * @brief Array of zeros.
   * @param nth Number of directions.
   * @param nfr Number of frequencies.
   */
  Expanded(const int nth, const int nfr)
      : nthx_(nth + 2), data_(static_cast<std::size_t>(nfr + 3) *
                                  static_cast<std::size_t>(nth + 2),
                              0.0F) {}

  /**
   * @brief Value at a 1-D index.
   * @param ispx The index ISPX.
   * @return Reference to the value.
   */
  [[nodiscard]] float &operator()(const int ispx) noexcept {
    const int k = ispx + nthx_;
    return data_[static_cast<std::size_t>(k)];
  }

  /**
   * @brief Value at a 1-D index.
   * @param ispx The index ISPX.
   * @return The value.
   */
  [[nodiscard]] float operator()(const int ispx) const noexcept {
    const int k = ispx + nthx_;
    return data_[static_cast<std::size_t>(k)];
  }

  /**
   * @brief The 1-D index of a direction and a frequency.
   * @param ith The direction index (0 to NTH+1).
   * @param ifr The frequency index (0 to NFR+2).
   * @return ISPX.
   */
  [[nodiscard]] int index(const int ith, const int ifr) const noexcept {
    return ((ifr - 1) * nthx_) + ith;
  }

private:
  int nthx_;                ///< NTHX = NTH + 2.
  std::vector<float> data_; ///< The values.
};

// --- weight -----------------------------------------------------------------
/**
 * @brief Weight of the table SNSST(j, ikd).
 * @param snsst The table.
 * @param j The weight (1 to 6).
 * @param ikd The relative depth (1 to NKD).
 * @return The weight.
 */
float weight(const std::span<const float> snsst, const int j,
             const int ikd) noexcept {
  const int k = (j - 1) + (kWeights * (ikd - 1));
  return snsst[static_cast<std::size_t>(k)];
}

// --- Frequencies ------------------------------------------------------------
/**
 * @brief Frequencies, wavenumbers and group velocities of the expanded
 * frequency range 1 to NFR+2 (section 1.a of W3SNLS).
 */
struct Frequencies {
  Series<float> xsi; ///< Radian frequencies (XSI).
  Series<float> xwn; ///< Wavenumbers (XWN).
  Series<float> xcg; ///< Group velocities (XCG).
};

// --- expanded_frequencies ---------------------------------------------------
/**
 * @brief The expanded frequency range.
 * @param sig Radian frequencies.
 * @param cg Group velocities.
 * @param wn Wavenumbers.
 * @param extended_wn Wavenumbers of NFR+1 and NFR+2.
 * @param extended_cg Group velocities of NFR+1 and NFR+2.
 * @param grid Settings.
 * @return The frequencies.
 */
Frequencies expanded_frequencies(const std::span<const float> sig,
                                 const std::span<const float> cg,
                                 const std::span<const float> wn,
                                 const std::span<const float> extended_wn,
                                 const std::span<const float> extended_cg,
                                 const NlsGrid &grid) {
  const int nfr = grid.nfr;
  Frequencies x{
      .xsi = Series<float>(nfr + 2, 0.0F),
      .xwn = Series<float>(nfr + 2, 0.0F),
      .xcg = Series<float>(nfr + 2, 0.0F),
  };
  for (int ifr = 1; ifr <= nfr; ++ifr) {
    const auto i = static_cast<std::size_t>(ifr - 1);
    x.xsi(ifr) = sig[i];
    x.xwn(ifr) = wn[i];
    x.xcg(ifr) = cg[i];
  }
  x.xsi(nfr + 1) = x.xsi(nfr) * grid.xfr;
  x.xsi(nfr + 2) = x.xsi(nfr + 1) * grid.xfr;
  for (int j = 1; j <= 2; ++j) {
    const auto i = static_cast<std::size_t>(j - 1);
    x.xwn(nfr + j) = extended_wn[i];
    x.xcg(nfr + j) = extended_cg[i];
  }
  return x;
}

// --- Spectra ----------------------------------------------------------------
/**
 * @brief The expanded spectrum (UN) and the expanded spectrum divided by the
 * wavenumber (UP) of EXPAND (section 1.b of W3SNLS).
 */
struct Spectra {
  Expanded up; ///< Spectrum divided by the wavenumber (PSPC).
  Expanded un; ///< Spectrum (SPEC).
};

// --- expand -----------------------------------------------------------------
/**
 * @brief Expanded spectrum for the indirect addressing (EXPAND): the
 * frequencies NFR+1 and NFR+2 with the tail factor FACHFA, and the
 * directions 0 and NTH+1 from NTH and 1.
 * @param a Action density A(ith, ik).
 * @param x The expanded frequencies.
 * @param grid Settings.
 * @return UP and UN.
 */
Spectra expand(const std::span<const float> a, const Frequencies &x,
               const NlsGrid &grid) {
  const int nfr = grid.nfr;
  const int nth = grid.nth;
  Spectra s{.up = Expanded(nth, nfr), .un = Expanded(nth, nfr)};
  Expanded &spec = s.un;
  for (int ifr = 1; ifr <= nfr; ++ifr) {
    for (int ith = 1; ith <= nth; ++ith) {
      spec(spec.index(ith, ifr)) = a[spectral_index(ith, ifr, nth)];
    }
  }
  for (int ith = 1; ith <= nth; ++ith) {
    spec(spec.index(ith, nfr + 1)) = spec(spec.index(ith, nfr)) * grid.fachfa;
  }
  for (int ith = 1; ith <= nth; ++ith) {
    spec(spec.index(ith, nfr + 2)) =
        spec(spec.index(ith, nfr + 1)) * grid.fachfa;
  }
  for (int ifr = 1; ifr <= nfr + 2; ++ifr) {
    spec(spec.index(nth + 1, ifr)) = spec(spec.index(1, ifr));
    spec(spec.index(0, ifr)) = spec(spec.index(nth, ifr));
  }
  // Row 0 of PSPC is not set in the Fortran code; it is zero here
  for (int ifr = 1; ifr <= nfr + 2; ++ifr) {
    for (int ith = 0; ith <= nth + 1; ++ith) {
      const int i = spec.index(ith, ifr);
      s.up(i) = spec(i) / x.xwn(ifr);
    }
  }
  return s;
}

// --- row_sum ----------------------------------------------------------------
/**
 * @brief SUM(A(:,IFR)), sequential.
 * @param a Action density A(ith, ik).
 * @param ifr The frequency index.
 * @param nth Number of directions.
 * @return The sum over the directions.
 */
float row_sum(const std::span<const float> a, const int ifr,
              const int nth) noexcept {
  float sum = 0.0F;
  for (int ith = 1; ith <= nth; ++ith) {
    sum = sum + a[spectral_index(ith, ifr, nth)];
  }
  return sum;
}

// --- peak_of_parabola -------------------------------------------------------
/**
 * @brief Peak frequency of the parabola through the 1-D spectrum at three
 * frequencies (section 1.c.4 of W3SNLS).
 * @param e1 The 1-D spectrum.
 * @param x The expanded frequencies.
 * @param ifr Frequency below the peak.
 * @param xfr Frequency increment factor.
 * @return The radian peak frequency.
 */
float peak_of_parabola(const Series<float> &e1, const Frequencies &x,
                       const int ifr, const float xfr) noexcept {
  const float xl = (1.0F / xfr) - 1.0F;
  const float xh = xfr - 1.0F;
  const float el = e1(ifr) - e1(ifr + 1);
  const float eh = e1(ifr + 2) - e1(ifr + 1);
  const float denom = (xl * eh) - (xh * el);
  return x.xsi(ifr + 1) *
         (1.0F + ((0.5F * (((xl * xl) * eh) - ((xh * xh) * el))) /
                  std::copysign(std::max(std::abs(denom), kDenominatorMinimum),
                                denom)));
}

// --- peak_frequency ---------------------------------------------------------
/**
 * @brief The relevant radian peak frequency SIGP (section 1.c of W3SNLS).
 * @details For a wind slower than the phase speed of the highest frequency,
 * the deep water frequency of the wind speed. Otherwise, from the highest
 * frequency down, the frequency at which the phase speed is the wind speed,
 * or the first peak of the 1-D spectrum, whichever comes first. If neither
 * is found, twice the highest frequency for a zero spectrum, or the lowest
 * frequency.
 * @param a Action density A(ith, ik).
 * @param x The expanded frequencies.
 * @param grid Settings and constants.
 * @param uabs Wind speed.
 * @return SIGP.
 */
float peak_frequency(const std::span<const float> a, const Frequencies &x,
                     const NlsGrid &grid, const float uabs) {
  const int nfr = grid.nfr;
  const int nth = grid.nth;
  // 1.c.1 Wind too weak
  if (uabs < x.xsi(nfr) / x.xwn(nfr)) {
    return grid.grav / std::max(kWindMinimum, uabs);
  }
  // 1.c.2 1-D spectrum
  Series<float> e1(nfr + 2, 0.0F);
  const float sum_nfr = row_sum(a, nfr, nth);
  e1(nfr + 2) = ((((sum_nfr * (grid.fachfa * grid.fachfa)) * x.xsi(nfr + 2)) /
                  x.xcg(nfr + 2)) *
                 grid.tpi) *
                grid.dth;
  e1(nfr + 1) = ((((sum_nfr * grid.fachfa) * x.xsi(nfr + 1)) / x.xcg(nfr + 1)) *
                 grid.tpi) *
                grid.dth;
  for (int ifr = nfr; ifr >= 1; --ifr) {
    e1(ifr) = (((row_sum(a, ifr, nth) * x.xsi(ifr)) / x.xcg(ifr)) * grid.tpi) *
              grid.dth;
    if (uabs < x.xsi(ifr) / x.xwn(ifr)) {
      // 1.c.3 Reached the frequency at which the phase speed is the wind
      const float cp = x.xsi(ifr) / x.xwn(ifr);
      const float cm = x.xsi(ifr + 1) / x.xwn(ifr + 1);
      return ((x.xsi(ifr) * (uabs - cm)) / (cp - cm)) +
             ((x.xsi(ifr + 1) * (cp - uabs)) / (cp - cm));
    }
    if (e1(ifr) < e1(ifr + 1)) {
      // 1.c.4 Reached the first peak
      return peak_of_parabola(e1, x, ifr, grid.xfr);
    }
  }
  // 1.c.5 Nothing found: no energy, or the peak at the lowest frequency
  if (e1(1) == 0.0F) {
    return 2.0F * x.xsi(nfr);
  }
  return x.xsi(1);
}

// --- Filter -----------------------------------------------------------------
/**
 * @brief Frequency filter, factors and relative depths (section 1.d of
 * W3SNLS).
 */
struct Filter {
  Series<float> filtfp; ///< Frequency filter (FILTFP).
  Series<float> fprop;  ///< Factor of the interactions (FPROP).
  Series<int> jkd;      ///< Index of the relative depth (JKD).
  int ifrmin;           ///< Lowest frequency of the interactions (IFRMIN).
  int ifrmn2;           ///< Lowest frequency of the results (IFRMN2).
};

// --- depth_index ------------------------------------------------------------
/**
 * @brief Index of the relative depth in the table for a frequency.
 * @param xsi Radian frequency.
 * @param grid Settings and constants.
 * @param depth Water depth.
 * @param xsitln Logarithm of XSIT.
 * @return The index (1 to NKD).
 */
int depth_index(const float xsi, const NlsGrid &grid, const float depth,
                const float xsitln) noexcept {
  const float sit = xsi * std::sqrt(depth / grid.grav);
  const int ikd = 1 + static_cast<int>(std::lround(
                          (std::log(sit) - std::log(grid.sitmin)) / xsitln));
  return std::max(1, std::min(ikd, grid.nkd));
}

// --- frequency_filter -------------------------------------------------------
/**
 * @brief The frequency filter, the factors of the interactions and the
 * indices of the relative depths, from the highest frequency down to the
 * first frequency where the filter is below 1E-10.
 * @param x The expanded frequencies.
 * @param sigp The radian peak frequency.
 * @param grid Settings and constants.
 * @param depth Water depth.
 * @return The filter.
 */
Filter frequency_filter(const Frequencies &x, const float sigp,
                        const NlsGrid &grid, const float depth) {
  const int nfr = grid.nfr;
  Filter f{
      .filtfp = Series<float>(nfr + 2, 0.0F),
      .fprop = Series<float>(nfr + 2, 0.0F),
      .jkd = Series<int>(nfr + 2, 1),
      .ifrmin = 1,
      .ifrmn2 = 1,
  };
  const float xsitln = std::log(grid.xsit);
  for (int ifr = nfr + 2; ifr >= 1; --ifr) {
    f.filtfp(ifr) =
        std::exp(-grid.cnlsc1 /
                 std::pow(x.xsi(ifr) / (grid.cnlsc2 * sigp), grid.cnlsc3));
    const float wn2 = x.xwn(ifr) * x.xwn(ifr);
    const float wn4 = wn2 * wn2;
    const float xsi2 = x.xsi(ifr) * x.xsi(ifr);
    f.fprop(ifr) =
        (((((f.filtfp(ifr) * grid.cnlsc) * (wn4 * wn4)) * (xsi2 * xsi2)) /
          grid.tpi9) /
         x.xcg(ifr));
    f.jkd(ifr) = depth_index(x.xsi(ifr), grid, depth, xsitln);
    if (f.filtfp(ifr) < kFilterMinimum) {
      f.ifrmin = ifr;
      break;
    }
  }
  f.ifrmn2 = std::max(1, f.ifrmin - 1);
  f.jkd(f.ifrmn2) = depth_index(x.xsi(f.ifrmn2), grid, depth, xsitln);
  return f;
}

// --- Interactions -----------------------------------------------------------
/**
 * @brief Interactions of the two mirror images of the quadruplet (DS1, DS2)
 * and their limited changes in a time step (DA1, DA2) (section 2 of W3SNLS).
 */
struct Interactions {
  Expanded ds1; ///< Interactions of the first image (DS1).
  Expanded ds2; ///< Interactions of the second image (DS2).
  Expanded da1; ///< Limited change of the first image (DA1).
  Expanded da2; ///< Limited change of the second image (DA2).
};

// --- interactions -----------------------------------------------------------
/**
 * @brief The interactions for the frequencies above IFRMN2 up to NFR+1.
 * @param s The expanded spectra.
 * @param f The filter.
 * @param snsst The table of INSNLS.
 * @param grid Settings and constants.
 * @param dt Time step.
 * @return The interactions (zero for the other frequencies).
 */
Interactions interactions(const Spectra &s, const Filter &f,
                          const std::span<const float> snsst,
                          const NlsGrid &grid, const float dt) {
  const int nth = grid.nth;
  const int nfr = grid.nfr;
  const int nthx = nth + 2;
  Interactions q{
      .ds1 = Expanded(nth, nfr),
      .ds2 = Expanded(nth, nfr),
      .da1 = Expanded(nth, nfr),
      .da2 = Expanded(nth, nfr),
  };
  const Expanded &up = s.up;
  for (int ifr = f.ifrmn2 + 1; ifr <= nfr + 1; ++ifr) {
    const int ikd = f.jkd(ifr);
    const float mc = weight(snsst, 1, ikd);
    const float f3a = weight(snsst, 2, ikd);
    const float f3b = weight(snsst, 3, ikd);
    const float f3c = weight(snsst, 4, ikd);
    const float f4a = weight(snsst, 5, ikd);
    const float f4b = weight(snsst, 6, ikd);
    const float f4c = f3c;
    for (int ith = 1; ith <= nth; ++ith) {
      const int i = up.index(ith, ifr);
      const float f00 = up(i);
      const float f31 =
          ((up(i) * f3a) + (up(i + 1) * f3b)) + (up(i + nthx) * f3c);
      const float f41 =
          ((up(i) * f4a) + (up(i - 1) * f4b)) + (up(i - nthx) * f4c);
      const float f32 =
          ((up(i) * f3a) + (up(i - 1) * f3b)) + (up(i + nthx) * f3c);
      const float f42 =
          ((up(i) * f4a) + (up(i + 1) * f4b)) + (up(i - nthx) * f4c);
      q.ds1(i) = f.fprop(ifr) *
                 (((f00 * f00) * (f31 + f41)) - (((2.0F * f00) * f31) * f41));
      q.ds2(i) = f.fprop(ifr) *
                 (((f00 * f00) * (f32 + f42)) - (((2.0F * f00) * f32) * f42));
      const float aux11 = dt * q.ds1(i);
      const float aux21 = dt * q.ds2(i);
      const float auxb =
          (((grid.cnlsfm * f.filtfp(ifr)) *
            std::max(kLimiterMinimum, s.un(i))) /
           std::max(kLimiterMinimum, std::abs(aux11) + std::abs(aux21))) /
          mc;
      const float aux12 = auxb * std::abs(aux11);
      const float aux22 = auxb * std::abs(aux21);
      // Crude but cheaper limiter
      q.da1(i) = std::max(-aux12, std::min(aux11, aux12));
      q.da2(i) = std::max(-aux22, std::min(aux21, aux22));
    }
  }
  return q;
}

// --- Stencil ----------------------------------------------------------------
/**
 * @brief The two images and their sum, with the directions 0 and NTH+1, as
 * input of the five-point stencil (sections 3.b and 4.b of W3SNLS).
 */
struct Stencil {
  Expanded d1; ///< First image (DS1 or DA1).
  Expanded d2; ///< Second image (DS2 or DA2).
  Expanded d3; ///< Sum of the images (DS3 or DA3).
};

// --- complete ---------------------------------------------------------------
/**
 * @brief Completes the images with the directions 0 and NTH+1, and their sum,
 * for the frequencies above IFRMN2.
 * @param d1 First image.
 * @param d2 Second image.
 * @param ifrmn2 IFRMN2.
 * @param grid Settings.
 * @return The completed images.
 */
Stencil complete(const Expanded &d1, const Expanded &d2, const int ifrmn2,
                 const NlsGrid &grid) {
  const int nth = grid.nth;
  const int nfr = grid.nfr;
  Stencil st{.d1 = d1, .d2 = d2, .d3 = Expanded(nth, nfr)};
  for (int ifr = ifrmn2 + 1; ifr <= nfr + 2; ++ifr) {
    st.d1(st.d1.index(nth + 1, ifr)) = st.d1(st.d1.index(1, ifr));
    st.d1(st.d1.index(0, ifr)) = st.d1(st.d1.index(nth, ifr));
    st.d2(st.d2.index(nth + 1, ifr)) = st.d2(st.d2.index(1, ifr));
    st.d2(st.d2.index(0, ifr)) = st.d2(st.d2.index(nth, ifr));
  }
  for (int ifr = ifrmn2 + 1; ifr <= nfr + 2; ++ifr) {
    for (int ith = 0; ith <= nth + 1; ++ith) {
      const int i = st.d3.index(ith, ifr);
      st.d3(i) = st.d1(i) + st.d2(i);
    }
  }
  return st;
}

// --- Weights ----------------------------------------------------------------
/**
 * @brief Weights of the five-point stencil of a frequency.
 */
struct Weights {
  float fc1; ///< Weight of the grid point (-MC).
  float fc2; ///< Weight of the neighbors in frequency (a34).
  float fc3; ///< Weight of the neighbors in direction (b3).
  float fc4; ///< Weight of the neighbors in direction (b4).
};

// --- stencil_weights --------------------------------------------------------
/**
 * @brief The weights of the stencil for a relative depth.
 * @param snsst The table of INSNLS.
 * @param ikd The index of the relative depth.
 * @return The weights.
 */
Weights stencil_weights(const std::span<const float> snsst,
                        const int ikd) noexcept {
  return Weights{
      .fc1 = -weight(snsst, 1, ikd),
      .fc2 = weight(snsst, 4, ikd),
      .fc3 = weight(snsst, 3, ikd),
      .fc4 = weight(snsst, 6, ikd),
  };
}

// --- Terms ------------------------------------------------------------------
/**
 * @brief The four terms of the five-point stencil at a grid point.
 */
struct Terms {
  float first;  ///< FC1 D3.
  float second; ///< FC2 (D3(-NTHX) + D3(+NTHX)).
  float third;  ///< FC3 (D1(-1) + D2(+1)).
  float fourth; ///< FC4 (D1(+1) + D2(-1)).
};

// --- terms ------------------------------------------------------------------
/**
 * @brief The terms of the five-point stencil at a grid point.
 * @param st The completed images.
 * @param w The weights.
 * @param i The 1-D index ISPX.
 * @param nthx NTH + 2.
 * @return The terms, to be added from left to right as in the Fortran code.
 */
Terms terms(const Stencil &st, const Weights &w, const int i,
            const int nthx) noexcept {
  return Terms{
      .first = w.fc1 * st.d3(i),
      .second = w.fc2 * (st.d3(i - nthx) + st.d3(i + nthx)),
      .third = w.fc3 * (st.d1(i - 1) + st.d2(i + 1)),
      .fourth = w.fc4 * (st.d1(i + 1) + st.d2(i - 1)),
  };
}

// --- source_term ------------------------------------------------------------
/**
 * @brief The source term SNL from the interactions (section 3 of W3SNLS).
 * @param q The interactions.
 * @param f The filter.
 * @param snsst The table of INSNLS.
 * @param grid Settings.
 * @param[out] snl The source term.
 */
void source_term(const Interactions &q, const Filter &f,
                 const std::span<const float> snsst, const NlsGrid &grid,
                 const std::span<float> snl) {
  const int nth = grid.nth;
  const int nthx = nth + 2;
  const Stencil st = complete(q.ds1, q.ds2, f.ifrmn2, grid);
  for (int ifr = 1; ifr <= f.ifrmn2 - 1; ++ifr) {
    for (int ith = 1; ith <= nth; ++ith) {
      snl[spectral_index(ith, ifr, nth)] = 0.0F;
    }
  }
  for (int ifr = f.ifrmn2; ifr <= grid.nfr; ++ifr) {
    const Weights w = stencil_weights(snsst, f.jkd(ifr));
    for (int ith = 1; ith <= nth; ++ith) {
      const Terms t = terms(st, w, st.d3.index(ith, ifr), nthx);
      // FC1 * DS3 + FC2 * (...) + FC3 * (...) + FC4 * (...)
      snl[spectral_index(ith, ifr, nth)] =
          ((t.first + t.second) + t.third) + t.fourth;
    }
  }
}

// --- filtered_spectrum ------------------------------------------------------
/**
 * @brief The filtered spectrum AA from the limited changes (section 4 of
 * W3SNLS).
 * @param q The interactions.
 * @param s The expanded spectra (UN holds A).
 * @param f The filter.
 * @param snsst The table of INSNLS.
 * @param grid Settings.
 * @param[out] aa The filtered spectrum.
 */
void filtered_spectrum(const Interactions &q, const Spectra &s, const Filter &f,
                       const std::span<const float> snsst, const NlsGrid &grid,
                       const std::span<float> aa) {
  const int nth = grid.nth;
  const int nthx = nth + 2;
  const Stencil st = complete(q.da1, q.da2, f.ifrmn2, grid);
  for (int ifr = 1; ifr <= f.ifrmn2 - 1; ++ifr) {
    for (int ith = 1; ith <= nth; ++ith) {
      aa[spectral_index(ith, ifr, nth)] = s.un(s.un.index(ith, ifr));
    }
  }
  for (int ifr = f.ifrmn2; ifr <= grid.nfr; ++ifr) {
    const Weights w = stencil_weights(snsst, f.jkd(ifr));
    for (int ith = 1; ith <= nth; ++ith) {
      const int i = st.d3.index(ith, ifr);
      const Terms t = terms(st, w, i, nthx);
      // MAX(0., A + FC1 * DA3 + FC2 * (...) + FC3 * (...) + FC4 * (...))
      const float sum = (((s.un(i) + t.first) + t.second) + t.third) + t.fourth;
      aa[spectral_index(ith, ifr, nth)] = std::max(0.0F, sum);
    }
  }
}

} // namespace

// --- compute_insnls ---------------------------------------------------------
/**
 * @brief Table of the weights of the unresolved quadruplet for the relative
 * depths (INSNLS).
 * @details For NKD nondimensional radian frequencies sigma (d / g)^(1/2) from
 * SITMIN to SITMAX (relative depths KDMIN to KDMAX), at a depth of 1 m: the
 * wavenumbers of sigma and (1 +/- a34 (XFR - 1)) sigma (WAVNU2), the angles of
 * components 3 and 4 with the sum vector 2 k, and their ratios b3 and b4 to
 * the directional increment. The weights are SNSST = (2 a34 + b3 + b4,
 * 1 - a34 - b3, b3, a34, 1 - a34 - b4, b4).
 * @param setup Settings of the table.
 * @param[out] snsst The table SNSST(6, NKD).
 * @param[out] info SITMIN and XSIT, and the values of the error message.
 * @return 0, or kParameterOutOfRange (with the values of the relative depth
 * in info; the table is complete up to the previous relative depth).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSNLS (w3snlsmd.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
int compute_insnls(const NlsSetup &setup, const std::span<float> snsst,
                   NlsTableInfo &info) noexcept {
  // 1.a Relative depths
  const float depth = 1.0F;
  const float sitmin = std::sqrt(setup.kdmin * std::tanh(setup.kdmin));
  const float sitmax = std::sqrt(setup.kdmax * std::tanh(setup.kdmax));
  const float xsit =
      std::pow(sitmax / sitmin, 1.0F / static_cast<float>(setup.nkd - 1));
  info = NlsTableInfo{
      .sitmin = sitmin,
      .xsit = xsit,
      .a34 = 0.0F,
      .b3 = 0.0F,
      .b4 = 0.0F,
  };
  // 1.b Quadruplet
  const float a34 = setup.a34;
  const float off = (setup.xfr - 1.0F) * a34;
  // 2. Data base of the quadruplets
  float s0 = (sitmin * std::sqrt(setup.grav / depth)) / xsit;
  for (int ikd = 1; ikd <= setup.nkd; ++ikd) {
    s0 = s0 * xsit;
    const float s3 = (1.0F + off) * s0;
    const float s4 = (1.0F - off) * s0;
    const float wn0 = wavnu2(s0, depth, setup.grav);
    const float wn3 = wavnu2(s3, depth, setup.grav);
    const float wn4 = wavnu2(s4, depth, setup.grav);
    // 2.c Offset angles
    const float wn12 = 2.0F * wn0;
    const float dt3 = std::acos((((wn3 * wn3) + (wn12 * wn12)) - (wn4 * wn4)) /
                                ((2.0F * wn12) * wn3));
    const float dt4 = std::acos((((wn4 * wn4) + (wn12 * wn12)) - (wn3 * wn3)) /
                                ((2.0F * wn12) * wn4));
    const float b3 = dt3 / setup.dth;
    const float b4 = dt4 / setup.dth;
    if (a34 > setup.abmax || b3 > setup.abmax || b4 > setup.abmax ||
        a34 < 0.0F || b3 < 0.0F || b4 < 0.0F) {
      info.a34 = a34;
      info.b3 = b3;
      info.b4 = b4;
      return kParameterOutOfRange;
    }
    // 2.d Weights
    const int first = kWeights * (ikd - 1);
    const auto base = static_cast<std::size_t>(first);
    snsst[base] = ((2.0F * a34) + b3) + b4;
    snsst[base + 1U] = (1.0F - a34) - b3;
    snsst[base + 2U] = b3;
    snsst[base + 3U] = a34;
    snsst[base + 4U] = (1.0F - a34) - b4;
    snsst[base + 5U] = b4;
  }
  return 0;
}

// --- compute_w3snls ---------------------------------------------------------
/**
 * @brief Nonlinear high-frequency filter of an unresolved quadruplet
 * (W3SNLS).
 * @details (1) The expanded frequencies and spectra, the peak frequency and
 * the frequency filter, (2) the interactions of the two images of the
 * quadruplet and their limited changes, (3) the source term and (4) the
 * filtered spectrum with the five-point stencil, see the file description.
 * @param a Action density A(ith, ik).
 * @param cg Group velocities.
 * @param wn Wavenumbers.
 * @param extended_wn Wavenumbers of the frequencies NFR+1 and NFR+2.
 * @param extended_cg Group velocities of the frequencies NFR+1 and NFR+2.
 * @param snsst The table of INSNLS.
 * @param sig Radian frequencies SIG(1:NK).
 * @param grid Settings and constants.
 * @param input Depth, wind speed, time step and the requested results.
 * @param[out] snl Source term (set if input.want_snl is nonzero).
 * @param[out] aa Filtered spectrum (set if input.want_aa is nonzero).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SNLS and EXPAND (w3snlsmd.F90)
 * by H. L. Tolman.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
void compute_w3snls(const std::span<const float> a,
                    const std::span<const float> cg,
                    const std::span<const float> wn,
                    const std::span<const float> extended_wn,
                    const std::span<const float> extended_cg,
                    const std::span<const float> snsst,
                    const std::span<const float> sig, const NlsGrid &grid,
                    const NlsInput &input, const std::span<float> snl,
                    const std::span<float> aa) {
  // 1. Initializations
  const Frequencies x =
      expanded_frequencies(sig, cg, wn, extended_wn, extended_cg, grid);
  const Spectra s = expand(a, x, grid);
  const float sigp = peak_frequency(a, x, grid, input.uabs);
  const Filter f = frequency_filter(x, sigp, grid, input.depth);
  // 2. Base interactions
  const Interactions q = interactions(s, f, snsst, grid, input.dt);
  // 3. Source term
  if (input.want_snl != 0) {
    source_term(q, f, snsst, grid, snl);
  }
  // 4. Filtered spectrum
  if (input.want_aa != 0) {
    filtered_spectrum(q, s, f, snsst, grid, aa);
  }
}

} // namespace ww4_nls

// Layout of the structures shared with the BIND(C) types of w3snlsmd.F90
static_assert(std::is_standard_layout_v<NlsSetup>);
static_assert(std::is_standard_layout_v<NlsTableInfo>);
static_assert(std::is_standard_layout_v<NlsGrid>);
static_assert(std::is_standard_layout_v<NlsInput>);
static_assert(sizeof(NlsSetup) == sizeof(int) + (7 * sizeof(float)));
static_assert(sizeof(NlsTableInfo) == 5 * sizeof(float));
static_assert(sizeof(NlsGrid) == (3 * sizeof(int)) + (13 * sizeof(float)));
static_assert(sizeof(NlsInput) == (2 * sizeof(int)) + (3 * sizeof(float)));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- insnls_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_nls::compute_insnls.
 * @details Bound in w3snlsmd.F90 as BIND(C, name="insnls_cpp").
 * @param SETUP Settings of the table (NLS_SETUP).
 * @param[out] SNSST The table SNSST(6, NKD).
 * @param[out] INFO SITMIN, XSIT and the values of the error message.
 * @return 0, or 1001 if a34, b3 or b4 is out of range.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
int insnls_cpp(const NlsSetup *const SETUP, float *const SNSST,
               NlsTableInfo *const INFO) noexcept {
  const auto size = 6U * static_cast<std::size_t>(SETUP->nkd);
  return ww4_nls::compute_insnls(*SETUP, std::span<float>(SNSST, size), *INFO);
}

// --- w3snls_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_nls::compute_w3snls.
 * @details Bound in w3snlsmd.F90 as BIND(C, name="w3snls_cpp").
 * @param A Action density (NTH * NFR).
 * @param CG Group velocities (NFR).
 * @param WN Wavenumbers (NFR).
 * @param XWN Wavenumbers of the frequencies NFR+1 and NFR+2.
 * @param XCG Group velocities of the frequencies NFR+1 and NFR+2.
 * @param SNSST The table SNSST(6, NKD).
 * @param SIG Radian frequencies (NFR).
 * @param GRID Settings and constants (NLS_GRID).
 * @param INPUT Depth, wind speed, time step and requests (NLS_IN).
 * @param[out] SNL Source term (NTH * NFR).
 * @param[out] AA Filtered spectrum (NTH * NFR).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
int w3snls_cpp(const float *const A, const float *const CG,
               const float *const WN, const float *const XWN,
               const float *const XCG, const float *const SNSST,
               const float *const SIG, const NlsGrid *const GRID,
               const NlsInput *const INPUT, float *const SNL,
               float *const AA) noexcept {
  const NlsGrid &grid = *GRID;
  const auto nfr = static_cast<std::size_t>(grid.nfr);
  const auto nspec = static_cast<std::size_t>(grid.nth) * nfr;
  const auto ntab = 6U * static_cast<std::size_t>(grid.nkd);
  try {
    ww4_nls::compute_w3snls(
        std::span<const float>(A, nspec), std::span<const float>(CG, nfr),
        std::span<const float>(WN, nfr), std::span<const float>(XWN, 2),
        std::span<const float>(XCG, 2), std::span<const float>(SNSST, ntab),
        std::span<const float>(SIG, nfr), grid, *INPUT,
        std::span<float>(SNL, nspec), std::span<float>(AA, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
