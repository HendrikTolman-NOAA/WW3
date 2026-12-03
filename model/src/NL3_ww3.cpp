/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL3_ww3.cpp
 * @brief Implementation of the single-point Generalized Multiple DIA (GMD,
 * NL3) source term routine and its initialization for WAVEWATCH IV (WW4).
 * @details Translation of W3SNL3 with its embedded routines EXPAND and
 * EXPND2, and of INSNL3 with its embedded functions MINLAM and MAXLAM and
 * the dispersion relation WAVNU2 of w3dispmd.F90, of w3snl3md.F90
 * (declarations in NL3_ww3.h). The possible bugs that are kept are also
 * marked with a "Possible bug" comment at the corresponding lines below and
 * in w3snl3md.F90.
 *
 * Generalized Multiple DIA (Tolman, 2013): the Discrete Interaction
 * Approximation (DIA, Hasselmann et al., 1985) with several representative
 * quadruplets of a generalized layout (lambda, mu, Delta theta), for
 * arbitrary depths. Each quadruplet has a proportionality constant C_d for
 * the deep water scaling and C_s for the shallow water scaling. The outer
 * loop is over the quadruplet realizations (two for the traditional layout,
 * four for the extended layout). For each realization, the contributions are
 * first computed for the entire spectral space (with the spectral densities
 * at the quadruplet components interpolated from the expanded pseudo
 * spectrum), and then combined into the interactions and the diagonal term.
 * The layout of the quadruplets for each relative depth is given by lookup
 * tables (QST1 to QST6) for NKD relative depths, computed by INSNL3. The
 * spectral space is expanded to lower and higher frequencies (NFRMIN to
 * NFRMAX) and directionally (NTHMAX extra directions on each side) for
 * relative addressing.
 *
 * Initialization (INSNL3): the tables are computed for a depth of 1 m and
 * NKD nondimensional radian frequencies sigma (d / g)^(1/2) from SITMIN to
 * SITMAX (relative depths KDMIN to KDMAX), with the dispersion relation
 * solved with Newton iterations (WAVNU2). For each relative depth and
 * quadruplet realization, QST1 to QST3 give the offsets, interpolation
 * weights, scaling factors and constants for the spectral densities at the
 * quadruplet components (section 2), and QST4 to QST6 the offsets and
 * weights for combining the contributions into the interactions and the
 * diagonal term (section 3). The dimensions of the expanded spectral space
 * follow from the largest offsets. The arrays stay in the Fortran data
 * structure of each grid (MPARS(IGRID)%SNLPS): INSNL3 calls
 * insnl3_sizes_cpp for the checks and the dimensions, allocates the arrays
 * and calls insnl3_cpp to fill them. The error messages are written by
 * INSNL3 with the formats of the Fortran code.
 *
 * Input and output spectrum: the routine takes the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). Internally the pseudo spectrum
 * 2 pi N sigma / c_g is used. The source term and the diagonal term are
 * returned on the same grid; the source term in action density form.
 *
 * Changes from the Fortran code of W3SNL3:
 * - The wavenumbers and group velocities of the extended frequencies
 *   (NFR+1 to NFRMAX) are computed by the Fortran wrapper with WAVNU1 (or
 *   WAVNU3 with the PDLIB switch) of W3DISPMD and passed in, so that the
 *   dispersion relation stays with W3DISPMD.
 * - The S switch code (subroutine tracing) is removed, as for the other
 *   converted source terms; W3SNL3 had no test output.
 * - The work arrays are zero at the start, instead of undefined. All values
 *   are set before they are used, so this does not change the results.
 * - If the work arrays cannot be allocated, the source term and the
 *   diagonal term are set to zero (the automatic arrays of the Fortran code
 *   would stop the program).
 * - With no quadruplet realizations (NQA = 0, not possible with the checks
 *   of INSNL3), the frequency range of section 5 was undefined; it is 1 to
 *   NFR here.
 *
 * Changes from the Fortran code of INSNL3:
 * - Sections 1 and 2 are computed twice, by insnl3_sizes_cpp for the
 *   dimensions and by insnl3_cpp for the tables, so that no state is kept
 *   in C++ between the two calls (as for INSNL1 in NL1_ww3.cpp). The cost
 *   is small, as for the initialization of the other source terms.
 * - The S and T switch code (subroutine tracing, test output of the T, T1,
 *   T2 and T3 switches) is removed, as for the other converted source
 *   terms.
 * - The dispersion relation of the reference frequency at the start of
 *   section 3.a is not computed, as its results are not used.
 * - WAVNU2 of W3DISPMD is translated as a local function (only the
 *   arguments used here: EPS = 1e-6, NMAX = 25); the convergence flag is
 *   not computed, as INSNL3 does not use it.
 * - An exception (allocation failure of the work arrays) gives the error
 *   code 1, for which INSNL3 writes a message and stops the program, as
 *   the failure of an ALLOCATE of the Fortran code.
 * - The directional offsets JTH and JTH1 of section 3, of which only the
 *   entry of the current component is used, are zero at the start of each
 *   relative depth instead of keeping the values of section 2 and of the
 *   previous depth. This does not change the results.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug (tested): with the ST4 switch, INSNL3 used NKD = 1300 of
 *   W3GDATMD (the dimension of the ST4 dissipation tables, use associated
 *   through USE W3GDATMD without ONLY, which hides NKD = 275 of
 *   W3SNL3MD) instead of NKD = 275. The tables then have 1300 relative
 *   depths and XSIT is computed for 1300 depths, while W3SNL3 limits the
 *   index of the relative depth to NKD = 275. With the default KDMIN and
 *   KDMAX, entry 275 corresponds to kd = 0.075, so that for nearly all
 *   wave components the quadruplet layout of very shallow water is used,
 *   and the deep water layout is never used. Without the ST4 switch both
 *   routines use NKD = 275. The Fortran code passes the same NKD as before
 *   (setup.nkd), so that the results do not change; all regression tests
 *   with NL3 use ST4.
 * - The convergence of WAVNU2 is not checked by INSNL3 (IERR is not used).
 *   With 25 Newton iterations this has no effect in practice.
 * - The check of LAMMAX and DELTHM (error 1000) tests two parameters of
 *   the module, so it can never fail; the traditional layout is checked
 *   against 0.5 instead of LAMMAX.
 * - Possible bug: the conversion of the source term back to action density
 *   (section 5) uses the frequency range IF2MIN to IF2MAX of the last
 *   quadruplet realization only. With several quadruplets with different
 *   ranges (for example a quadruplet with deep water scaling only, C_s = 0,
 *   after one with shallow water scaling), the contributions of the other
 *   quadruplets at lower frequencies are not converted. For the default
 *   single quadruplet (and in the regression tests) this has no effect,
 *   since the other frequencies have no contributions.
 * - Possible bug: EXPND2 is called with the same array as input and output
 *   (EXPND2(DSB(1:NTH*NFRCUT), DSB)), which the Fortran standard does not
 *   allow; it works because EXPND2 first copies the input. The C++ code
 *   copies the input explicitly.
 * - The results depend on the PDLIB switch, which selects WAVNU3 instead of
 *   WAVNU1 for the extended frequencies.
 * - Possible bug (reproducibility, tested): the results of the Fortran code
 *   depend on the vectorization by the compiler. gfortran vectorizes the
 *   loop of the scaling functions SCALE1 and SCALE2 (section 1.c) in blocks
 *   of frequencies (4 with the default flags on x86-64), and uses for these
 *   blocks the vector powf of glibc (libmvec, _ZGVbN4vv_powf), which differs
 *   from the scalar powf in the last bit; the remaining frequencies use the
 *   scalar powf. The results therefore change with the compiler version and
 *   flags (for example -march) and with NFRCUT. The C++ code uses the scalar
 *   powf for all frequencies: it is bitwise identical to the Fortran code
 *   compiled without vectorization (-fno-tree-vectorize), and differs from
 *   the vectorized Fortran code at round-off level (largest difference
 *   about 6e-7 of the largest value of the source term in the tests).
 *
 * Indices: the spectral indices have the values of the Fortran code (1-based
 * frequencies IFR and directions ITH; 1-D indices from NSPMIN), to keep the
 * translation easy to compare with w3snl3md.F90. The 1-D index of direction
 * ith and frequency ifr is ith + (ifr - 1) * nth in the model spectral space
 * and ith + (ifr - 1) * nthexp in the expanded spectral space.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**y) are evaluated with std::pow in single
 * precision (powf), constant integer powers with the multiplications of
 * gfortran (x**2 = x * x, x**4 = (x * x) * (x * x), x**11 with the chain of
 * eleventh_power), variable integer powers with the repeated squaring of
 * __powisf2 of libgcc (integer_power), NINT with std::lround, SIGN(1., x)
 * with std::copysign and INT with truncation. The order of all operations
 * follows the Fortran expressions. The scalar powf is used for all
 * frequencies, as the Fortran code without vectorization (see the possible
 * bug on the vector powf above). gfortran evaluates SITMIN and SITMAX
 * (and ATAN(1.) of MINLAM and MAXLAM) at compile time, as their arguments
 * are parameters; the C++ code evaluates them at run time, which gives the
 * same values (tested).
 *
 * References:
 * - Hasselmann, S., K. Hasselmann, J. H. Allender and T. P. Barnett, 1985:
 *   Computations and parameterizations of the nonlinear energy transfer in
 *   a gravity-wave spectrum. Part II: Parameterizations of the nonlinear
 *   energy transfer for application in wave models. J. Phys. Oceanogr., 15,
 *   1378-1391.
 * - Tolman, H. L., 2004: Inverse modeling of Discrete Interaction
 *   Approximations for nonlinear interactions in wind waves. Ocean
 *   Modelling, 6, 405-422.
 * - Tolman, H. L. and V. M. Krasnopolsky, 2004: Nonlinear interactions in
 *   practical wind wave models. 8th International Workshop on Wave
 *   Hindcasting and Forecasting, JCOMM Tech. Rep. 29, WMO/TD-No. 1319,
 *   Paper E1.
 * - Tolman, H. L., 2009: Practical nonlinear interaction algorithms. 11th
 *   International Workshop on Wave Hindcasting and Forecasting & Coastal
 *   Hazards Symposium, JCOMM Tech. Rep. 52, WMO/TD-No. 1533, Paper J2.
 * - Tolman, H. L., 2010: Optimum Discrete Interaction Approximations for
 *   wind waves. Part 4: Parameter optimization. NOAA/NWS/NCEP/MMAB Tech.
 *   Note 288, 175 pp.
 * - Tolman, H. L., 2010: A genetic optimization package for the Generalized
 *   Multiple DIA in WAVEWATCH III. NOAA/NWS/NCEP/MMAB Tech. Note 289, 21 pp.
 * - Tolman, H. L., 2011: On the impact of nonlinear interaction
 *   parameterizations in practical wave models. 12th International Workshop
 *   on Wave Hindcasting and Forecasting & 3rd Coastal Hazards Symposium,
 *   Paper I15, 10 pp.
 * - Tolman, H. L., 2013: A Generalized Multiple Discrete Interaction
 *   Approximation for resonant four-wave nonlinear interactions in wind wave
 *   models with arbitrary depth. Ocean Modelling, 70, 11-24.
 * - Tolman, H. L. and R. W. Grumbine, 2013: Holistic genetic optimization of
 *   a Generalized Multiple Discrete Interaction Approximation for wind waves.
 *   Ocean Modelling, 70, 25-37.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section NL3.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3snl3md.F90
 * (W3SNL3, EXPAND, EXPND2, INSNL3, MINLAM, MAXLAM) and w3dispmd.F90 (WAVNU2)
 * by Hendrik L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

// Local
#include "NL3_ww3.h"

// System
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_nl3 {

/// Number of offsets and weights per quadruplet realization (QST1, QST4).
constexpr std::size_t kNumOffsets = 16;
/// Number of factors per quadruplet realization (QST3).
constexpr std::size_t kNumFactors = 6;

namespace {

/// Offsets and weights per quadruplet component.
constexpr std::size_t kPerComponent = 4;
/// Exponent offset of the deep scaling, 4 + SNLMSC and 4 - SNLMSC.
constexpr float kDeepPower = 4.0F;
/// Exponent offset of the deep scaling of sigma, 13 - 2 SNLMSC.
constexpr float kSigmaPower = 13.0F;

// --- eleventh_power ---------------------------------------------------------
/**
 * @brief Eleventh power of a value, with the multiplication chain of gfortran.
 * @details The chain gfortran uses for the constant exponent in x**11 is
 * x**11 = x**6 * x**5, x**6 = x**3 * x**3, x**5 = x**3 * x**2 and
 * x**3 = x**2 * x (as in NL1_ww3.cpp). The chain defines the rounding, so it
 * must not be changed.
 * @param value The value x.
 * @return The eleventh power x**11.
 */
constexpr float eleventh_power(const float value) noexcept {
  const float power2 = value * value;
  const float power3 = power2 * value;
  const float power5 = power3 * power2;
  const float power6 = power3 * power3;
  return power6 * power5;
}

// --- nint -------------------------------------------------------------------
/**
 * @brief Fortran NINT of a real value (rounding half away from zero).
 * @param value The value.
 * @return The nearest integer.
 */
int nint(const float value) noexcept {
  return static_cast<int>(std::lround(value));
}

// --- ExpandedArray ----------------------------------------------------------
/**
 * @brief Work array with the 1-D indices of the Fortran code (from first).
 */
class ExpandedArray {
public:
  /**
   * @brief Zero array for the 1-D indices first to last.
   * @param first First index.
   * @param last Last index.
   */
  ExpandedArray(const int first, const int last)
      : first_(first),
        values_(static_cast<std::size_t>(last - first + 1), 0.0F) {}

  /**
   * @brief Element at a 1-D index of the Fortran code.
   * @param index The index.
   * @return Reference to the element.
   */
  [[nodiscard]] float &operator[](const int index) noexcept {
    return values_[static_cast<std::size_t>(index - first_)];
  }

  /**
   * @brief Element at a 1-D index of the Fortran code.
   * @param index The index.
   * @return The element.
   */
  [[nodiscard]] float operator[](const int index) const noexcept {
    return values_[static_cast<std::size_t>(index - first_)];
  }

private:
  int first_;                 ///< First index.
  std::vector<float> values_; ///< The values.
};

// --- expanded_index ---------------------------------------------------------
/**
 * @brief 1-D index in the expanded spectral space.
 * @param ith Direction (1-NTHMAX to NTH+NTHMAX).
 * @param ifr Frequency (NFRMIN to NFRMAX).
 * @param nthexp Directions of the expanded space.
 * @return The index ith + (ifr - 1) * nthexp.
 */
constexpr int expanded_index(const int ith, const int ifr,
                             const int nthexp) noexcept {
  return ith + ((ifr - 1) * nthexp);
}

// --- table_entry ------------------------------------------------------------
/**
 * @brief Entries of a lookup table for one realization and relative depth.
 * @tparam T Type of the entries.
 * @param table The table (n, NQA, NKD) in Fortran order.
 * @param n Number of entries per realization.
 * @param iqa Realization (1-based).
 * @param ikd Relative depth (1-based).
 * @param nqa Number of realizations.
 * @return View of the n entries (LQST1 = QST1(:,IQA,IKD), ...).
 */
template <typename T>
std::span<const T> table_entry(const std::span<const T> table,
                               const std::size_t n, const int iqa,
                               const int ikd, const int nqa) noexcept {
  const std::size_t start =
      n * (static_cast<std::size_t>(iqa - 1) +
           (static_cast<std::size_t>(nqa) * static_cast<std::size_t>(ikd - 1)));
  return table.subspan(start, n);
}

// --- expand_spectrum --------------------------------------------------------
/**
 * @brief Expanded pseudo spectrum (EXPAND).
 * @details SPEC = 2 pi A sigma / c_g on the model grid, zero below the
 * lowest frequency, a parametric tail (factor FACHFE) above the highest
 * frequency, and the directions wrapped around (NTHMAX on each side).
 * @param action_density Action density A(ith, ifr).
 * @param group_velocity Group velocities of the expanded frequencies.
 * @param grid Dimensions and settings.
 * @param xsi Expanded radian frequencies.
 * @param[out] spec The expanded pseudo spectrum (zero on entry).
 */
void expand_spectrum(const std::span<const float> action_density,
                     const std::span<const float> group_velocity,
                     const Nl3Grid &grid, const std::span<const float> xsi,
                     ExpandedArray &spec) {
  const int nth = grid.nth;
  const int nthexp = grid.nthexp;
  // SPEC(:,NFRMIN:0) = 0 (zero on entry)
  // SPEC(1:NTH,1:NFR) = A * TPI, then * XSI(IFR) / XCG(IFR)
  for (int ifr = 1; ifr <= grid.nfr; ++ifr) {
    const auto k = static_cast<std::size_t>(ifr - 1);
    for (int ith = 1; ith <= nth; ++ith) {
      const auto is = static_cast<std::size_t>(ith - 1) +
                      (static_cast<std::size_t>(nth) * k);
      const float value = action_density[is] * grid.tpi;
      spec[expanded_index(ith, ifr, nthexp)] =
          value * xsi[k] / group_velocity[k];
    }
  }
  // parametric tail
  for (int ifr = grid.nfr + 1; ifr <= grid.nfrmax; ++ifr) {
    for (int ith = 1; ith <= nth; ++ith) {
      spec[expanded_index(ith, ifr, nthexp)] =
          spec[expanded_index(ith, ifr - 1, nthexp)] * grid.fachfe;
    }
  }
  // wrap the directions, in the order of the Fortran loop
  for (int ith = 1; ith <= grid.nthmax; ++ith) {
    for (int ifr = 1; ifr <= grid.nfrmax; ++ifr) {
      spec[expanded_index(nth + ith, ifr, nthexp)] =
          spec[expanded_index(ith, ifr, nthexp)];
    }
    for (int ifr = 1; ifr <= grid.nfrmax; ++ifr) {
      spec[expanded_index(1 - ith, ifr, nthexp)] =
          spec[expanded_index(nth + 1 - ith, ifr, nthexp)];
    }
  }
}

// --- expand_contributions ---------------------------------------------------
/**
 * @brief Expansion of contributions "in place" (EXPND2).
 * @details The contributions in the model spectral space (1-D indices 1 to
 * NTH*NFRCUT) are copied into the expanded spectral space of the same array,
 * which is zero below the lowest frequency, with the directions wrapped.
 * Possible bug (kept): the Fortran code passes the same array as input and
 * output (EXPND2(DSB(1:NTH*NFRCUT), DSB)); EXPND2 copies the input first
 * (TEMP), as done here.
 * @param grid Dimensions.
 * @param[in,out] values The array (NSPMIN to NSPMX2).
 */
void expand_contributions(const Nl3Grid &grid, ExpandedArray &values) {
  const int nth = grid.nth;
  const int nthexp = grid.nthexp;
  const int nfrcut = grid.nfrcut;
  // TEMP = ARIN
  std::vector<float> temp(static_cast<std::size_t>(nth) *
                          static_cast<std::size_t>(nfrcut));
  for (std::size_t is = 0; is < temp.size(); ++is) {
    temp[is] = values[static_cast<int>(is) + 1];
  }
  // AROUT(:,NFRMIN:0) = 0
  for (int ifr = grid.nfrmin; ifr <= 0; ++ifr) {
    for (int ith = 1 - grid.nthmax; ith <= nth + grid.nthmax; ++ith) {
      values[expanded_index(ith, ifr, nthexp)] = 0.0F;
    }
  }
  // AROUT(1:NTH,1:NFRCUT) = TEMP
  for (int ifr = 1; ifr <= nfrcut; ++ifr) {
    for (int ith = 1; ith <= nth; ++ith) {
      values[expanded_index(ith, ifr, nthexp)] =
          temp[static_cast<std::size_t>(ith - 1) +
               (static_cast<std::size_t>(ifr - 1) *
                static_cast<std::size_t>(nth))];
    }
  }
  // wrap the directions, in the order of the Fortran loop
  for (int ith = 1; ith <= grid.nthmax; ++ith) {
    for (int ifr = 1; ifr <= nfrcut; ++ifr) {
      values[expanded_index(nth + ith, ifr, nthexp)] =
          values[expanded_index(ith, ifr, nthexp)];
    }
    for (int ifr = 1; ifr <= nfrcut; ++ifr) {
      values[expanded_index(1 - ith, ifr, nthexp)] =
          values[expanded_index(nth + 1 - ith, ifr, nthexp)];
    }
  }
}

// --- Contributions ----------------------------------------------------------
/**
 * @brief Contributions of one realization: interactions and diagonal parts.
 */
struct Contributions {
  ExpandedArray dsb; ///< Interaction contributions (DSB).
  ExpandedArray dd1; ///< Diagonal contributions of component 1 (DD1).
  ExpandedArray dd2; ///< Diagonal contributions of component 2 (DD2).
  ExpandedArray dd3; ///< Diagonal contributions of component 3 (DD3).
  ExpandedArray dd4; ///< Diagonal contributions of component 4 (DD4).
};

// --- FrequencyRanges --------------------------------------------------------
/**
 * @brief Frequency ranges of a realization (section 3.a).
 */
struct FrequencyRanges {
  bool skip = false; ///< The realization does not contribute (CYCLE).
  int if1min = 1;    ///< First frequency of the contributions (IF1MIN).
  int if1max = 1;    ///< Last frequency of the contributions (IF1MAX).
  int if2min = 1;    ///< First frequency of the combination (IF2MIN).
  int if2max = 1;    ///< Last frequency of the combination (IF2MAX).
};

// --- zero_compact -----------------------------------------------------------
/**
 * @brief Sets the 1-D indices first to last of all contributions to zero.
 * @param first First index.
 * @param last Last index.
 * @param[in,out] c The contributions.
 */
void zero_compact(const int first, const int last, Contributions &c) {
  for (int is = first; is <= last; ++is) {
    c.dsb[is] = 0.0F;
  }
  for (int is = first; is <= last; ++is) {
    c.dd1[is] = 0.0F;
  }
  for (int is = first; is <= last; ++is) {
    c.dd2[is] = 0.0F;
  }
  for (int is = first; is <= last; ++is) {
    c.dd3[is] = 0.0F;
  }
  for (int is = first; is <= last; ++is) {
    c.dd4[is] = 0.0F;
  }
}

// --- frequency_ranges -------------------------------------------------------
/**
 * @brief Frequency ranges of a realization, and the zero contributions
 * outside the range (section 3.a).
 * @details Realizations with only deep water scaling (C_s = 0) contribute
 * above the frequency of SNLSFD, those with only shallow water scaling (C_d =
 * 0) below the frequency of SNLSFS.
 * @param grid Dimensions and settings.
 * @param tables Lookup tables.
 * @param iqa Realization.
 * @param depth Water depth.
 * @param[in,out] c The contributions.
 * @return The ranges.
 */
FrequencyRanges frequency_ranges(const Nl3Grid &grid, const Nl3Tables &tables,
                                 const int iqa, const float depth,
                                 Contributions &c) {
  const std::span<const float> fact =
      table_entry(tables.qst3, kNumFactors, iqa, 1, grid.nqa);
  const float aux1 = fact[4];
  const float aux2 = fact[5];
  FrequencyRanges r{
      .skip = false,
      .if1min = 1,
      .if1max = grid.nfrcut,
      .if2min = 1,
      .if2max = grid.nfr,
  };
  if (aux1 <= 0.0F && aux2 <= 0.0F) {
    r.skip = true;
  } else if (aux2 <= 0.0F) {
    const float sit = grid.snlsfd * std::sqrt(grid.grav / depth);
    const int ifr = nint(grid.facti2 + (grid.facti1 * std::log(sit)));
    if (ifr > grid.nfr) {
      r.skip = true;
    } else if (ifr > 1) {
      r.if1min = std::max(1, ifr);
      r.if2min = std::max(1, r.if1min + grid.nfrmin);
      zero_compact(1, (r.if1min - 1) * grid.nth, c);
    }
  } else if (aux1 <= 0.0F) {
    const float sit = grid.snlsfs * std::sqrt(grid.grav / depth);
    const int ifr = nint(grid.facti2 + (grid.facti1 * std::log(sit)));
    if (ifr < 1) {
      r.skip = true;
    } else if (ifr < grid.nfrcut) {
      r.if1max = std::min(grid.nfrcut, ifr);
      zero_compact((r.if1max * grid.nth) + 1, grid.nfrcut * grid.nth, c);
    }
  }
  return r;
}

// --- component_density ------------------------------------------------------
/**
 * @brief Spectral density at a quadruplet component (FQ1 to FQ4).
 * @param ue Expanded pseudo spectrum.
 * @param ispx 1-D index in the expanded space.
 * @param offsets Offsets LQST1.
 * @param weights Weights LQST2.
 * @param component Component (0 to 3).
 * @param factor Normalization factor FACT(component + 1).
 * @return The density.
 */
float component_density(const ExpandedArray &ue, const int ispx,
                        const std::span<const int> offsets,
                        const std::span<const float> weights,
                        const std::size_t component, const float factor) {
  const std::size_t k = component * kPerComponent;
  return ((ue[ispx + offsets[k]] * weights[k]) +
          (ue[ispx + offsets[k + 1]] * weights[k + 1]) +
          (ue[ispx + offsets[k + 2]] * weights[k + 2]) +
          (ue[ispx + offsets[k + 3]] * weights[k + 3])) *
         factor;
}

// --- Scaling ----------------------------------------------------------------
/**
 * @brief Scaling functions and depth indices for the frequencies (sections
 * 1.c and 1.d).
 */
struct Scaling {
  std::vector<float> scale1; ///< Deep water scaling (SCALE1, NFRCUT).
  std::vector<float> scale2; ///< Shallow water scaling (SCALE2, NFRCUT).
  std::vector<int> jkd;      ///< Relative depth index (JKD, NFRCUT).
};

// --- scaling ----------------------------------------------------------------
/**
 * @brief Scaling functions and depth indices (sections 1.c and 1.d).
 * @param wavenumber Wavenumbers of the expanded frequencies (XWN).
 * @param group_velocity Group velocities of the expanded frequencies (XCG).
 * @param depth Water depth.
 * @param grid Dimensions, settings and constants.
 * @param xsi Expanded radian frequencies.
 * @return The scaling.
 */
Scaling scaling(const std::span<const float> wavenumber,
                const std::span<const float> group_velocity, const float depth,
                const Nl3Grid &grid, const std::span<const float> xsi) {
  const auto nfrcut = static_cast<std::size_t>(grid.nfrcut);
  Scaling s{
      .scale1 = std::vector<float>(nfrcut),
      .scale2 = std::vector<float>(nfrcut),
      .jkd = std::vector<int>(nfrcut),
  };
  const float aux1 =
      1.0F / (grid.tpi11 * std::pow(grid.grav, kDeepPower - grid.snlmsc));
  const float aux2 = (grid.grav * grid.grav) / grid.tpi11;
  for (std::size_t k = 0; k < nfrcut; ++k) {
    const float xwn = wavenumber[k];
    const float xcg = group_velocity[k];
    s.scale1[k] = aux1 * std::pow(xwn, kDeepPower + grid.snlmsc) *
                  std::pow(xsi[k], kSigmaPower - (2.0F * grid.snlmsc)) /
                  (xcg * xcg);
    s.scale2[k] =
        aux2 * eleventh_power(xwn) * std::pow(xwn * depth, grid.snlnsc) / xcg;
  }
  const float xsitln = std::log(grid.xsit);
  for (std::size_t k = 0; k < nfrcut; ++k) {
    const float sit = xsi[k] * std::sqrt(depth / grid.grav);
    const int ikd = 1 + nint((std::log(sit) - std::log(grid.sitmin)) / xsitln);
    s.jkd[k] = std::max(1, std::min(ikd, grid.nkd));
  }
  return s;
}

// --- compute_contributions --------------------------------------------------
/**
 * @brief Contributions of one realization for its frequency range (sections
 * 3.b to 3.e).
 * @param ue Expanded pseudo spectrum.
 * @param wavenumber Wavenumbers of the expanded frequencies (XWN).
 * @param group_velocity Group velocities of the expanded frequencies (XCG).
 * @param grid Dimensions.
 * @param tables Lookup tables.
 * @param s Scaling and depth indices.
 * @param iqa Realization.
 * @param r Frequency ranges.
 * @param[in,out] c The contributions (in the model spectral space).
 */
void compute_contributions(const ExpandedArray &ue,
                           const std::span<const float> wavenumber,
                           const std::span<const float> group_velocity,
                           const Nl3Grid &grid, const Nl3Tables &tables,
                           const Scaling &s, const int iqa,
                           const FrequencyRanges &r, Contributions &c) {
  for (int ifr = r.if1min; ifr <= r.if1max; ++ifr) {
    const auto k = static_cast<std::size_t>(ifr - 1);
    const int ikd = s.jkd[k];
    const std::span<const int> lqst1 =
        table_entry(tables.qst1, kNumOffsets, iqa, ikd, grid.nqa);
    const std::span<const float> lqst2 =
        table_entry(tables.qst2, kNumOffsets, iqa, ikd, grid.nqa);
    const std::span<const float> qst3 =
        table_entry(tables.qst3, kNumFactors, iqa, ikd, grid.nqa);
    // FACT(1:4) = FACT(1:4) * XCG(IFR) / ( XWN(IFR) * XSI(IFR) )
    const float norm = wavenumber[k] * tables.xsi[k];
    const std::array<float, kPerComponent> fact{
        qst3[0] * group_velocity[k] / norm,
        qst3[1] * group_velocity[k] / norm,
        qst3[2] * group_velocity[k] / norm,
        qst3[3] * group_velocity[k] / norm,
    };
    const float fprop = (s.scale1[k] * qst3[4]) + (s.scale2[k] * qst3[5]);
    const int isp0 = (ifr - 1) * grid.nth;
    const int ispx0 = (ifr - 1) * grid.nthexp;
    for (int ith = 1; ith <= grid.nth; ++ith) {
      const int isp = isp0 + ith;
      const int ispx = ispx0 + ith;
      const float fq1 = component_density(ue, ispx, lqst1, lqst2, 0, fact[0]);
      const float fq2 = component_density(ue, ispx, lqst1, lqst2, 1, fact[1]);
      const float fq3 = component_density(ue, ispx, lqst1, lqst2, 2, fact[2]);
      const float fq4 = component_density(ue, ispx, lqst1, lqst2, 3, fact[3]);
      float aux1 = fq1 * fq2 * (fq3 + fq4);
      float aux2 = fq3 * fq4 * (fq1 + fq2);
      c.dsb[isp] = fprop * (aux1 - aux2);
      aux1 = fq3 + fq4;
      aux2 = fq3 * fq4;
      c.dd1[isp] = fprop * fact[0] * ((fq2 * aux1) - aux2);
      c.dd2[isp] = fprop * fact[1] * ((fq1 * aux1) - aux2);
      aux1 = fq1 + fq2;
      aux2 = fq1 * fq2;
      c.dd3[isp] = fprop * fact[2] * (aux2 - (fq4 * aux1));
      c.dd4[isp] = fprop * fact[3] * (aux2 - (fq3 * aux1));
    }
  }
  expand_contributions(grid, c.dsb);
  expand_contributions(grid, c.dd1);
  expand_contributions(grid, c.dd2);
  expand_contributions(grid, c.dd3);
  expand_contributions(grid, c.dd4);
}

// --- combine_contributions --------------------------------------------------
/**
 * @brief Adds the contributions of one realization to the interactions and
 * the diagonal term (section 4).
 * @param c The contributions (in the expanded spectral space).
 * @param grid Dimensions.
 * @param tables Lookup tables.
 * @param s Scaling and depth indices.
 * @param iqa Realization.
 * @param r Frequency ranges.
 * @param[in,out] source_term Source term S(ith, ifr).
 * @param[in,out] diagonal_term Diagonal term D(ith, ifr).
 */
void combine_contributions(const Contributions &c, const Nl3Grid &grid,
                           const Nl3Tables &tables, const Scaling &s,
                           const int iqa, const FrequencyRanges &r,
                           const std::span<float> source_term,
                           const std::span<float> diagonal_term) {
  for (int ifr = r.if2min; ifr <= r.if2max; ++ifr) {
    const int ikd = s.jkd[static_cast<std::size_t>(ifr - 1)];
    const std::span<const int> lqst4 =
        table_entry(tables.qst4, kNumOffsets, iqa, ikd, grid.nqa);
    const std::span<const float> lqst5 =
        table_entry(tables.qst5, kNumOffsets, iqa, ikd, grid.nqa);
    const std::span<const float> lqst6 =
        table_entry(tables.qst6, kNumOffsets, iqa, ikd, grid.nqa);
    const int ispx0 = (ifr - 1) * grid.nthexp;
    for (int ith = 1; ith <= grid.nth; ++ith) {
      const int ispx = ispx0 + ith;
      const auto is = static_cast<std::size_t>(ith - 1) +
                      (static_cast<std::size_t>(ifr - 1) *
                       static_cast<std::size_t>(grid.nth));
      float sum = source_term[is];
      for (std::size_t j = 0; j < kNumOffsets; ++j) {
        sum = sum + (c.dsb[ispx + lqst4[j]] * lqst5[j]);
      }
      source_term[is] = sum;
      // DD1 for offsets 1-4, DD2 for 5-8, DD3 for 9-12, DD4 for 13-16
      sum = diagonal_term[is];
      for (std::size_t j = 0; j < kPerComponent; ++j) {
        sum = sum + (c.dd1[ispx + lqst4[j]] * lqst6[j]);
      }
      for (std::size_t j = kPerComponent; j < 2 * kPerComponent; ++j) {
        sum = sum + (c.dd2[ispx + lqst4[j]] * lqst6[j]);
      }
      for (std::size_t j = 2 * kPerComponent; j < 3 * kPerComponent; ++j) {
        sum = sum + (c.dd3[ispx + lqst4[j]] * lqst6[j]);
      }
      for (std::size_t j = 3 * kPerComponent; j < kNumOffsets; ++j) {
        sum = sum + (c.dd4[ispx + lqst4[j]] * lqst6[j]);
      }
      diagonal_term[is] = sum;
    }
  }
}

} // namespace

// --- compute_w3snl3 ---------------------------------------------------------
/**
 * @brief Generalized Multiple DIA for one spatial point (W3SNL3).
 * @details Translation of W3SNL3: (1) expanded pseudo spectrum, scaling
 * functions and depth indices, (2) loop over the quadruplet realizations
 * with (3) the contributions for the frequency range of the realization and
 * (4) their combination into the interactions and the diagonal term, and
 * (5) the conversion of the interactions to action density.
 * @param action_density Action density A(ith, ik) (size nth * nfr).
 * @param wavenumber Wavenumbers of the expanded frequencies (size nfrmax).
 * @param group_velocity Group velocities of the expanded frequencies (size
 * nfrmax).
 * @param depth Water depth in m.
 * @param grid Dimensions, settings and constants.
 * @param tables Lookup tables.
 * @param[out] source_term Source term S(ith, ik) (size nth * nfr).
 * @param[out] diagonal_term Diagonal term D(ith, ik) (size nth * nfr).
 * @pre The sizes of the spans follow the dimensions of grid, and the tables
 * were computed by INSNL3 for the same spectral grid.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SNL3 (w3snl3md.F90) by Hendrik
 * L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void compute_w3snl3(const std::span<const float> action_density,
                    const std::span<const float> wavenumber,
                    const std::span<const float> group_velocity,
                    const float depth, const Nl3Grid &grid,
                    const Nl3Tables &tables, const std::span<float> source_term,
                    const std::span<float> diagonal_term) {
  // 1. Initialization
  std::ranges::fill(source_term, 0.0F);
  std::ranges::fill(diagonal_term, 0.0F);
  ExpandedArray ue(grid.nspmin, grid.nspmax);
  expand_spectrum(action_density, group_velocity, grid, tables.xsi, ue);
  const Scaling s =
      scaling(wavenumber, group_velocity, depth, grid, tables.xsi);

  // 2. Loop over the quadruplet realizations
  Contributions c{
      .dsb = ExpandedArray(grid.nspmin, grid.nspmx2),
      .dd1 = ExpandedArray(grid.nspmin, grid.nspmx2),
      .dd2 = ExpandedArray(grid.nspmin, grid.nspmx2),
      .dd3 = ExpandedArray(grid.nspmin, grid.nspmx2),
      .dd4 = ExpandedArray(grid.nspmin, grid.nspmx2),
  };
  FrequencyRanges last{
      .skip = false,
      .if1min = 1,
      .if1max = grid.nfrcut,
      .if2min = 1,
      .if2max = grid.nfr,
  };
  for (int iqa = 1; iqa <= grid.nqa; ++iqa) {
    // 3. Contributions for all spectral bins of the frequency range
    const FrequencyRanges r = frequency_ranges(grid, tables, iqa, depth, c);
    // IF2MIN and IF2MAX are set before a CYCLE of the Fortran code
    last = r;
    if (r.skip) {
      continue;
    }
    compute_contributions(ue, wavenumber, group_velocity, grid, tables, s, iqa,
                          r, c);
    // 4. Put it all together
    combine_contributions(c, grid, tables, s, iqa, r, source_term,
                          diagonal_term);
  }

  // 5. Convert back to wave action. Possible bug (kept): only the frequency
  // range of the last realization is converted (see the file description)
  for (int ifr = last.if2min; ifr <= last.if2max; ++ifr) {
    const auto k = static_cast<std::size_t>(ifr - 1);
    for (int ith = 1; ith <= grid.nth; ++ith) {
      const auto is = static_cast<std::size_t>(ith - 1) +
                      (static_cast<std::size_t>(grid.nth) * k);
      source_term[is] =
          source_term[is] / tables.xsi[k] * group_velocity[k] * grid.tpiinv;
    }
  }
}

// --- INSNL3 -----------------------------------------------------------------

namespace {

/// Number of quadruplet components.
constexpr std::size_t kNumComponents = 4;
/// Largest number of realizations of one quadruplet.
constexpr int kMaxRealizations = 4;
/// Relative accuracy of the dispersion relation in INSNL3 (WAVNU2 EPS).
constexpr float kDispersionAccuracy = 1.0E-6F;
/// Largest number of iterations of the dispersion relation (WAVNU2 NMAX).
constexpr int kDispersionIterations = 25;
/// Limit on k h (and 2 k h) above which WAVNU2 uses deep water expressions.
constexpr float kDeepLimit = 25.0F;
/// Limit on mu below which the angles of components 1 and 2 are zero for
/// the traditional layout.
constexpr float kSmallMu = 1.0E-4F;
/// Limit on lambda and mu for the traditional layout.
constexpr float kHalf = 0.5F;
/// Factor of MAXLAM.
constexpr float kQuarter = 0.25F;
/// Degrees in the angle atan(1) of MINLAM and MAXLAM.
constexpr float kDegrees45 = 45.0F;

// Error labels of INSNL3 (the formats of w3snl3md.F90).
constexpr int kErrorParameters = 1000;  ///< LAMMAX or DELTHM out of range.
constexpr int kErrorTraditional = 1001; ///< Mu or lambda out of range.
constexpr int kErrorGeneral = 1002;     ///< Mu, lambda or theta out of range.
constexpr int kErrorNthmax = 1010;      ///< NTHMAX less than NTHMX2.
constexpr int kErrorNqa = 1011;         ///< NQA inconsistent.

// --- item -------------------------------------------------------------------
/**
 * @brief Element of a fixed-size array with a run-time index.
 * @details Through a span, as the run-time indices are bounded by the loops
 * over the quadruplet components.
 * @param values The array.
 * @param index The index (0-based, less than N).
 * @return The element.
 */
template <typename T, std::size_t N>
constexpr T &item(std::array<T, N> &values, const std::size_t index) noexcept {
  return std::span<T, N>(values)[index];
}

// --- item -------------------------------------------------------------------
/**
 * @brief Element of a constant fixed-size array with a run-time index.
 * @param values The array.
 * @param index The index (0-based, less than N).
 * @return The element.
 */
template <typename T, std::size_t N>
constexpr const T &item(const std::array<T, N> &values,
                        const std::size_t index) noexcept {
  return std::span<const T, N>(values)[index];
}

// --- Dispersion -------------------------------------------------------------
/**
 * @brief Wavenumber and group velocity of a radian frequency.
 */
struct Dispersion {
  float wavenumber;     ///< Wavenumber K.
  float group_velocity; ///< Group velocity CG.
};

// --- wavnu2 -----------------------------------------------------------------
/**
 * @brief Solution of the dispersion relation with Newton iterations (WAVNU2
 * of w3dispmd.F90).
 * @details Translation of WAVNU2 for the arguments used by INSNL3 (EPS =
 * 1e-6, NMAX = 25). The convergence flag ICON is not returned, as INSNL3
 * does not use it (see the file description).
 * @param w Radian frequency.
 * @param h Water depth.
 * @param grav Acceleration of gravity.
 * @return The wavenumber and the group velocity.
 */
Dispersion wavnu2(const float w, const float h, const float grav) noexcept {
  float kold = 0.0F;
  const float w0 = std::abs(w);
  // 1st approach
  float k = 0.0F;
  if (w0 < std::sqrt(grav / h)) {
    k = w0 / std::sqrt(grav * h);
  } else {
    k = w0 * w0 / grav;
  }
  // Refinement
  for (int i = 1; i <= kDispersionIterations; ++i) {
    const float dif = std::abs(k - kold);
    const float rdif = (k != 0.0F) ? dif / k : 0.0F;
    if (dif < kDispersionAccuracy && rdif < kDispersionAccuracy) {
      break;
    }
    kold = k;
    const float f = (grav * kold * std::tanh(kold * h)) - (w0 * w0);
    float fd = 0.0F;
    if (kold * h > kDeepLimit) {
      fd = grav * std::tanh(kold * h);
    } else {
      const float c = std::cosh(kold * h);
      fd = (grav * std::tanh(kold * h)) + (grav * kold * h / (c * c));
    }
    k = kold - (f / fd);
  }
  float cg = 0.0F;
  if (2.0F * k * h > kDeepLimit) {
    cg = w0 / k * kHalf;
  } else {
    cg = w0 / k * kHalf * (1.0F + (2.0F * k * h / std::sinh(2.0F * k * h)));
  }
  if (w < 0.0F) {
    k = -k;
    cg = -cg;
  }
  return {.wavenumber = k, .group_velocity = cg};
}

// --- integer_power ----------------------------------------------------------
/**
 * @brief Real value to an integer power, as gfortran (x**n with a variable
 * integer n, __powisf2 of libgcc).
 * @details Repeated squaring in single precision; for negative n the
 * reciprocal of the positive power. The order of the multiplications
 * defines the rounding, so it must not be changed.
 * @param value The value x.
 * @param exponent The power n.
 * @return x**n.
 */
float integer_power(float value, const int exponent) noexcept {
  unsigned int n = exponent < 0 ? 0U - static_cast<unsigned int>(exponent)
                                : static_cast<unsigned int>(exponent);
  float result = (n % 2U) != 0U ? value : 1.0F;
  while ((n >>= 1U) != 0U) {
    value = value * value;
    if ((n % 2U) != 0U) {
      result = result * value;
    }
  }
  return exponent < 0 ? 1.0F / result : result;
}

// --- fortran_sign -----------------------------------------------------------
/**
 * @brief Fortran SIGN(1., x) as an integer offset (gfortran: copysign, so
 * that -0. gives -1).
 * @param value The value x.
 * @return 1 or -1.
 */
int fortran_sign(const float value) noexcept {
  return static_cast<int>(std::copysign(1.0F, value));
}

// --- lambda_factor ----------------------------------------------------------
/**
 * @brief Common factor of MINLAM and MAXLAM.
 * @details BB = sqrt(max(0, (1+mu)**4 + (1-mu)**4 + 2 (1+mu)**2 (1-mu)**2
 * cos(theta))) with mu limited to [0, 1] and theta in degrees, with the
 * multiplications of gfortran for the constant powers (x**4 = (x*x)*(x*x)).
 * @param mu Mu of the quadruplet.
 * @param theta Delta theta in degrees.
 * @return BB.
 */
float lambda_factor(const float mu, const float theta) noexcept {
  const float muloc = std::max(0.0F, std::min(1.0F, mu));
  const float thetar = theta * std::atan(1.0F) / kDegrees45;
  const float plus2 = (1.0F + muloc) * (1.0F + muloc);
  const float minus2 = (1.0F - muloc) * (1.0F - muloc);
  const float bb = (plus2 * plus2) + (minus2 * minus2) +
                   (2.0F * plus2 * minus2 * std::cos(thetar));
  return std::sqrt(std::max(bb, 0.0F));
}

// --- minlam -----------------------------------------------------------------
/**
 * @brief Smallest allowed lambda of a quadruplet (MINLAM of INSNL3).
 * @param mu Mu of the quadruplet.
 * @param theta Delta theta in degrees.
 * @return The smallest lambda.
 */
float minlam(const float mu, const float theta) noexcept {
  if (theta < 0.0F) {
    return 0.0F;
  }
  const float aux = std::max(0.0F, (kHalf * lambda_factor(mu, theta)) - 1.0F);
  return std::sqrt(aux);
}

// --- maxlam -----------------------------------------------------------------
/**
 * @brief Largest allowed lambda of a quadruplet (MAXLAM of INSNL3).
 * @param mu Mu of the quadruplet.
 * @param theta Delta theta in degrees.
 * @return The largest lambda.
 */
float maxlam(const float mu, const float theta) noexcept {
  if (theta < 0.0F) {
    return kHalf;
  }
  return kQuarter * lambda_factor(mu, theta);
}

// --- component_angles -------------------------------------------------------
/**
 * @brief Directions of the four quadruplet components relative to the
 * reference direction (DELTH).
 * @param th12 Delta theta in rad (negative for the traditional layout).
 * @param off12 Mu (offset of components 1 and 2).
 * @param wn Wavenumbers of the components 1 to 4 (WN1 to WN4).
 * @param wn0 Wavenumber of the reference frequency (WN0).
 * @return The angles DELTH(1:4) in rad.
 */
std::array<float, kNumComponents>
component_angles(const float th12, const float off12,
                 const std::array<float, kNumComponents> &wn,
                 const float wn0) noexcept {
  float bb = 0.0F;
  if (th12 < 0.0F) {
    bb = 2.0F * wn0;
  } else {
    bb = (wn[0] * wn[0]) + (wn[1] * wn[1]) +
         (2.0F * wn[0] * wn[1] * std::cos(th12));
    bb = std::sqrt(std::max(bb, 0.0F));
  }
  const auto angle_pair = [bb](const float cc, const float aa) {
    const float aux1 = ((cc * cc) + (bb * bb) - (aa * aa)) / (2.0F * bb * cc);
    const float aux2 = ((aa * aa) + (bb * bb) - (cc * cc)) / (2.0F * bb * aa);
    return std::array<float, 2>{
        -std::acos(std::max(0.0F, std::min(1.0F, aux1))),
        std::acos(std::max(0.0F, std::min(1.0F, aux2))),
    };
  };
  std::array<float, kNumComponents> delth{};
  if (th12 < 0.0F && std::abs(off12) <= kSmallMu) {
    delth[0] = 0.0F;
    delth[1] = 0.0F;
  } else {
    const std::array<float, 2> a12 = angle_pair(wn[0], wn[1]);
    delth[0] = a12[0];
    delth[1] = a12[1];
  }
  const std::array<float, 2> a34 = angle_pair(wn[2], wn[3]);
  delth[2] = a34[0];
  delth[3] = a34[1];
  return delth;
}

// --- FrequencyIndices -------------------------------------------------------
/**
 * @brief Bracketing frequency offsets and interpolation weights of the four
 * components (JFR, JFR1, WFR, WFR1).
 */
struct FrequencyIndices {
  std::array<int, kNumComponents> jfr{};    ///< Lower offset JFR.
  std::array<int, kNumComponents> jfr1{};   ///< Other offset JFR1.
  std::array<float, kNumComponents> wfr{};  ///< Weight of JFR.
  std::array<float, kNumComponents> wfr1{}; ///< Weight of JFR1.
};

// --- frequency_indices ------------------------------------------------------
/**
 * @brief Frequency offsets and weights (sections 2.d and 3.c of INSNL3).
 * @param auxfr Relative frequencies of the components (AUXFR).
 * @param xfr Frequency increment factor (XFR).
 * @param xfrln LOG(XFR).
 * @return The offsets and weights.
 */
FrequencyIndices
frequency_indices(const std::array<float, kNumComponents> &auxfr,
                  const float xfr, const float xfrln) noexcept {
  FrequencyIndices f;
  for (std::size_t j = 0; j < kNumComponents; ++j) {
    item(f.jfr, j) = static_cast<int>(std::log(item(auxfr, j)) / xfrln);
    item(f.jfr1, j) = item(f.jfr, j) + fortran_sign(item(auxfr, j) - 1.0F);
    item(f.wfr, j) = (integer_power(xfr, item(f.jfr1, j)) - item(auxfr, j)) /
                     (integer_power(xfr, item(f.jfr1, j)) -
                      integer_power(xfr, item(f.jfr, j)));
    item(f.wfr1, j) = 1.0F - item(f.wfr, j);
  }
  return f;
}

// --- DirectionIndex ---------------------------------------------------------
/**
 * @brief Bracketing directional offsets and weights of one component (JTH,
 * JTH1, WTH, WTH1).
 */
struct DirectionIndex {
  int jth;    ///< Offset JTH.
  int jth1;   ///< Other offset JTH1.
  float wth;  ///< Weight of JTH.
  float wth1; ///< Weight of JTH1.
};

// --- direction_index --------------------------------------------------------
/**
 * @brief Directional offsets and weights of one component (sections 2.e
 * and 3.e of INSNL3).
 * @param delth Angle of the component in rad (DELTH(J)).
 * @param dth Directional increment in rad (DTH).
 * @return The offsets and weights.
 */
DirectionIndex direction_index(const float delth, const float dth) noexcept {
  const float aux1 = delth / dth;
  const int jth = static_cast<int>(aux1);
  const int jth1 = jth + fortran_sign(delth);
  const float wth1 = std::abs(aux1) - static_cast<float>(std::abs(jth));
  return {.jth = jth, .jth1 = jth1, .wth = 1.0F - wth1, .wth1 = wth1};
}

// --- QuadrupletDispersion ---------------------------------------------------
/**
 * @brief Radian frequency, wavenumber and group velocity of the reference
 * (index 0) and of the four components (indices 1 to 4) of a quadruplet.
 */
struct QuadrupletDispersion {
  std::array<float, kNumComponents + 1> s{};  ///< Radian frequencies S0-S4.
  std::array<float, kNumComponents + 1> wn{}; ///< Wavenumbers WN0-WN4.
  std::array<float, kNumComponents + 1> cg{}; ///< Group velocities CG0-CG4.
};

// --- quadruplet_dispersion --------------------------------------------------
/**
 * @brief Dispersion relation for the components of a quadruplet with
 * reference radian frequency s0 (sections 2.c and 3.e of INSNL3).
 * @param s0 Reference radian frequency.
 * @param off12 Mu (offset of components 1 and 2).
 * @param off34 Lambda (offset of components 3 and 4).
 * @param depth Depth (1 m, nondimensional tables).
 * @param grav Acceleration of gravity.
 * @return Frequencies, wavenumbers and group velocities.
 */
QuadrupletDispersion quadruplet_dispersion(const float s0, const float off12,
                                           const float off34, const float depth,
                                           const float grav) noexcept {
  QuadrupletDispersion q;
  q.s = {
      s0,
      s0 * (1.0F + off12),
      s0 * (1.0F - off12),
      s0 * (1.0F + off34),
      s0 * (1.0F - off34),
  };
  for (std::size_t j = 0; j <= kNumComponents; ++j) {
    const Dispersion d = wavnu2(item(q.s, j), depth, grav);
    item(q.wn, j) = d.wavenumber;
    item(q.cg, j) = d.group_velocity;
  }
  return q;
}

// --- QuadrupletStore --------------------------------------------------------
/**
 * @brief Temporary storage of one quadruplet realization (TYPE QST of
 * INSNL3).
 */
struct QuadrupletStore {
  std::array<int, kNumComponents> ofr{};    ///< Frequency offsets (OFR).
  std::array<int, kNumComponents> ofr1{};   ///< Other offsets (OFR1).
  std::array<int, kNumComponents> oth{};    ///< Directional offsets (OTH).
  std::array<int, kNumComponents> oth1{};   ///< Other offsets (OTH1).
  std::array<float, kNumComponents> hfr{};  ///< Weights of OFR (HFR).
  std::array<float, kNumComponents> hfr1{}; ///< Weights of OFR1 (HFR1).
  std::array<float, kNumComponents> hth{};  ///< Weights of OTH (HTH).
  std::array<float, kNumComponents> hth1{}; ///< Weights of OTH1 (HTH1).
  std::array<float, kNumComponents> f{};    ///< Factors F1 to F4.
  float cqd = 0.0F;                         ///< Deep constant (CQD).
  float cqs = 0.0F;                         ///< Shallow constant (CQS).
};

// --- FirstTables ------------------------------------------------------------
/**
 * @brief Results of sections 1 and 2 of INSNL3.
 */
struct FirstTables {
  Nl3Sizes sizes{};                    ///< Dimensions.
  int nqd = 0;                         ///< Quadruplets with C_d > 0 (NQD).
  int nqs = 0;                         ///< Quadruplets with C_s > 0 (NQS).
  std::vector<QuadrupletStore> tstore; ///< TSTORE(SNLNQ*4, NKD).
};

// --- set_error --------------------------------------------------------------
/**
 * @brief Sets the error code and the real values of its message.
 * @param error The error.
 * @param code The error label.
 * @param values The real values of the message.
 */
void set_error(Nl3Error &error, const int code,
               const std::initializer_list<float> values) noexcept {
  error.code = code;
  std::ranges::copy(values, error.rvalues.begin());
}

// --- realizations -----------------------------------------------------------
/**
 * @brief Number of realizations of a quadruplet (JJ of INSNL3): 2 for the
 * traditional layout (mu = 0, negative theta), otherwise 4.
 * @param mu Mu of the quadruplet (SNLM).
 * @param dtheta Delta theta of the quadruplet (SNLT).
 * @return The number of realizations.
 */
int realizations(const float mu, const float dtheta) noexcept {
  return (mu == 0.0F && dtheta < 0.0F) ? 2 : kMaxRealizations;
}

// --- negate -----------------------------------------------------------------
/**
 * @brief Negates the directional offsets of the components first to last
 * (0-based, inclusive).
 * @param jth Offsets JTH.
 * @param jth1 Offsets JTH1.
 * @param first First component.
 * @param last Last component.
 */
void negate(std::array<int, kNumComponents> &jth,
            std::array<int, kNumComponents> &jth1, const std::size_t first,
            const std::size_t last) noexcept {
  for (std::size_t j = first; j <= last; ++j) {
    item(jth, j) = -item(jth, j);
    item(jth1, j) = -item(jth1, j);
  }
}

// --- check_quadruplet -------------------------------------------------------
/**
 * @brief Check of the definition of a quadruplet (section 2.b of INSNL3).
 * @param setup Settings (DELTHM).
 * @param off12 Mu of the quadruplet.
 * @param off34 Lambda of the quadruplet.
 * @param dtheta Delta theta in degrees (SNLT).
 * @param th12 Delta theta in rad.
 * @param[out] error Error code and values of its message (1001 or 1002).
 * @return True if the definition is valid.
 */
bool check_quadruplet(const Nl3Setup &setup, const float off12,
                      const float off34, const float dtheta, const float th12,
                      Nl3Error &error) noexcept {
  if (th12 < 0.0F) {
    if (off12 < 0.0F || off12 > kHalf || off34 < 0.0F || off34 > kHalf) {
      set_error(error, kErrorTraditional, {off12, off34});
      return false;
    }
  } else {
    if (dtheta > setup.delthm || off12 < 0.0F || off12 >= 1.0F ||
        off34 < minlam(off12, dtheta) || off34 > maxlam(off12, dtheta)) {
      set_error(
          error, kErrorGeneral,
          {off12, off34, dtheta, minlam(off12, dtheta), maxlam(off12, dtheta)});
      return false;
    }
  }
  return true;
}

// --- DirectionIndices -------------------------------------------------------
/**
 * @brief Directional offsets and weights of the four components (JTH, JTH1,
 * WTH, WTH1).
 */
struct DirectionIndices {
  std::array<int, kNumComponents> jth{};    ///< Offsets JTH.
  std::array<int, kNumComponents> jth1{};   ///< Other offsets JTH1.
  std::array<float, kNumComponents> wth{};  ///< Weights of JTH.
  std::array<float, kNumComponents> wth1{}; ///< Weights of JTH1.
};

// --- store_realizations -----------------------------------------------------
/**
 * @brief Temporary storage of the realizations of a quadruplet (section 2.f
 * of INSNL3).
 * @param jj Number of realizations (2 or 4).
 * @param cd Constant of the deep scaling (SNLCD).
 * @param cs Constant of the shallow scaling (SNLCS).
 * @param d Dispersion of the components.
 * @param f Frequency offsets and weights.
 * @param dir Directional offsets and weights (the offsets are mirrored for
 * the realizations).
 * @param[out] store Storage of the realizations (size jj).
 */
void store_realizations(const int jj, const float cd, const float cs,
                        const QuadrupletDispersion &d,
                        const FrequencyIndices &f, DirectionIndices dir,
                        const std::span<QuadrupletStore> store) noexcept {
  const float auxf = (d.wn[0] * d.s[0]) / d.cg[0];
  for (int j = 1; j <= jj; ++j) {
    if (j == 2 || j == 4) {
      negate(dir.jth, dir.jth1, 2, 3);
    } else if (j == 3) {
      negate(dir.jth, dir.jth1, 0, 3);
    }
    QuadrupletStore &st = store[static_cast<std::size_t>(j - 1)];
    st.ofr = f.jfr;
    st.ofr1 = f.jfr1;
    st.hfr = f.wfr;
    st.hfr1 = f.wfr1;
    st.oth = dir.jth;
    st.oth1 = dir.jth1;
    st.hth = dir.wth;
    st.hth1 = dir.wth1;
    if (jj == 2) {
      st.cqd = cd * 2.0F;
      st.cqs = cs * 2.0F;
    } else {
      st.cqd = cd;
      st.cqs = cs;
    }
    for (std::size_t c = 1; c <= kNumComponents; ++c) {
      item(st.f, c - 1) = auxf * item(d.cg, c) / (item(d.wn, c) * item(d.s, c));
    }
  }
}

// --- first_tables -----------------------------------------------------------
/**
 * @brief Sections 1 and 2 of INSNL3: checks, relative depths, quadruplet
 * layout for the evaluation of the interactions (TSTORE) and the dimensions
 * of the expanded spectral space.
 * @param setup Settings and constants.
 * @param q Quadruplet definitions.
 * @param[out] error Error code and values of its message.
 * @return The results (valid if error.code is 0).
 */
FirstTables first_tables(const Nl3Setup &setup, const Nl3Quadruplets &q,
                         Nl3Error &error) {
  FirstTables t;
  // 1.a Checks
  const float xfrln = std::log(setup.xfr);
  if (setup.lammax <= 0.0F || setup.lammax > kHalf || setup.delthm < 0.0F) {
    set_error(error, kErrorParameters, {setup.lammax, setup.delthm});
    return t;
  }
  // 1.b Set up relative depths. Possible bug (kept): with the ST4 switch,
  // NKD is 1300 instead of 275 (see the file description)
  const auto nq = static_cast<std::size_t>(setup.snlnq);
  const auto nkd = static_cast<std::size_t>(setup.nkd);
  const std::size_t nstore = nq * kNumComponents;
  t.tstore.resize(nstore * nkd);
  const float depth = 1.0F;
  const float sitmin = std::sqrt(setup.kdmin * std::tanh(setup.kdmin));
  const float sitmax = std::sqrt(setup.kdmax * std::tanh(setup.kdmax));
  const float xsit =
      std::pow(sitmax / sitmin, 1.0F / static_cast<float>(setup.nkd - 1));

  // 2. Building quadruplet data base for the quadruplet and interaction
  // strength evaluation
  int ifrmin = 0;
  int ifrmax = 0;
  int nthmax = 0;
  int nqa = 0;
  // 2.a Loop over relative depths
  float s0 = sitmin * std::sqrt(setup.grav / depth) / xsit;
  for (std::size_t ikd = 0; ikd < nkd; ++ikd) {
    s0 = s0 * xsit;
    // 2.b Loop over representative quadruplets
    nqa = 0;
    t.nqd = 0;
    t.nqs = 0;
    for (std::size_t iq = 0; iq < nq; ++iq) {
      const float off12 = q.mu[iq];
      const float off34 = q.lambda[iq];
      const float th12 = q.dtheta[iq] * setup.dera;
      if (q.cd[iq] > 0.0F) {
        ++t.nqd;
      }
      if (q.cs[iq] > 0.0F) {
        ++t.nqs;
      }
      if (!check_quadruplet(setup, off12, off34, q.dtheta[iq], th12, error)) {
        return t;
      }
      // 2.c Offset angles (WAVNU2 for the reference frequency in 2.a)
      const QuadrupletDispersion d =
          quadruplet_dispersion(s0, off12, off34, depth, setup.grav);
      const std::array<float, kNumComponents> auxfr{
          d.s[1] / d.s[0],
          d.s[2] / d.s[0],
          d.s[3] / d.s[0],
          d.s[4] / d.s[0],
      };
      const std::array<float, kNumComponents> delth = component_angles(
          th12, off12, {d.wn[1], d.wn[2], d.wn[3], d.wn[4]}, d.wn[0]);
      // 2.d Frequency indices
      const FrequencyIndices f = frequency_indices(auxfr, setup.xfr, xfrln);
      ifrmin = std::min(ifrmin, std::ranges::min(f.jfr1));
      ifrmax = std::max(ifrmax, std::ranges::max(f.jfr1));
      // 2.e Directional indices
      DirectionIndices dir;
      for (std::size_t j = 0; j < kNumComponents; ++j) {
        const DirectionIndex di = direction_index(item(delth, j), setup.dth);
        item(dir.jth, j) = di.jth;
        item(dir.jth1, j) = di.jth1;
        item(dir.wth, j) = di.wth;
        item(dir.wth1, j) = di.wth1;
      }
      for (const int jth1 : dir.jth1) {
        nthmax = std::max(nthmax, std::abs(jth1));
      }
      // 2.f Temp storage of data
      const int jj = realizations(q.mu[iq], q.dtheta[iq]);
      store_realizations(jj, q.cd[iq], q.cs[iq], d, f, dir,
                         std::span(t.tstore).subspan(
                             static_cast<std::size_t>(nqa) + (nstore * ikd),
                             static_cast<std::size_t>(jj)));
      nqa = nqa + jj;
    }
  }

  // 2.g Expanded spectral range
  nthmax = nthmax + 1;
  Nl3Sizes &z = t.sizes;
  z.nthmax = nthmax;
  z.nfrmin = 1 + ifrmin;
  z.nfrmax = setup.nfr + ifrmax - ifrmin;
  z.nfrcut = setup.nfr - ifrmin;
  z.nthexp = setup.nth + (2 * nthmax);
  z.nspmin = 1 + ((z.nfrmin - 1) * z.nthexp) - nthmax;
  z.nspmax = (z.nfrmax * z.nthexp) - nthmax;
  z.nspmx2 = (z.nfrcut * z.nthexp) - nthmax;
  z.nqa = nqa;
  z.sitmin = sitmin;
  z.xsit = xsit;
  return t;
}

// --- table_index ------------------------------------------------------------
/**
 * @brief 0-based index of the Fortran entry (row, iqa, ikd) of a lookup
 * table with nrow rows (1-based row and iqa, 0-based ikd).
 * @param nrow Number of rows (16 or 6).
 * @param nqa Number of quadruplet realizations.
 * @param row Row (1-based).
 * @param iqa Realization (1-based).
 * @param ikd Relative depth (0-based).
 * @return The index.
 */
constexpr std::size_t table_index(const std::size_t nrow, const std::size_t nqa,
                                  const std::size_t row, const std::size_t iqa,
                                  const std::size_t ikd) noexcept {
  return (row - 1) + (nrow * ((iqa - 1) + (nqa * ikd)));
}

// --- fill_first_tables ------------------------------------------------------
/**
 * @brief Section 2.g (expanded frequencies) and 2.h (final storage of QST1
 * to QST3) of INSNL3.
 * @param setup Settings and constants.
 * @param t Results of sections 1 and 2.
 * @param sig Radian frequencies SIG(1:NFR).
 * @param out Arrays to fill.
 */
void fill_first_tables(const Nl3Setup &setup, const FirstTables &t,
                       const std::span<const float> sig,
                       const Nl3TableOutput &out) noexcept {
  const auto nfr = static_cast<std::size_t>(setup.nfr);
  const auto nfrmax = static_cast<std::size_t>(t.sizes.nfrmax);
  for (std::size_t ifr = 0; ifr < nfr; ++ifr) {
    out.xsi[ifr] = sig[ifr];
  }
  for (std::size_t ifr = nfr; ifr < nfrmax; ++ifr) {
    out.xsi[ifr] = out.xsi[ifr - 1] * setup.xfr;
  }
  for (std::size_t ifr = 0; ifr < nfrmax; ++ifr) {
    out.frq[ifr] = out.xsi[ifr] * setup.tpiinv;
  }
  // 2.h.1 Basic data
  const auto nqa = static_cast<std::size_t>(t.sizes.nqa);
  const auto nkd = static_cast<std::size_t>(setup.nkd);
  const std::size_t nstore =
      static_cast<std::size_t>(setup.snlnq) * kNumComponents;
  const int nthexp = t.sizes.nthexp;
  for (std::size_t ikd = 0; ikd < nkd; ++ikd) {
    for (std::size_t iqa = 1; iqa <= nqa; ++iqa) {
      const QuadrupletStore &st = t.tstore[(iqa - 1) + (nstore * ikd)];
      for (std::size_t j = 0; j < kNumComponents; ++j) {
        const std::size_t row = (j * kPerComponent) + 1;
        const auto at = [&](const std::size_t offset) {
          return table_index(kNumOffsets, nqa, row + offset, iqa, ikd);
        };
        out.qst1[at(0)] = item(st.oth, j) + (item(st.ofr, j) * nthexp);
        out.qst1[at(1)] = item(st.oth1, j) + (item(st.ofr, j) * nthexp);
        out.qst1[at(2)] = item(st.oth, j) + (item(st.ofr1, j) * nthexp);
        out.qst1[at(3)] = item(st.oth1, j) + (item(st.ofr1, j) * nthexp);
        out.qst2[at(0)] = item(st.hfr, j) * item(st.hth, j);
        out.qst2[at(1)] = item(st.hfr, j) * item(st.hth1, j);
        out.qst2[at(2)] = item(st.hfr1, j) * item(st.hth, j);
        out.qst2[at(3)] = item(st.hfr1, j) * item(st.hth1, j);
      }
      for (std::size_t c = 0; c < kNumComponents; ++c) {
        out.qst3[table_index(kNumFactors, nqa, c + 1, iqa, ikd)] =
            item(st.f, c);
      }
      out.qst3[table_index(kNumFactors, nqa, 5, iqa, ikd)] = st.cqd;
      out.qst3[table_index(kNumFactors, nqa, 6, iqa, ikd)] = st.cqs;
    }
  }
  for (std::size_t ikd = 0; ikd < nkd; ++ikd) {
    for (std::size_t iqa = 1; iqa <= nqa; ++iqa) {
      if (t.nqd > 0) {
        float &v = out.qst3[table_index(kNumFactors, nqa, 5, iqa, ikd)];
        v = v / static_cast<float>(t.nqd);
      }
      if (t.nqs > 0) {
        float &v = out.qst3[table_index(kNumFactors, nqa, 6, iqa, ikd)];
        v = v / static_cast<float>(t.nqs);
      }
    }
  }
}

// --- SecondTables -----------------------------------------------------------
/**
 * @brief Work arrays and output of section 3 of INSNL3.
 */
struct SecondTables {
  std::vector<int> ast1; ///< Frequency offsets AST1(16,NQA,NKD).
  std::vector<int> ast2; ///< Directional offsets AST2(16,NQA,NKD).
  std::span<float> qst5; ///< Weights for the interactions (16,NQA,NKD).
  std::span<float> qst6; ///< Weights for the diagonal (16,NQA,NKD).
  std::size_t nqa;       ///< Number of quadruplet realizations (NQA).
};

// --- Combination ------------------------------------------------------------
/**
 * @brief One frequency offset of one component of a quadruplet in section
 * 3.e of INSNL3.
 */
struct Combination {
  int jj;            ///< Number of realizations (2 or 4).
  std::size_t jiq;   ///< Component (0-based JIQ).
  std::size_t jof;   ///< Frequency offset (0-based JOF).
  int ifr;           ///< Frequency offset IFR.
  float wf;          ///< Sign of the contribution (WF).
  float wfroff;      ///< Frequency weight (WFROFF).
  float wth;         ///< Directional weight of JTH.
  float wth1;        ///< Directional weight of JTH1.
  std::size_t first; ///< Realizations stored before this quadruplet (NQA).
  std::size_t ikd;   ///< Relative depth (0-based).
};

// --- store_combinations -----------------------------------------------------
/**
 * @brief Storage for the realizations of one frequency offset of one
 * component (section 3.f of INSNL3).
 * @param c The component and frequency offset.
 * @param jth Directional offsets JTH, mirrored for the realizations as in
 * the Fortran code (only the entry of the component is used).
 * @param jth1 Other directional offsets JTH1, mirrored in the same way.
 * @param w Work arrays and output.
 */
void store_combinations(const Combination &c,
                        std::array<int, kNumComponents> &jth,
                        std::array<int, kNumComponents> &jth1,
                        SecondTables &w) noexcept {
  for (int jqr = 1; jqr <= c.jj; ++jqr) {
    if (jqr == 2 || jqr == 4) {
      negate(jth, jth1, 2, 3);
    } else {
      negate(jth, jth1, 0, 3);
    }
    const std::size_t iqa = c.first + static_cast<std::size_t>(jqr);
    const std::size_t ist = (c.jiq * kPerComponent) + (c.jof * 2) + 1;
    const std::size_t i0 = table_index(kNumOffsets, w.nqa, ist, iqa, c.ikd);
    const std::size_t i1 = table_index(kNumOffsets, w.nqa, ist + 1, iqa, c.ikd);
    w.ast1[i0] = c.ifr;
    w.ast2[i0] = item(jth, c.jiq);
    w.qst5[i0] = c.wf * (c.wfroff * c.wth);
    w.qst6[i0] = c.wf * ((c.wfroff * c.wth) * (c.wfroff * c.wth));
    w.ast1[i1] = c.ifr;
    w.ast2[i1] = item(jth1, c.jiq);
    w.qst5[i1] = c.wf * (c.wfroff * c.wth1);
    w.qst6[i1] = c.wf * ((c.wfroff * c.wth1) * (c.wfroff * c.wth1));
  }
}

// --- finalize_second_tables -------------------------------------------------
/**
 * @brief Section 3.g of INSNL3: offsets QST4 and the checks of the
 * dimensions (errors 1010 and 1011).
 * @param w Work arrays of section 3.
 * @param sizes Dimensions from sections 1 and 2.
 * @param nthmx2 Largest directional offset of section 3 (NTHMX2).
 * @param nqa Number of realizations of section 3 (NQA).
 * @param[out] qst4 Lookup table QST4(16,NQA,NKD).
 * @param[out] error Error code and values of its message.
 */
void finalize_second_tables(const SecondTables &w, const Nl3Sizes &sizes,
                            const int nthmx2, const int nqa,
                            const std::span<int> qst4,
                            Nl3Error &error) noexcept {
  for (std::size_t i = 0; i < qst4.size(); ++i) {
    qst4[i] = (w.ast1[i] * sizes.nthexp) + w.ast2[i];
  }
  if (sizes.nthmax < nthmx2) {
    error.code = kErrorNthmax;
    error.ivalues = {sizes.nthmax, nthmx2};
    return;
  }
  if (nqa != sizes.nqa) {
    error.code = kErrorNqa;
    error.ivalues = {nqa, sizes.nqa};
  }
}

// --- fill_second_tables -----------------------------------------------------
/**
 * @brief Section 3 of INSNL3: quadruplet layout for combining the
 * contributions into the interactions and the diagonal term (QST4 to QST6).
 * @param setup Settings and constants.
 * @param q Quadruplet definitions.
 * @param sizes Dimensions from sections 1 and 2.
 * @param out Arrays to fill.
 * @param[out] error Error code and values of its message.
 */
void fill_second_tables(const Nl3Setup &setup, const Nl3Quadruplets &q,
                        const Nl3Sizes &sizes, const Nl3TableOutput &out,
                        Nl3Error &error) {
  const float xfrln = std::log(setup.xfr);
  const float depth = 1.0F;
  const auto nq = static_cast<std::size_t>(setup.snlnq);
  const auto nkd = static_cast<std::size_t>(setup.nkd);
  int nthmx2 = 0;
  SecondTables w{
      .ast1 = std::vector<int>(out.qst4.size(), 0),
      .ast2 = std::vector<int>(out.qst4.size(), 0),
      .qst5 = out.qst5,
      .qst6 = out.qst6,
      .nqa = static_cast<std::size_t>(sizes.nqa),
  };
  int nqa = 0;
  // 3.a Loop over relative depths (the dispersion relation for S0 of the
  // Fortran code is omitted, its results are not used)
  float s0 = sizes.sitmin * std::sqrt(setup.grav / depth) / sizes.xsit;
  for (std::size_t ikd = 0; ikd < nkd; ++ikd) {
    s0 = s0 * sizes.xsit;
    // 3.b Loop over representative quadruplets
    nqa = 0;
    // Directional offsets, kept between the components and quadruplets as
    // in the Fortran code (only the entry of the current component is used)
    std::array<int, kNumComponents> jth{};
    std::array<int, kNumComponents> jth1{};
    for (std::size_t iq = 0; iq < nq; ++iq) {
      const float off12 = q.mu[iq];
      const float off34 = q.lambda[iq];
      const float th12 = q.dtheta[iq] * setup.dera;
      // 3.c Frequency indices
      const FrequencyIndices f = frequency_indices(
          {1.0F + off12, 1.0F - off12, 1.0F + off34, 1.0F - off34}, setup.xfr,
          xfrln);
      const int jj = realizations(q.mu[iq], q.dtheta[iq]);
      // 3.d Loop over quadruplet components
      for (std::size_t jiq = 0; jiq < kNumComponents; ++jiq) {
        const float wf = jiq < 2 ? -1.0F : 1.0F;
        // 3.e Loop over frequency offsets, get directional offsets
        for (std::size_t jof = 0; jof < 2; ++jof) {
          const int ifr = jof == 0 ? -item(f.jfr, jiq) : -item(f.jfr1, jiq);
          const float wfroff = jof == 0 ? item(f.wfr, jiq) : item(f.wfr1, jiq);
          const float sioff = s0 * integer_power(setup.xfr, ifr);
          const QuadrupletDispersion d =
              quadruplet_dispersion(sioff, off12, off34, depth, setup.grav);
          const std::array<float, kNumComponents> delth = component_angles(
              th12, off12, {d.wn[1], d.wn[2], d.wn[3], d.wn[4]}, d.wn[0]);
          const DirectionIndex di =
              direction_index(item(delth, jiq), setup.dth);
          item(jth, jiq) = di.jth;
          item(jth1, jiq) = di.jth1;
          nthmx2 = std::max(nthmx2, std::abs(item(jth1, jiq)));
          // 3.f Loop over quadruplet realizations
          const Combination c{
              .jj = jj,
              .jiq = jiq,
              .jof = jof,
              .ifr = ifr,
              .wf = wf,
              .wfroff = wfroff,
              .wth = di.wth,
              .wth1 = di.wth1,
              .first = static_cast<std::size_t>(nqa),
              .ikd = ikd,
          };
          store_combinations(c, jth, jth1, w);
        }
      }
      nqa = nqa + jj;
    }
  }
  finalize_second_tables(w, sizes, nthmx2, nqa, out.qst4, error);
}

} // namespace

// --- compute_insnl3_sizes ---------------------------------------------------
/**
 * @brief Checks of the quadruplets and dimensions of the lookup tables
 * (sections 1 and 2 of INSNL3).
 * @details Translation of sections 1 and 2 of INSNL3, up to the
 * dimensions of section 2.g: checks of the settings and of the quadruplet
 * definitions (errors 1000, 1001 and 1002), the relative depths of the
 * tables (SITMIN, XSIT), the layout of the quadruplets for all relative
 * depths, and the dimensions of the expanded spectral space. The tables of
 * section 2 are computed again by compute_insnl3 (see the file
 * description).
 * @param setup Settings and constants.
 * @param quadruplets Quadruplet definitions.
 * @param[out] sizes Dimensions, set if there is no error.
 * @param[out] error Error code and values of its message.
 * @return The error code (0 without error, otherwise 1000, 1001 or 1002).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSNL3 (w3snl3md.F90) by Hendrik
 * L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int compute_insnl3_sizes(const Nl3Setup &setup,
                         const Nl3Quadruplets &quadruplets, Nl3Sizes &sizes,
                         Nl3Error &error) {
  error = Nl3Error{};
  const FirstTables t = first_tables(setup, quadruplets, error);
  if (error.code == 0) {
    sizes = t.sizes;
  }
  return error.code;
}

// --- compute_insnl3 ---------------------------------------------------------
/**
 * @brief Lookup tables of the GMD (INSNL3).
 * @details Translation of INSNL3 without the allocations, which are done
 * by the Fortran code between the two calls: sections 1 and 2 (as
 * compute_insnl3_sizes), the expanded frequencies XSI and FRQ (2.g), the
 * tables QST1 to QST3 (2.h), and the tables QST4 to QST6 with the checks of
 * section 3.g (errors 1010 and 1011). The tables are not complete after an
 * error.
 * @param setup Settings and constants.
 * @param quadruplets Quadruplet definitions.
 * @param radian_frequency Radian frequencies SIG(1:NFR) (size nfr).
 * @param[out] tables Arrays to fill.
 * @param[out] error Error code and values of its message.
 * @return The error code (0 without error, otherwise 1000, 1001, 1002, 1010
 * or 1011).
 * @pre The spans of tables have the sizes given by compute_insnl3_sizes for
 * the same setup and quadruplets.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSNL3 (w3snl3md.F90) by Hendrik
 * L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int compute_insnl3(const Nl3Setup &setup, const Nl3Quadruplets &quadruplets,
                   const std::span<const float> radian_frequency,
                   const Nl3TableOutput &tables, Nl3Error &error) {
  error = Nl3Error{};
  const FirstTables t = first_tables(setup, quadruplets, error);
  if (error.code != 0) {
    return error.code;
  }
  fill_first_tables(setup, t, radian_frequency, tables);
  fill_second_tables(setup, quadruplets, t.sizes, tables, error);
  return error.code;
}

} // namespace ww4_nl3

namespace {

// --- quadruplets_from_fortran -----------------------------------------------
/**
 * @brief Non-owning views of the quadruplet definitions of the Fortran code.
 * @param setup Settings (SNLNQ).
 * @param SNLL Lambda of the quadruplets.
 * @param SNLM Mu of the quadruplets.
 * @param SNLT Delta theta of the quadruplets in degrees.
 * @param SNLCD Constants of the deep scaling.
 * @param SNLCS Constants of the shallow scaling.
 * @return The views.
 */
ww4_nl3::Nl3Quadruplets
quadruplets_from_fortran(const Nl3Setup &setup, const float *const SNLL,
                         const float *const SNLM, const float *const SNLT,
                         const float *const SNLCD,
                         const float *const SNLCS) noexcept {
  const auto nq = static_cast<std::size_t>(setup.snlnq);
  return {
      .lambda = std::span<const float>(SNLL, nq),
      .mu = std::span<const float>(SNLM, nq),
      .dtheta = std::span<const float>(SNLT, nq),
      .cd = std::span<const float>(SNLCD, nq),
      .cs = std::span<const float>(SNLCS, nq),
  };
}

/// Error code of an exception (allocation failure) in the C interfaces.
constexpr int kErrorException = 1;

} // namespace

// Layout of the structures shared with the BIND(C) types of w3snl3md.F90
static_assert(std::is_standard_layout_v<Nl3Setup>);
static_assert(std::is_standard_layout_v<Nl3Sizes>);
static_assert(std::is_standard_layout_v<Nl3Error>);
static_assert(sizeof(Nl3Error) == (3 * sizeof(int)) + (5 * sizeof(float)));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3snl3_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_nl3::compute_w3snl3.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_nl3::compute_w3snl3. Bound in w3snl3md.F90 as
 * BIND(C, name="w3snl3_cpp").
 * @param A Action density A(NTH,NFR).
 * @param XWN Wavenumbers of the expanded frequencies (NFRMAX).
 * @param XCG Group velocities of the expanded frequencies (NFRMAX).
 * @param DEPTH Water depth in m.
 * @param GRID Dimensions, settings and constants (NL3_GRID).
 * @param QST1 Lookup table QST1(16,NQA,NKD).
 * @param QST2 Lookup table QST2(16,NQA,NKD).
 * @param QST3 Lookup table QST3(6,NQA,NKD).
 * @param QST4 Lookup table QST4(16,NQA,NKD).
 * @param QST5 Lookup table QST5(16,NQA,NKD).
 * @param QST6 Lookup table QST6(16,NQA,NKD).
 * @param XSI Expanded radian frequencies (NFRMAX).
 * @param[out] S Source term S(NTH,NFR).
 * @param[out] D Diagonal term D(NTH,NFR).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void w3snl3_cpp(const float *const A, const float *const XWN,
                const float *const XCG, const float DEPTH,
                const Nl3Grid *const GRID, const int *const QST1,
                const float *const QST2, const float *const QST3,
                const int *const QST4, const float *const QST5,
                const float *const QST6, const float *const XSI, float *const S,
                float *const D) noexcept {
  const Nl3Grid &grid = *GRID;
  const auto nspec =
      static_cast<std::size_t>(grid.nth) * static_cast<std::size_t>(grid.nfr);
  const auto nfrmax = static_cast<std::size_t>(grid.nfrmax);
  const std::size_t n16 = ww4_nl3::kNumOffsets *
                          static_cast<std::size_t>(grid.nqa) *
                          static_cast<std::size_t>(grid.nkd);
  const std::size_t n6 = ww4_nl3::kNumFactors *
                         static_cast<std::size_t>(grid.nqa) *
                         static_cast<std::size_t>(grid.nkd);
  const ww4_nl3::Nl3Tables tables{
      .qst1 = std::span<const int>(QST1, n16),
      .qst2 = std::span<const float>(QST2, n16),
      .qst3 = std::span<const float>(QST3, n6),
      .qst4 = std::span<const int>(QST4, n16),
      .qst5 = std::span<const float>(QST5, n16),
      .qst6 = std::span<const float>(QST6, n16),
      .xsi = std::span<const float>(XSI, nfrmax),
  };
  const std::span<float> source_term(S, nspec);
  const std::span<float> diagonal_term(D, nspec);
  try {
    ww4_nl3::compute_w3snl3(std::span<const float>(A, nspec),
                            std::span<const float>(XWN, nfrmax),
                            std::span<const float>(XCG, nfrmax), DEPTH, grid,
                            tables, source_term, diagonal_term);
  } catch (...) {
    // allocation failure of the work arrays (see the file description)
    std::ranges::fill(source_term, 0.0F);
    std::ranges::fill(diagonal_term, 0.0F);
  }
}

// --- insnl3_sizes_cpp -------------------------------------------------------
/**
 * @brief Fortran interface to ww4_nl3::compute_insnl3_sizes.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_nl3::compute_insnl3_sizes. Bound in w3snl3md.F90 as
 * BIND(C, name="insnl3_sizes_cpp"). An exception (allocation failure of the
 * work arrays) gives the error code 1, for which INSNL3 stops the program.
 * @param SETUP Settings and constants (NL3_SETUP).
 * @param SNLL Lambda of the quadruplets (SNLNQ).
 * @param SNLM Mu of the quadruplets (SNLNQ).
 * @param SNLT Delta theta of the quadruplets in degrees (SNLNQ).
 * @param SNLCD Constants of the deep scaling (SNLNQ).
 * @param SNLCS Constants of the shallow scaling (SNLNQ).
 * @param[out] SIZES Dimensions (NL3_SIZES).
 * @param[out] ERR Error code and values of its message (NL3_ERROR).
 * @return The error code (0 without error).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int insnl3_sizes_cpp(const Nl3Setup *const SETUP, const float *const SNLL,
                     const float *const SNLM, const float *const SNLT,
                     const float *const SNLCD, const float *const SNLCS,
                     Nl3Sizes *const SIZES, Nl3Error *const ERR) noexcept {
  try {
    return ww4_nl3::compute_insnl3_sizes(
        *SETUP,
        quadruplets_from_fortran(*SETUP, SNLL, SNLM, SNLT, SNLCD, SNLCS),
        *SIZES, *ERR);
  } catch (...) {
    *ERR = Nl3Error{};
    ERR->code = kErrorException;
    return ERR->code;
  }
}

// --- insnl3_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_nl3::compute_insnl3.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_nl3::compute_insnl3. Bound in w3snl3md.F90 as
 * BIND(C, name="insnl3_cpp"). The arrays are allocated by INSNL3 with the
 * dimensions of insnl3_sizes_cpp. An exception (allocation failure of the
 * work arrays) gives the error code 1, for which INSNL3 stops the program.
 * @param SETUP Settings and constants (NL3_SETUP).
 * @param SNLL Lambda of the quadruplets (SNLNQ).
 * @param SNLM Mu of the quadruplets (SNLNQ).
 * @param SNLT Delta theta of the quadruplets in degrees (SNLNQ).
 * @param SNLCD Constants of the deep scaling (SNLNQ).
 * @param SNLCS Constants of the shallow scaling (SNLNQ).
 * @param SIG Radian frequencies SIG(1:NFR).
 * @param SIZES Dimensions from insnl3_sizes_cpp (NL3_SIZES).
 * @param[out] XSI Expanded radian frequencies (NFRMAX).
 * @param[out] FRQ Expanded frequencies in Hz (NFRMAX).
 * @param[out] QST1 Lookup table QST1(16,NQA,NKD).
 * @param[out] QST2 Lookup table QST2(16,NQA,NKD).
 * @param[out] QST3 Lookup table QST3(6,NQA,NKD).
 * @param[out] QST4 Lookup table QST4(16,NQA,NKD).
 * @param[out] QST5 Lookup table QST5(16,NQA,NKD).
 * @param[out] QST6 Lookup table QST6(16,NQA,NKD).
 * @param[out] ERR Error code and values of its message (NL3_ERROR).
 * @return The error code (0 without error).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int insnl3_cpp(const Nl3Setup *const SETUP, const float *const SNLL,
               const float *const SNLM, const float *const SNLT,
               const float *const SNLCD, const float *const SNLCS,
               const float *const SIG, const Nl3Sizes *const SIZES,
               float *const XSI, float *const FRQ, int *const QST1,
               float *const QST2, float *const QST3, int *const QST4,
               float *const QST5, float *const QST6,
               Nl3Error *const ERR) noexcept {
  const Nl3Setup &setup = *SETUP;
  const auto nfrmax = static_cast<std::size_t>(SIZES->nfrmax);
  const std::size_t n16 = ww4_nl3::kNumOffsets *
                          static_cast<std::size_t>(SIZES->nqa) *
                          static_cast<std::size_t>(setup.nkd);
  const std::size_t n6 = ww4_nl3::kNumFactors *
                         static_cast<std::size_t>(SIZES->nqa) *
                         static_cast<std::size_t>(setup.nkd);
  const ww4_nl3::Nl3TableOutput tables{
      .xsi = std::span<float>(XSI, nfrmax),
      .frq = std::span<float>(FRQ, nfrmax),
      .qst1 = std::span<int>(QST1, n16),
      .qst2 = std::span<float>(QST2, n16),
      .qst3 = std::span<float>(QST3, n6),
      .qst4 = std::span<int>(QST4, n16),
      .qst5 = std::span<float>(QST5, n16),
      .qst6 = std::span<float>(QST6, n16),
  };
  try {
    return ww4_nl3::compute_insnl3(
        setup, quadruplets_from_fortran(setup, SNLL, SNLM, SNLT, SNLCD, SNLCS),
        std::span<const float>(SIG, static_cast<std::size_t>(setup.nfr)),
        tables, *ERR);
  } catch (...) {
    *ERR = Nl3Error{};
    ERR->code = kErrorException;
    return ERR->code;
  }
}

} // extern "C"
