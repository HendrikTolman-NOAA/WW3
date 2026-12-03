/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL3_ww3.cpp
 * @brief Implementation of the single-point Generalized Multiple DIA (GMD,
 * NL3) source term routine for WAVEWATCH IV (WW4).
 * @details Translation of W3SNL3 with its embedded routines EXPAND and
 * EXPND2 of w3snl3md.F90 (declarations in NL3_ww3.h). The possible bugs that
 * are kept are also marked with a "Possible bug" comment at the
 * corresponding lines below.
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
 * tables (QST1 to QST6) for NKD relative depths, computed by INSNL3 in
 * w3snl3md.F90. The spectral space is expanded to lower and higher
 * frequencies (NFRMIN to NFRMAX) and directionally (NTHMAX extra directions
 * on each side) for relative addressing.
 *
 * Input and output spectrum: the routine takes the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). Internally the pseudo spectrum
 * 2 pi N sigma / c_g is used. The source term and the diagonal term are
 * returned on the same grid; the source term in action density form.
 *
 * Changes from the Fortran code:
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
 * Kept as in the WW3 code (please review, not tested unless stated):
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
 * precision (powf), integer powers with the multiplications of gfortran
 * (x**2 = x * x, x**11 with the chain of eleventh_power), and NINT with
 * std::lround. The order of all operations follows the Fortran expressions.
 * The scalar powf is used for all frequencies, as the Fortran code without
 * vectorization (see the possible bug on the vector powf above).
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
 * (W3SNL3, EXPAND, EXPND2) by Hendrik L. Tolman.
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
#include <span>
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

} // namespace ww4_nl3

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

} // extern "C"
