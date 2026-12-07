/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST6_ww3.cpp
 * @brief Implementation of the single-point BYDB (ST6) source term routines
 * for WAVEWATCH IV (WW4).
 * @details Translation of W3SPR6 and W3SDS6 of w3src6md.F90 and of W3SWL6 of
 * w3swldmd.F90 (first stage of the conversion of ST6; declarations in
 * ST6_ww3.h). The wind input W3SIN6 follows in a second stage. The possible
 * bugs that are kept are also marked with a "Possible bug" comment at the
 * corresponding lines below.
 *
 * Method of the mean parameters (W3SPR6): the energy, the mean frequency
 * (from the first inverse moment) and the mean wavenumber (from the inverse
 * square root of k) with the parametric tail (FTE, FTF, FTWN, as ST1), and
 * the peak frequency as the frequency weighted with the fourth power of
 * E(sigma) for a significant wave height above 0.05 m.
 *
 * Method of the dissipation (W3SDS6, Babanin et al., 2010, Rogers et al.,
 * 2012): the spectral density E(f) is compared with the threshold density
 * ET(f) = 2 pi BNT / (Cg k^3) of the saturation BNT = 0.035^2. The
 * normalised excess density (EX / ET for SDS6ET, otherwise EX / E with EX =
 * MAX(0, E - ET)) gives the inherent breaking T1 = SDS6A1 f NEX^SDS6P1 and
 * the forced dissipation T2 = SDS6A2 times the integral of NEX^SDS6P2 over
 * the lower frequencies. The diagonal term -(T1 + T2) is the same for all
 * directions.
 *
 * Method of the swell dissipation (W3SWL6, Babanin, 2011, Young et al.,
 * 2013): D = -2/3 B1 sigma SQRT(BN) with the saturation BN = ANAR A(k)
 * sigma DTH k^3 and the directional narrowness ANAR; for SWL6CSTB1 false,
 * B1 = SWL6B1 times the steepness 2 SQRT(E) k_p of the peak.
 *
 * Input and output spectrum: the routines take the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). The source terms and the
 * diagonal terms are returned on the same grid, in action density form.
 *
 * Changes from the Fortran code:
 * - The index vector IKN (first bin of each frequency, a SAVE array of the
 *   module, OpenMP THREADPRIVATE) is not used; the bins are addressed
 *   directly. The checks of its size, which cannot fail, are removed.
 * - In W3SDS6, the two branches for SDS6ET false (all densities above the
 *   limit, or a test for each frequency) give the same result and are one
 *   loop with the test for each frequency.
 * - The S switch code (subroutine tracing) and the T6 test output are
 *   removed. The unused routine W3SWL4 of w3swldmd.F90 (not called by WW3)
 *   is removed from the Fortran code.
 * - If the work arrays cannot be allocated, the C interfaces return 1 and
 *   the Fortran code writes a message and stops the program.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: in W3SDS6 the bandwidths DFII are set again to DSII / TPI
 *   for each frequency IK of the integral of T2, and only DFII(IK) is
 *   multiplied with the correction XFAC, so that the integral to IK uses
 *   the uncorrected bandwidths of the lower frequencies.
 * - In W3SDS6 the directional narrowness ANAR is 1 (the computation of the
 *   narrowness is not used), and the bandwidths of the first and last
 *   frequencies of T2 are not corrected.
 * - W3SWL6 uses the first maximum of A(k) (MAXLOC) for the peak wavenumber,
 *   and no dissipation for A(k) <= 1E-30.
 * - The Fortran documentation of W3SPR6 lists all arguments as INTENT(INOUT)
 *   (they are INTENT(IN) and INTENT(OUT)).
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. x**3 and x**4 with constant powers use the multiplications
 * of gfortran ((x * x) * x and (x * x) * (x * x)), x**N with a variable
 * integer power N the repeated squaring of gfortran (__powisf2), SUM and
 * MAXVAL are sequential loops, MAX(c, x) and MAX(x, c) with a constant c are
 * std::max(c, x), and the order of the operations follows the Fortran
 * expressions. The Fortran reference of the comparison is compiled without
 * vectorization (as for ST4).
 *
 * References:
 * - Babanin, A. V., K. N. Tsagareli, I. R. Young and D. J. Walker, 2010:
 *   Numerical investigation of spectral evolution of wind waves. Part II:
 *   Dissipation term and evolution tests. J. Phys. Oceanogr., 40, 667-683.
 * - Babanin, A. V., 2011: Breaking and Dissipation of Ocean Surface Waves.
 *   Cambridge University Press.
 * - Rogers, W. E., A. V. Babanin and D. W. Wang, 2012: Observation-consistent
 *   input and whitecapping dissipation in a model for wind-generated surface
 *   waves: Description and simple calculations. J. Atmos. Oceanic Technol.,
 *   29, 1329-1346.
 * - Young, I. R., A. V. Babanin and S. Zieger, 2013: The decay rate of ocean
 *   swell observed by altimeter. J. Phys. Oceanogr., 43, 2322-2333.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section ST6.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src6md.F90
 * (W3SPR6, W3SDS6) by S. Zieger and Q. Liu, and w3swldmd.F90 (W3SWL6) by
 * H. L. Tolman and S. Zieger.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

// Local
#include "ST6_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_st6 {

namespace {

/// Significant wave height above which the peak frequency is computed.
constexpr float kMinWaveHeight = 0.05F;
/// Saturation threshold of the dissipation (0.035**2).
constexpr float kSaturation = 0.035F * 0.035F;
/// Lower limit of the largest action density for the narrowness.
constexpr float kMinAction = 1.0E-34F;
/// Lower limit of A(k) for the swell dissipation.
constexpr float kMinBandAction = 1.E-30F;

// --- cube -------------------------------------------------------------------
/**
 * @brief x**3 with the multiplications of gfortran.
 * @param x The value.
 * @return (x * x) * x.
 */
constexpr float cube(const float x) noexcept { return x * x * x; }

// --- fourth_power -----------------------------------------------------------
/**
 * @brief x**4 with the multiplications of gfortran.
 * @param x The value.
 * @return (x * x) * (x * x).
 */
constexpr float fourth_power(const float x) noexcept {
  const float x2 = x * x;
  return x2 * x2;
}

// --- integer_power ----------------------------------------------------------
/**
 * @brief Real value to a variable integer power, as gfortran (__powisf2 of
 * libgcc, as in ST4_ww3.cpp).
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

// --- maxval -----------------------------------------------------------------
/**
 * @brief MAXVAL of gfortran: the largest value, ignoring NaN unless all
 * values are NaN (as in ST4_ww3.cpp).
 * @param values The values.
 * @return The largest value.
 */
float maxval(const std::span<const float> values) noexcept {
  std::size_t i = 0;
  while (i < values.size() && std::isnan(values[i])) {
    ++i;
  }
  if (i == values.size()) {
    return values.empty() ? -std::numeric_limits<float>::max()
                          : std::numeric_limits<float>::quiet_NaN();
  }
  float result = values[i];
  for (++i; i < values.size(); ++i) {
    result = std::max(result, values[i]);
  }
  return result;
}

// --- maxloc -----------------------------------------------------------------
/**
 * @brief MAXLOC of gfortran: the index of the first largest value, ignoring
 * NaN (the first index if all values are NaN).
 * @param values The values (not empty).
 * @return The 0-based index.
 */
std::size_t maxloc(const std::span<const float> values) noexcept {
  std::size_t i = 0;
  while (i < values.size() && std::isnan(values[i])) {
    ++i;
  }
  if (i == values.size()) {
    return 0;
  }
  std::size_t best = i;
  for (++i; i < values.size(); ++i) {
    if (values[i] > values[best]) {
      best = i;
    }
  }
  return best;
}

// --- band_sum ---------------------------------------------------------------
/**
 * @brief SUM(A(:,IK)) of a frequency band (sequential).
 * @param a Action density (size nspec).
 * @param nth Number of directions.
 * @param ik Frequency index (0-based).
 * @return The sum over the directions.
 */
float band_sum(const std::span<const float> a, const std::size_t nth,
               const std::size_t ik) noexcept {
  float sum = 0.0F;
  for (std::size_t ith = 0; ith < nth; ++ith) {
    sum = sum + a[ith + (nth * ik)];
  }
  return sum;
}

} // namespace

// --- compute_w3spr6 ---------------------------------------------------------
/**
 * @brief Mean wave parameters for ST6 (W3SPR6).
 * @details Translation of W3SPR6, see the file description.
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and bandwidths (sig, dden, dsii).
 * @return The mean parameters.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SPR6 (w3src6md.F90) by S.
 * Zieger.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
St6MeanParameters compute_w3spr6(const std::span<const float> action_density,
                                 const std::span<const float> group_velocity,
                                 const std::span<const float> wavenumber,
                                 const St6Grid &grid, const St6Bins &bins) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  std::vector<float> eb(nk);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    eb[ik] =
        band_sum(action_density, nth, ik) * bins.dden[ik] / group_velocity[ik];
  }
  St6MeanParameters m{};
  m.amax = maxval(action_density);
  float emean = 0.0F;
  float fmean = 0.0F;
  float wnmean = 0.0F;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    emean = emean + eb[ik];
  }
  for (std::size_t ik = 0; ik < nk; ++ik) {
    fmean = fmean + (eb[ik] / bins.sig[ik]);
  }
  for (std::size_t ik = 0; ik < nk; ++ik) {
    wnmean = wnmean + (eb[ik] / std::sqrt(wavenumber[ik]));
  }
  // Add tail beyond discrete spectrum and get mean parameters
  const float eband = eb[nk - 1] / bins.dden[nk - 1];
  emean = emean + (eband * grid.fte);
  fmean = fmean + (eband * grid.ftf);
  wnmean = wnmean + (eband * grid.ftwn);
  fmean = grid.tpiinv * emean / std::max(1.0E-7F, fmean);
  const float r = emean / std::max(1.0E-7F, wnmean);
  wnmean = r * r;
  // Peak frequency from the fourth power of E(sigma)
  float fp = 0.0;
  if (4.0F * std::sqrt(emean) > kMinWaveHeight) {
    for (std::size_t ik = 0; ik < nk; ++ik) {
      eb[ik] = band_sum(action_density, nth, ik) * bins.sig[ik] /
               group_velocity[ik] * grid.dth;
    }
    float num = 0.0F;
    for (std::size_t ik = 0; ik < nk; ++ik) {
      num = num + (bins.sig[ik] * fourth_power(eb[ik]) * bins.dsii[ik]);
    }
    float den = 0.0F;
    for (std::size_t ik = 0; ik < nk; ++ik) {
      den = den + (fourth_power(eb[ik]) * bins.dsii[ik]);
    }
    fp = num / std::max(1E-10F, den);
    fp = fp * grid.tpiinv;
  }
  m.emean = emean;
  m.fmean = fmean;
  m.wnmean = wnmean;
  m.fp = fp;
  return m;
}

// --- compute_w3sds6 ---------------------------------------------------------
/**
 * @brief ST6 dissipation for one spatial point (W3SDS6).
 * @details Translation of W3SDS6: (1) the spectral density, the threshold
 * density and the normalised excess density, (2) the inherent breaking T1
 * and the forced dissipation T2, and (3) the diagonal term for all
 * directions, see the file description.
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and bandwidths (sig2, dsii).
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SDS6 (w3src6md.F90) by S.
 * Zieger and Q. Liu.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
void compute_w3sds6(const std::span<const float> action_density,
                    const std::span<const float> group_velocity,
                    const std::span<const float> wavenumber,
                    const St6Grid &grid, const St6Bins &bins,
                    const std::span<float> source_term,
                    const std::span<float> diagonal_term) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const float anar = 1.0; // directional narrowness (not used)
  std::vector<float> edens(nk);
  std::vector<float> etdens(nk);
  std::vector<float> exdens(nk);
  std::vector<float> nexdens(nk, 0.0F);
  // 1. Spectral densities E(f), ET(f) and EX(f)
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const float sig = bins.sig2[nth * ik]; // SIG2(IKN(IK))
    etdens[ik] = (grid.tpi * kSaturation) /
                 (anar * group_velocity[ik] * cube(wavenumber[ik]));
    edens[ik] = band_sum(action_density, nth, ik) * grid.tpi * sig * grid.dth /
                group_velocity[ik];
    exdens[ik] = std::max(0.0F, edens[ik] - etdens[ik]);
  }
  if (grid.sds6et != 0) {
    // normalise by threshold spectral density
    for (std::size_t ik = 0; ik < nk; ++ik) {
      nexdens[ik] = exdens[ik] / etdens[ik];
    }
  } else {
    // normalise by spectral density (the two branches of the Fortran code
    // give the same result)
    const float edensmax = maxval(edens) * 1E-5F;
    for (std::size_t ik = 0; ik < nk; ++ik) {
      if (edens[ik] > edensmax) {
        nexdens[ik] = exdens[ik] / edens[ik];
      }
    }
  }
  // 2. Inherent breaking T1 and forced dissipation T2
  std::vector<float> t1(nk);
  std::vector<float> adf(nk);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const float freq = bins.sig2[nth * ik] / grid.tpi;
    t1[ik] =
        grid.sds6a1 * anar * freq * integer_power(nexdens[ik], grid.sds6p1);
    adf[ik] = anar * integer_power(nexdens[ik], grid.sds6p2);
  }
  const float xfac =
      (1.0F - (1.0F / grid.xfr)) / (grid.xfr - (1.0F / grid.xfr));
  std::vector<float> t12(nk);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    // Possible bug (kept): DFII = DSII / TPI is set again for each IK, and
    // only DFII(IK) is corrected (see the file description)
    float sum = 0.0F;
    for (std::size_t j = 0; j <= ik; ++j) {
      float dfii = bins.dsii[j] / grid.tpi;
      if (j == ik && ik > 0 && ik + 1 < nk) {
        dfii = dfii * xfac;
      }
      sum = sum + (adf[j] * dfii);
    }
    const float t2 = grid.sds6a2 * sum;
    t12[ik] = -1.0F * (std::max(0.0F, t1[ik]) + std::max(0.0F, t2));
  }
  // 3. Diagonal term for all directions and source term
  for (std::size_t ik = 0; ik < nk; ++ik) {
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      diagonal_term[is] = t12[ik];
      source_term[is] = t12[ik] * action_density[is];
    }
  }
}

// --- compute_w3swl6 ---------------------------------------------------------
/**
 * @brief ST6 swell dissipation for one spatial point (W3SWL6).
 * @details Translation of W3SWL6 of w3swldmd.F90, see the file description.
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and integration factors (sig, dden).
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SWL6 (w3swldmd.F90) by H. L.
 * Tolman and S. Zieger.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
void compute_w3swl6(const std::span<const float> action_density,
                    const std::span<const float> group_velocity,
                    const std::span<const float> wavenumber,
                    const St6Grid &grid, const St6Bins &bins,
                    const std::span<float> source_term,
                    const std::span<float> diagonal_term) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  // Action density as function of wavenumber, and directional narrowness
  std::vector<float> aband(nk);
  std::vector<float> bn(nk);
  std::vector<float> k(nth);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    aband[ik] = band_sum(action_density, nth, ik);
    const std::span<const float> band = action_density.subspan(nth * ik, nth);
    const float kmax = maxval(band);
    for (std::size_t ith = 0; ith < nth; ++ith) {
      k[ith] = kmax < kMinAction ? 1.F : band[ith] / kmax;
    }
    float ksum = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      ksum = ksum + k[ith];
    }
    const float anar = 1.0F / (ksum * grid.dth);
    bn[ik] =
        anar * (aband[ik] * bins.sig[ik] * grid.dth) * cube(wavenumber[ik]);
  }
  float b1 = grid.swl6b1; // empirical constant from the namelist
  if (grid.swl6cstb1 == 0) {
    const std::size_t ip = maxloc(aband); // index of the peak
    float e = 0.0F;
    for (std::size_t ik = 0; ik < nk; ++ik) {
      e = e + (aband[ik] * bins.dden[ik] / group_velocity[ik]);
    }
    b1 = grid.swl6b1 * (2.F * std::sqrt(e) * wavenumber[ip]);
  }
  for (std::size_t ik = 0; ik < nk; ++ik) {
    float ddis = 0.0F;
    if (aband[ik] > kMinBandAction) {
      ddis = -(2.F / 3.F) * b1 * bins.sig[ik] * std::sqrt(bn[ik]);
    }
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      diagonal_term[is] = ddis;
      source_term[is] = ddis * action_density[is];
    }
  }
}

} // namespace ww4_st6

// Layout of the structures shared with the BIND(C) types of w3src6md.F90
static_assert(std::is_standard_layout_v<St6Grid>);
static_assert(std::is_standard_layout_v<St6MeanParameters>);
static_assert(sizeof(St6Grid) == (7 * sizeof(int)) + (10 * sizeof(float)));
static_assert(sizeof(St6MeanParameters) == 5 * sizeof(float));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3spr6_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st6::compute_w3spr6.
 * @details Bound in w3src6md.F90 as BIND(C, name="w3spr6_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param DSII Frequency bandwidths DSII(1:NK).
 * @param[out] MEAN Results (ST6_MEAN).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3spr6_cpp(const float *const A, const float *const CG,
               const float *const WN, const St6Grid *const GRID,
               const float *const SIG, const float *const DDEN,
               const float *const DSII,
               St6MeanParameters *const MEAN) noexcept {
  const St6Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st6::St6Bins bins{
      .sig = std::span<const float>(SIG, nk),
      .sig2 = {},
      .dden = std::span<const float>(DDEN, nk),
      .dsii = std::span<const float>(DSII, nk),
  };
  try {
    *MEAN = ww4_st6::compute_w3spr6(std::span<const float>(A, nspec),
                                    std::span<const float>(CG, nk),
                                    std::span<const float>(WN, nk), grid, bins);
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- w3sds6_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st6::compute_w3sds6.
 * @details Bound in w3src6md.F90 as BIND(C, name="w3sds6_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DSII Frequency bandwidths DSII(1:NK).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3sds6_cpp(const float *const A, const float *const CG,
               const float *const WN, const St6Grid *const GRID,
               const float *const SIG2, const float *const DSII, float *const S,
               float *const D) noexcept {
  const St6Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st6::St6Bins bins{
      .sig = {},
      .sig2 = std::span<const float>(SIG2, nspec),
      .dden = {},
      .dsii = std::span<const float>(DSII, nk),
  };
  try {
    ww4_st6::compute_w3sds6(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(WN, nk), grid, bins, std::span<float>(S, nspec),
        std::span<float>(D, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- w3swl6_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st6::compute_w3swl6.
 * @details Bound in w3swldmd.F90 as BIND(C, name="w3swl6_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3swl6_cpp(const float *const A, const float *const CG,
               const float *const WN, const St6Grid *const GRID,
               const float *const SIG, const float *const DDEN, float *const S,
               float *const D) noexcept {
  const St6Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st6::St6Bins bins{
      .sig = std::span<const float>(SIG, nk),
      .sig2 = {},
      .dden = std::span<const float>(DDEN, nk),
      .dsii = {},
  };
  try {
    ww4_st6::compute_w3swl6(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(WN, nk), grid, bins, std::span<float>(S, nspec),
        std::span<float>(D, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
