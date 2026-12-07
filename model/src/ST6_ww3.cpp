/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST6_ww3.cpp
 * @brief Implementation of the single-point BYDB (ST6) source term routines
 * for WAVEWATCH IV (WW4).
 * @details Translation of W3SPR6, W3SIN6 (with LFACTOR, TAU_WAVE_ATMOS and
 * TAUWINDS) and W3SDS6 of w3src6md.F90 and of W3SWL6 of w3swldmd.F90
 * (declarations in ST6_ww3.h). The possible bugs that are kept are also
 * marked with a "Possible bug" comment at the corresponding lines below.
 *
 * Method of the mean parameters (W3SPR6): the energy, the mean frequency
 * (from the first inverse moment) and the mean wavenumber (from the inverse
 * square root of k) with the parametric tail (FTE, FTF, FTWN, as ST1), and
 * the peak frequency as the frequency weighted with the fourth power of
 * E(sigma) for a significant wave height above 0.05 m.
 *
 * Method of the wind input (W3SIN6, Donelan et al., 2006, Rogers et al.,
 * 2012): the growth rate D = DAIR / DWAT sigma (2.8 - (1 + TANH(10 SQRT(BN)
 * W - 11))) SQRT(BN) W with W = MAX(0, UPROXY / c COS(theta - USDIR) - 1)**2,
 * the proxy wind speed UPROXY = SIN6WS USTAR and the saturation BN = ANAR
 * A(sigma) k^3 of each frequency. LFACTOR extends the input spectrum to 10 Hz
 * (S(f) proportional to f^-2) and iterates a reduction factor L(f) = MIN(1,
 * EXP((1 - UPROXY / c) RTAU)) until the total stress (viscous and wave
 * supported) matches TAU_TOT = DAIR USTAR^2 (relative error below 1.54E-4,
 * at most 80 iterations). The Charnock parameter is CHKMIN / SQRT(1 -
 * MIN(TAU_W / TAU_TOT, 0.99)), with the optional wind speed cap of CHKMIN
 * (Breivik et al., 2022). For SIN6A0 > 0 the negative input of adverse winds
 * (W with MIN instead of MAX, scaled with SIN6A0) is subtracted, and
 * TAU_WAVE_ATMOS gives its stress (waves to atmosphere).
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
 * - The 10 Hz grid of LFACTOR and TAU_WAVE_ATMOS (IK10Hz, SIG10Hz, DSII10Hz
 *   and the size MK10Hz, SAVE arrays of the module, OpenMP THREADPRIVATE) is
 *   computed for each call, and IRANGE and RRANGE are removed. For a single
 *   grid this gives the same values. The Fortran code computed the grid in
 *   the first call only, so that with several grids (ww3_multi) all grids
 *   used the 10 Hz grid of the first one, or the program stopped if the
 *   number of frequencies to 10 Hz differed (check of MK10Hz); the C++ code
 *   uses the grid of the actual call.
 * - LFACTOR does not write its warning; it returns the status of the
 *   iteration (St6WindOutput), and W3SIN6 of the Fortran code writes the
 *   warning (format 280, with the time of STME21) as before.
 * - The time string of LFACTOR (STME21) is only computed in the Fortran code
 *   for the warning, and the unused UCINV10Hz of TAU_WAVE_ATMOS and the
 *   unused drag coefficient CD of W3SIN6 are not passed or computed.
 * - In W3SDS6, the two branches for SDS6ET false (all densities above the
 *   limit, or a test for each frequency) give the same result and are one
 *   loop with the test for each frequency.
 * - The S switch code (subroutine tracing) and the T6 test output (of
 *   W3SDS6 and of W3SIN6 with LFACTOR) are removed. The unused routine W3SWL4
 * of w3swldmd.F90 (not called by WW3) is removed from the Fortran code.
 * - If the work arrays cannot be allocated, the C interfaces return 1 and
 *   the Fortran code writes a message and stops the program.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: LFACTOR reports the warning of the iteration limit (IK >=
 *   ITERMAX) also when the iteration converges in the last iteration (IK =
 *   ITERMAX = 80).
 * - Possible bug: the inverse phase speed of the extension to 10 Hz is
 *   sigma * 0.101978 (deep water) instead of sigma / GRAV (1 / 9.806 =
 *   0.1019784...).
 * - Possible bug: for USTAR = 0 (TAU_TOT = 0) the relative error ERR and
 *   the Charnock parameter divide by zero.
 * - In LFACTOR and TAU_WAVE_ATMOS with the extension to 10 Hz, the
 *   frequencies and bandwidths of the resolved part are the geometric ones
 *   (SIG(1) XFR**(IK-1)), not SIG and DSII of the grid. TAU_WAVE_ATMOS sets
 *   DSII10Hz again for each call (same values).
 * - The bandwidths DSII of W3SIN6 are DDEN2 / DTH / SIG2 (not DSII of
 *   W3GDATMD).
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
 * Fortran code. x**2, x**3 and x**4 with constant powers use the
 * multiplications of gfortran (x * x, (x * x) * x and (x * x) * (x * x)), x**N
 * with a variable integer power N the repeated squaring of gfortran
 * (__powisf2), SUM and MAXVAL are sequential loops, MAX(c, x) and MAX(x, c)
 * with a constant c are std::max(c, x) (MIN likewise), MIN(a, b) of two
 * variables the code of gfortran (b if b < a or a is NaN, else a), SIGN(1., x)
 * is std::copysign, and the order of the operations follows the Fortran
 * expressions. The Fortran reference of the comparison is compiled without
 * vectorization (as for ST4).
 *
 * References:
 * - Breivik, O., J.-R. Bidlot, et al., 2022: The impact of a reduced high-wind
 *   Charnock parameter on wave growth with application to the North Sea, the
 *   Norwegian Sea, and the Arctic Ocean. J. Geophys. Res. Oceans, 127.
 * - Donelan, M. A., A. V. Babanin, I. R. Young and M. L. Banner, 2006: Wave-
 *   follower field measurements of the wind-input spectral function. Part II:
 *   Parameterization of the wind input. J. Phys. Oceanogr., 36, 1672-1689.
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
 * (W3SPR6, W3SIN6, W3SDS6) by S. Zieger and Q. Liu, and w3swldmd.F90 (W3SWL6)
 * by H. L. Tolman and S. Zieger.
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
/// Upper frequency limit (Hz) of the extension of LFACTOR (FRQMAX).
constexpr float kMaxFrequency = 10.F;
/// Maximum number of iterations of LFACTOR (ITERMAX).
constexpr int kMaxIterations = 80;
/// Convergence limit of the relative stress error of LFACTOR.
constexpr float kMaxStressError = 1.54E-4F;
/// Inverse phase speed per radian frequency of the extension (1 / GRAV).
constexpr float kDeepWaterCinv = 0.101978F;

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

// --- fortran_min ------------------------------------------------------------
/**
 * @brief MIN(a, b) of two variables as gfortran: b if b < a or a is NaN,
 * else a.
 * @param a The first argument.
 * @param b The second argument.
 * @return The minimum.
 */
float fortran_min(const float a, const float b) noexcept {
  return (b < a || std::isnan(a)) ? b : a;
}

// --- TenHzGrid --------------------------------------------------------------
/**
 * @brief Frequency grid of LFACTOR and TAU_WAVE_ATMOS, extended to 10 Hz
 * (SIG10Hz, DSII10Hz).
 */
struct TenHzGrid {
  std::vector<float> sig;  ///< Radian frequencies (SIG10Hz).
  std::vector<float> dsii; ///< Frequency bandwidths in rad (DSII10Hz).
};

// --- ten_hz_grid ------------------------------------------------------------
/**
 * @brief The frequency grid extended to 10 Hz (part 0 of LFACTOR and
 * TAU_WAVE_ATMOS).
 * @details NK10Hz = MAX(NK, CEILING(LOG(10 / (SIG(1) / TPI)) / LOG(XFR)) +
 * 1). If NK10Hz > NK, the frequencies are SIG(1) XFR**(IK-1) with the
 * bandwidths 0.5 SIG (XFR - 1 / XFR) (half bandwidths at the first and last
 * frequencies), otherwise SIG and DSII.
 * @param grid Settings and constants.
 * @param sig Radian frequencies SIG (size nk).
 * @param dsii Frequency bandwidths DSII (size nk).
 * @return The grid (size NK10Hz).
 */
TenHzGrid ten_hz_grid(const St6Grid &grid, const std::span<const float> sig,
                      const std::span<const float> dsii) {
  const float xfr = grid.xfr;
  const int nk10 = std::max(
      grid.nk,
      static_cast<int>(std::ceil(std::log(kMaxFrequency / (sig[0] / grid.tpi)) /
                                 std::log(xfr))) +
          1);
  TenHzGrid g;
  if (grid.nk < nk10) {
    const auto n = static_cast<std::size_t>(nk10);
    g.sig.resize(n);
    g.dsii.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      // IK10Hz = 1, ..., NK10Hz as REAL (RRANGE)
      const auto ik10 = static_cast<float>(i + 1);
      g.sig[i] = sig[0] * std::pow(xfr, ik10 - 1.0F);
      g.dsii[i] = 0.5F * g.sig[i] * (xfr - (1.0F / xfr));
    }
    // The first and last frequency bin
    g.dsii[0] = 0.5F * g.sig[0] * (xfr - 1.0F);
    g.dsii[n - 1] = 0.5F * g.sig[n - 1] * (xfr - 1.0F) / xfr;
  } else {
    g.sig.assign(sig.begin(), sig.end());
    g.dsii.assign(dsii.begin(), dsii.end());
  }
  return g;
}

// --- tauwinds ---------------------------------------------------------------
/**
 * @brief Wind stress from the wind input (TAUWINDS): GRAV DWAT SUM(S(sigma)
 * CINV DSII).
 * @param grid Settings and constants (grav, dwat).
 * @param sdens Input spectrum S(sigma) (size NK10Hz).
 * @param cinv Inverse phase speeds (size NK10Hz).
 * @param dsii Frequency bandwidths in rad (size NK10Hz).
 * @return The stress.
 */
float tauwinds(const St6Grid &grid, const std::span<const float> sdens,
               const std::span<const float> cinv,
               const std::span<const float> dsii) noexcept {
  float sum = 0.0F;
  for (std::size_t i = 0; i < sdens.size(); ++i) {
    sum = sum + (sdens[i] * cinv[i] * dsii[i]);
  }
  return grid.grav * grid.dwat * sum;
}

// --- Extension --------------------------------------------------------------
/**
 * @brief Input spectra and inverse phase speeds on the 10 Hz grid.
 */
struct Extension {
  std::vector<float> sdens;  ///< Non-directional S(sigma) (SDENS10Hz).
  std::vector<float> sdensx; ///< x component (SDENSX10Hz).
  std::vector<float> sdensy; ///< y component (SDENSY10Hz).
  std::vector<float> cinv;   ///< Inverse phase speeds (CINV10Hz).
};

// --- extend -----------------------------------------------------------------
/**
 * @brief Extension of the spectra to 10 Hz (part 1 of LFACTOR and
 * TAU_WAVE_ATMOS), with S(f) proportional to f**(-2) beyond NK.
 * @param nk Number of resolved frequencies.
 * @param g The 10 Hz grid.
 * @param cinv Inverse phase speeds (size nk).
 * @param[in,out] e Spectra, filled for 1 to NK on input (sdens may be
 * empty); resized to NK10Hz and completed.
 */
void extend(const std::size_t nk, const TenHzGrid &g,
            const std::span<const float> cinv, Extension &e) {
  const std::size_t n = g.sig.size();
  e.cinv.assign(cinv.begin(), cinv.end());
  e.cinv.resize(n);
  const bool with_sdens = !e.sdens.empty();
  if (with_sdens) {
    e.sdens.resize(n);
  }
  e.sdensx.resize(n);
  e.sdensy.resize(n);
  for (std::size_t i = nk; i < n; ++i) {
    // Possible bug (kept): 0.101978 instead of 1 / GRAV
    e.cinv[i] = g.sig[i] * kDeepWaterCinv;
    const float r = g.sig[nk - 1] / g.sig[i];
    if (with_sdens) {
      e.sdens[i] = e.sdens[nk - 1] * (r * r);
    }
    e.sdensx[i] = e.sdensx[nk - 1] * (r * r);
    e.sdensy[i] = e.sdensy[nk - 1] * (r * r);
  }
}

// --- SinPoint ---------------------------------------------------------------
/**
 * @brief Frequency arrays of W3SIN6 for one spatial point (size nk).
 */
struct SinPoint {
  std::vector<float> sig;    ///< Radian frequencies (SIG).
  std::vector<float> dsii;   ///< Frequency bandwidths in rad (DSII).
  std::vector<float> cinv;   ///< Inverse phase speeds (CINV).
  std::vector<float> sqrtbn; ///< Root of the saturation (SQRTBN).
};

// --- sin_point --------------------------------------------------------------
/**
 * @brief Frequency arrays and saturation of W3SIN6 (parts 0 to 3).
 * @details SIG, DSII = DDEN2 / DTH / SIG2 and CINV of the first bin of each
 * frequency (IKN), the 1-D action density A(sigma) = SUM(A) SIG DTH, the
 * directional narrowness ANAR of the spectrum normalised with its maximum
 * (1 for a maximum below 1E-34), and SQRTBN = SQRT(ANAR A(sigma) k**3).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param wavenumber Wavenumber of each bin WN2 (size nspec).
 * @param grid Settings and constants.
 * @param bins Spectral grid of each bin (sig2, dden2).
 * @param cinv2 Inverse phase speed of each bin (size nspec).
 * @return The frequency arrays (size nk).
 */
SinPoint sin_point(const std::span<const float> action_density,
                   const std::span<const float> wavenumber, const St6Grid &grid,
                   const St6SinBins &bins, const std::span<const float> cinv2) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  SinPoint p;
  p.sig.resize(nk);
  p.dsii.resize(nk);
  p.cinv.resize(nk);
  p.sqrtbn.resize(nk);
  std::vector<float> k(nth);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const std::size_t i0 = nth * ik; // IKN(IK)
    p.sig[ik] = bins.sig2[i0];
    p.dsii[ik] = bins.dden2[i0] / grid.dth / bins.sig2[i0];
    p.cinv[ik] = cinv2[i0];
    const float adensig =
        band_sum(action_density, nth, ik) * p.sig[ik] * grid.dth;
    const std::span<const float> band = action_density.subspan(i0, nth);
    const float kmax = maxval(band);
    for (std::size_t ith = 0; ith < nth; ++ith) {
      k[ith] = kmax < kMinAction ? 1.F : band[ith] / kmax;
    }
    float ksum = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      ksum = ksum + k[ith];
    }
    const float anar = 1.0F / (ksum * grid.dth); // directional narrowness
    p.sqrtbn[ik] = std::sqrt(anar * adensig * cube(wavenumber[i0]));
  }
  return p;
}

// --- input_spectrum ---------------------------------------------------------
/**
 * @brief Input spectrum S(theta, sigma) = S SIG2 / CG of W3SIN6 (SDENSIG).
 * @param grid Settings and constants.
 * @param source_term Source term S (size nspec).
 * @param sig2 Radian frequency of each bin (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param[out] sdensig The input spectrum (size nspec).
 */
void input_spectrum(const St6Grid &grid,
                    const std::span<const float> source_term,
                    const std::span<const float> sig2,
                    const std::span<const float> group_velocity,
                    std::vector<float> &sdensig) noexcept {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      sdensig[is] = source_term[is] * sig2[is] / group_velocity[ik];
    }
  }
}

// --- lfactor ----------------------------------------------------------------
/**
 * @brief Reduction factor of the wind input to match the total stress
 * (LFACTOR), and the Charnock parameter.
 * @details See the file description. The status of the iteration is
 * returned in out (noconv and the stresses of the last iteration).
 * @param grid Settings and constants.
 * @param wind Wind input.
 * @param bins Spectral grid of each bin (ecos, esin).
 * @param sdensig Input spectrum S(theta, sigma) (size nspec).
 * @param p Frequency arrays (sig, dsii, cinv).
 * @param[out] out Stresses (tauwx, tauwy), Charnock parameter and status.
 * @return The reduction factors LFACT (size nk).
 */
std::vector<float> lfactor(const St6Grid &grid, const St6Wind &wind,
                           const St6SinBins &bins,
                           const std::span<const float> sdensig,
                           const SinPoint &p, St6WindOutput &out) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const float u10 = wind.uabs;
  // 0-1. Extend the spectra to 10 Hz, positive part only for x and y
  const TenHzGrid g = ten_hz_grid(grid, p.sig, p.dsii);
  Extension e;
  e.sdens.resize(nk);
  e.sdensx.resize(nk);
  e.sdensy.resize(nk);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    float sum = 0.0F;
    float sumx = 0.0F;
    float sumy = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      sum = sum + sdensig[is];
      sumx = sumx + (std::max(0.0F, sdensig[is]) * bins.ecos[is]);
      sumy = sumy + (std::max(0.0F, sdensig[is]) * bins.esin[is]);
    }
    e.sdens[ik] = sum * grid.dth;
    e.sdensx[ik] = sumx * grid.dth;
    e.sdensy[ik] = sumy * grid.dth;
  }
  extend(nk, g, p.cinv, e);
  const std::size_t n = g.sig.size();
  // 2. Total, viscous and wave supported stresses
  const float tau_tot = wind.ustar * wind.ustar * wind.dair;
  float tau_vis =
      std::max(0.0F, -(5.0E-5F * u10) + 1.1E-3F) * (u10 * u10) * wind.dair;
  tau_vis = fortran_min(0.95F * tau_tot, tau_vis);
  const float tauvx = tau_vis * std::cos(wind.usdir);
  const float tauvy = tau_vis * std::sin(wind.usdir);
  float tauwx = tauwinds(grid, e.sdensx, e.cinv, g.dsii);
  float tauwy = tauwinds(grid, e.sdensy, e.cinv, g.dsii);
  float tau_nnd = tauwinds(grid, e.sdens, e.cinv, g.dsii);
  float tau_wav = std::sqrt((tauwx * tauwx) + (tauwy * tauwy));
  float taux = tauvx + tauwx;
  float tauy = tauvy + tauwy;
  float tau = std::sqrt((taux * taux) + (tauy * tauy));
  float err = (tau - tau_tot) / tau_tot; // Possible bug (kept): USTAR = 0
  // 3. Reduced input L(f) S(f) to satisfy TAU <= TAU_TOT
  std::vector<float> lf(n, 1.0F);
  out.noconv = 0;
  if (tau > tau_tot) {
    bool overshot = false;
    float rtau = err / 90.F;
    float drtau = 2.0F;
    int sign_new = static_cast<int>(std::copysign(1.0F, err));
    const float uproxy = grid.sin6ws * wind.ustar;
    std::vector<float> ucinv(n);
    for (std::size_t i = 0; i < n; ++i) {
      ucinv[i] = 1.0F - (uproxy * e.cinv[i]);
    }
    std::vector<float> sd(n);
    std::vector<float> sdx(n);
    std::vector<float> sdy(n);
    int ik = 1;
    for (; ik <= kMaxIterations; ++ik) {
      for (std::size_t i = 0; i < n; ++i) {
        lf[i] = std::min(1.0F, std::exp(ucinv[i] * rtau));
        sd[i] = e.sdens[i] * lf[i];
        sdx[i] = e.sdensx[i] * lf[i];
        sdy[i] = e.sdensy[i] * lf[i];
      }
      tau_nnd = tauwinds(grid, sd, e.cinv, g.dsii);
      tauwx = tauwinds(grid, sdx, e.cinv, g.dsii);
      tauwy = tauwinds(grid, sdy, e.cinv, g.dsii);
      tau_wav = std::sqrt((tauwx * tauwx) + (tauwy * tauwy));
      taux = tauvx + tauwx;
      tauy = tauvy + tauwy;
      tau = std::sqrt((taux * taux) + (tauy * tauy));
      err = (tau - tau_tot) / tau_tot;
      const int sign_old = sign_new;
      sign_new = static_cast<int>(std::copysign(1.0F, err));
      // Slow down DRTAU when overshot
      if (sign_new != sign_old) {
        overshot = true;
      }
      if (overshot) {
        drtau = std::max(1.00010F, 0.5F * (1.0F + drtau));
      }
      rtau = rtau * integer_power(drtau, sign_new);
      if (std::abs(err) < kMaxStressError) {
        break;
      }
    }
    // Possible bug (kept): also set for convergence in the last iteration
    out.noconv = ik >= kMaxIterations ? 1 : 0;
  }
  // 4. Sea-state dependent Charnock parameter with wind speed cap
  float chkmin = grid.sin6chkmin;
  if (grid.sin6flcap != 0) {
    chkmin = grid.sin6chkinf +
             (0.5F * (grid.sin6chkmin - grid.sin6chkinf) *
              (1.0F - std::tanh((u10 - grid.sin6chkcap) / grid.sin6chksig)));
  }
  out.charn = chkmin / std::sqrt(1.0F - std::min(0.99F, tau_wav / tau_tot));
  out.tauwx = tauwx;
  out.tauwy = tauwy;
  out.tau = tau;
  out.tau_tot = tau_tot;
  out.err = err;
  out.tauvx = tauvx;
  out.tauvy = tauvy;
  out.tau_nnd = tau_nnd;
  lf.resize(static_cast<std::size_t>(grid.nk));
  return lf;
}

// --- tau_wave_atmos ---------------------------------------------------------
/**
 * @brief Stress of the negative part of the wind input, from the waves to
 * the atmosphere (TAU_WAVE_ATMOS).
 * @param grid Settings and constants.
 * @param bins Spectral grid of each bin (ecos, esin).
 * @param sdensig Input spectrum S(theta, sigma) (size nspec).
 * @param p Frequency arrays (sig, dsii, cinv).
 * @param[out] out The stress components (taunwx, taunwy).
 */
void tau_wave_atmos(const St6Grid &grid, const St6SinBins &bins,
                    const std::span<const float> sdensig, const SinPoint &p,
                    St6WindOutput &out) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const TenHzGrid g = ten_hz_grid(grid, p.sig, p.dsii);
  Extension e;
  e.sdensx.resize(nk);
  e.sdensy.resize(nk);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    float sumx = 0.0F;
    float sumy = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      const float neg = std::abs(std::min(0.0F, sdensig[is]));
      sumx = sumx + (neg * bins.ecos[is]);
      sumy = sumy + (neg * bins.esin[is]);
    }
    e.sdensx[ik] = sumx * grid.dth;
    e.sdensy[ik] = sumy * grid.dth;
  }
  extend(nk, g, p.cinv, e);
  out.taunwx = tauwinds(grid, e.sdensx, e.cinv, g.dsii);
  out.taunwy = tauwinds(grid, e.sdensy, e.cinv, g.dsii);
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

// --- compute_w3sin6 ---------------------------------------------------------
/**
 * @brief ST6 wind input for one spatial point (W3SIN6).
 * @details Translation of W3SIN6: (0) frequency arrays, (1-3) the 1-D
 * action density, the directional narrowness and the saturation, (4) the
 * growth rate for following winds, (5-6) the reduction factor of LFACTOR
 * and its application, and (7) the negative input of adverse winds with its
 * stress (TAU_WAVE_ATMOS), see the file description.
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumber of each bin WN2 (size nspec).
 * @param grid Settings and constants.
 * @param wind Wind speed, friction velocity, direction and air density.
 * @param bins Spectral grid of each bin.
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @return The stresses, the Charnock parameter and the LFACTOR status.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SIN6, LFACTOR,
 * TAU_WAVE_ATMOS and TAUWINDS (w3src6md.F90) by S. Zieger and Q. Liu.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
St6WindOutput compute_w3sin6(const std::span<const float> action_density,
                             const std::span<const float> group_velocity,
                             const std::span<const float> wavenumber,
                             const St6Grid &grid, const St6Wind &wind,
                             const St6SinBins &bins,
                             const std::span<float> source_term,
                             const std::span<float> diagonal_term) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  St6WindOutput out{};
  out.taunwx = 0.0F;
  out.taunwy = 0.0F;
  // 0. Basic variables, proxy wind speed UPROXY = SIN6WS USTAR
  const float cosu = std::cos(wind.usdir);
  const float sinu = std::sin(wind.usdir);
  const float uproxy = grid.sin6ws * wind.ustar;
  const float rho = wind.dair / grid.dwat;
  std::vector<float> cinv2(nspec);
  for (std::size_t is = 0; is < nspec; ++is) {
    cinv2[is] = wavenumber[is] / bins.sig2[is]; // inverse phase speed
  }
  // 1-3. 1-D action density A(sigma), normalised directional spectrum and
  // saturation SQRT(BN)
  const SinPoint p = sin_point(action_density, wavenumber, grid, bins, cinv2);
  const std::vector<float> &sqrtbn = p.sqrtbn;
  // 4. Growth rate for following winds (W1 = MAX(0, U/c COS - 1)**2)
  std::vector<float> proj(nspec);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      proj[is] = (uproxy * cinv2[is] *
                  ((bins.ecos[is] * cosu) + (bins.esin[is] * sinu))) -
                 1.F;
      const float w = std::max(0.F, proj[is]);
      const float w1 = w * w;
      diagonal_term[is] =
          rho * bins.sig2[is] *
          (2.8F - (1.F + std::tanh((10.F * sqrtbn[ik] * w1) - 11.F))) *
          sqrtbn[ik] * w1;
      source_term[is] = diagonal_term[is] * action_density[is];
    }
  }
  // 5. Reduction factor LFACT from the input spectrum S(theta, sigma)
  std::vector<float> sdensig(nspec);
  input_spectrum(grid, source_term, bins.sig2, group_velocity, sdensig);
  const std::vector<float> lfact = lfactor(grid, wind, bins, sdensig, p, out);
  // 6. Apply the reduction to the entire spectrum
  float lsum = 0.0F;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    lsum = lsum + lfact[ik];
  }
  if (lsum < static_cast<float>(grid.nk)) {
    for (std::size_t ik = 0; ik < nk; ++ik) {
      for (std::size_t ith = 0; ith < nth; ++ith) {
        const std::size_t is = ith + (nth * ik);
        diagonal_term[is] = diagonal_term[is] * lfact[ik];
      }
    }
    for (std::size_t is = 0; is < nspec; ++is) {
      source_term[is] = diagonal_term[is] * action_density[is];
    }
  }
  // 7. Negative input for adverse winds (W2 = MIN(0, U/c COS - 1)**2),
  // scaled with SIN6A0, and its stress (waves to atmosphere)
  if (grid.sin6a0 > 0.0F) {
    for (std::size_t ik = 0; ik < nk; ++ik) {
      for (std::size_t ith = 0; ith < nth; ++ith) {
        const std::size_t is = ith + (nth * ik);
        const float w = std::min(0.F, proj[is]);
        const float w2 = w * w;
        diagonal_term[is] =
            diagonal_term[is] -
            (rho * bins.sig2[is] * grid.sin6a0 *
             (2.8F - (1.F + std::tanh((10.F * sqrtbn[ik] * w2) - 11.F))) *
             sqrtbn[ik] * w2);
        source_term[is] = diagonal_term[is] * action_density[is];
      }
    }
    input_spectrum(grid, source_term, bins.sig2, group_velocity, sdensig);
    tau_wave_atmos(grid, bins, sdensig, p, out);
  }
  return out;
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
static_assert(std::is_standard_layout_v<St6Wind>);
static_assert(std::is_standard_layout_v<St6WindOutput>);
static_assert(sizeof(St6Grid) == (8 * sizeof(int)) + (18 * sizeof(float)));
static_assert(sizeof(St6MeanParameters) == 5 * sizeof(float));
static_assert(sizeof(St6Wind) == 4 * sizeof(float));
static_assert(sizeof(St6WindOutput) == sizeof(int) + (11 * sizeof(float)));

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

// --- w3sin6_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st6::compute_w3sin6.
 * @details Bound in w3src6md.F90 as BIND(C, name="w3sin6_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param WN2 Wavenumber of each bin (NSPEC).
 * @param GRID Settings and constants (ST6_GRID).
 * @param WIND Wind input (ST6_WIND).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DDEN2 Integration factor of each bin (NSPEC).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @param[out] OUT Stresses, Charnock parameter and status (ST6_SIN_OUT).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3sin6_cpp(const float *const A, const float *const CG,
               const float *const WN2, const St6Grid *const GRID,
               const St6Wind *const WIND, const float *const SIG2,
               const float *const DDEN2, const float *const ECOS,
               const float *const ESIN, float *const S, float *const D,
               St6WindOutput *const OUT) noexcept {
  const St6Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st6::St6SinBins bins{
      .sig2 = std::span<const float>(SIG2, nspec),
      .dden2 = std::span<const float>(DDEN2, nspec),
      .ecos = std::span<const float>(ECOS, nspec),
      .esin = std::span<const float>(ESIN, nspec),
  };
  try {
    *OUT = ww4_st6::compute_w3sin6(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(WN2, nspec), grid, *WIND, bins,
        std::span<float>(S, nspec), std::span<float>(D, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
