/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST2_ww3.cpp
 * @brief Implementation of the single-point Tolman and Chalikov (ST2) source
 * term routines for WAVEWATCH IV (WW4).
 * @details Translation of W3SPR2, W3SIN2, W3SDS2 and INPTAB with its embedded
 * function W3BETA of w3src2md.F90 (declarations in ST2_ww3.h). The possible
 * bugs that are kept are also marked with a "Possible bug" comment at the
 * corresponding lines below.
 *
 * Method: Tolman and Chalikov (1996) input and dissipation source terms. The
 * wind input S_in = beta sigma N uses the wind-wave interaction parameter
 * beta of Chalikov and Belevich (1993), a function of the nondimensional
 * apparent frequency sigma U_lambda cos(theta - theta_w) / g and of the drag
 * coefficient C_lambda at the height of the wavelength lambda, with the
 * logarithmic wind profile. Beta is interpolated bilinearly from a table
 * (BetaTable, computed by compute_inptab). The input peak frequency f_p,i is
 * estimated from the positive part of the input, and the negative input of
 * swell is reduced by FSWELL below 0.6 f_p (with a linear transition to 0.8
 * f_p). The dissipation combines a low-frequency part -2 u_* h k^2 phi N,
 * with the mixing scale h from the energy above XFH f_p,i and the empirical
 * function phi of the nondimensional f_p,i, and a high-frequency part
 * -a0 (u_* / g)^2 f^3 alpha_n^B N with Phillips' constant alpha_n, combined
 * with a linear filter between XF1 f_p,i and XF2 f_p,i. W3SPR2 gives the mean
 * parameters, Phillips' constant per frequency and the peak frequency
 * estimated from f_p,i.
 *
 * Input and output spectrum: all routines take the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). The source terms and the diagonal
 * terms are returned on the same grid, in action density form.
 *
 * Table of beta: the table is owned by the C++ code (BetaTable). The C
 * interface uses one immutable table (beta_table), computed at its first use;
 * INPTAB calls inptab_cpp to compute it when the model definition is read, as
 * before. The table depends only on the constants of the table, so it is the
 * same for all grids.
 *
 * Changes from the Fortran code:
 * - The table and its increments DSIGA and DDRAG move from the Fortran module
 *   to the C++ code (BetaTable).
 * - The S and T switch code (subroutine tracing, test output of the T, T0,
 *   T1 and T2 switches) is removed, as for the other converted source terms.
 * - The unused arguments and variables of W3SPR2 (DEPTH, U, the interpolation
 *   tables of W3DISPMD, NITTIN, ZWIND, CINXSI, I1, ITT)
 are not passed to the * C++ code; the Fortran argument lists are unchanged.
 * - If the work arrays or the table cannot be allocated, the C interfaces
 *   return 1 and the Fortran code writes a message and stops the program (the
 *   automatic arrays of the Fortran code would stop the program as well).
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: in W3SIN2 the fractions RD1 and RD2 of the bilinear
 *   interpolation of beta are computed before the table indices are limited.
 *   For C_lambda < DDRAG (5e-4) the drag index 0 is set to 1 while RD2 stays
 *   C_lambda / DDRAG, so that beta is taken at C_lambda + DDRAG (one table
 *   increment too high). For C_lambda > DRAGMX (0.01) and for nondimensional
 *   frequencies beyond +-SIGAMX (40), the limited index with the unlimited
 *   fraction gives a sawtooth between the last two table entries instead of
 *   the value at the edge. C_lambda < 5e-4 occurs for long waves.
 * - Possible bug: W3SIN2 and W3SPR2 make the input peak frequency
 *   nondimensional as FPI u_* / g with FPI in rad/s, while the manual
 *   (f u_* / g with f in Hz) and W3SDS2 (FPI TPIINV u_* / g) use Hz. The fit
 *   for the peak frequency (3.6e-4 + 0.92 f - 6.3e-10 f^-3) and the limit
 *   FPIMIN are thus applied to a value 2 pi larger in W3SIN2 and W3SPR2. To
 *   be checked against Tolman and Chalikov (1996).
 * - Possible bug: W3SPR2 limits the nondimensional input peak frequency with
 *   the constant 0.008 instead of FPIMIN (0.009 by default, used by W3SIN2 and
 *   W3SDS2).
 * - Possible bug: W3SDS2 has no lower limit for the frequency index IKHW of
 *   the mixing scale;
 if XFH FPI is below about SIG(1) / sqrt(XFR), IKHW is 0
 *   or negative and the arrays are addressed out of bounds (in the Fortran
 *   code and in the C++ code). This cannot occur with the default settings.
 * - The tail of the integrals for FPI in W3SIN2 uses the energy tail factors
 *   FTE and FTTR, although the integrand is weighted with sigma^-2 and
 *   sigma^-3 (an approximation rather than an error).
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**y) are evaluated with std::pow in single
 * precision (powf), constant integer powers with the multiplications of
 * gfortran (x**2 = x * x, x**3 = (x * x) * x, x**5 = ((x * x) * x) * (x *
 * x)), SIGN with std::copysign, MOD with std::fmod and INT with truncation.
 * The order of all operations follows the Fortran expressions.
 *
 * References:
 * - Chalikov, D. V. and M. Y. Belevich, 1993: One-dimensional theory of the
 *   wave boundary layer. Bound.-Layer Meteor., 63, 65-96.
 * - Chalikov, D. V., 1995: The parameterization of the wave boundary layer.
 *   J. Phys. Oceanogr., 25, 1333-1349.
 * - Tolman, H. L. and D. V. Chalikov, 1996: Source terms in a third-generation
 *   wind wave model. J. Phys. Oceanogr., 26, 2497-2518.
 * - Tolman, H. L., 2002: Validation of WAVEWATCH III version 1.15 for a
 *   global domain. NOAA/NWS/NCEP/OMB Technical Note 213, 33 pp.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section ST2.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src2md.F90
 * (W3SPR2, W3SIN2, W3SDS2, INPTAB, W3BETA) by Hendrik L. Tolman and D.
 * Chalikov.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

// Local
#include "ST2_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_st2 {

namespace {

/// Largest nondimensional apparent frequency of the table (SIGAMX).
constexpr float kSigaMax = 40.0F;
/// Largest drag coefficient of the table (DRAGMX).
constexpr float kDragMax = 1.0E-2F;
/// Smallest |cos| of the angle with the wind, for continuity of beta.
constexpr float kMinCos = 0.0087F;
/// Start of the transition of the swell filter relative to FP1 (TRANSF).
constexpr float kTransf = 0.75F;
/// Ratio of the filter frequency and the peak frequency (PEAKFC).
constexpr float kPeakfc = 0.8F;
/// Constant of the fit for the peak frequency.
constexpr float kFitA = 3.6E-4F;
/// Linear factor of the fit for the peak frequency.
constexpr float kFitB = 0.92F;
/// Factor of the inverse cube of the fit for the peak frequency.
constexpr float kFitC = 6.3E-10F;
/// Lower limit of the nondimensional FPI in W3SPR2 (see the file
/// description).
constexpr float kFpiStarMin = 0.008F;
/// Lower limit of USTAR in W3SPR2.
constexpr float kUstarMin = 0.0001F;
/// Lower limit of the denominators of the mean parameters.
constexpr float kMinMoment = 1.0E-7F;
/// Lower limit of M1 for the input peak frequency.
constexpr float kMinM1 = 1E-20F;
/// Largest power B of the high-frequency dissipation.
constexpr float kMaxPower = 25.0F;
/// Factor of beta (beta * 1e4 in the fit).
constexpr float kBetaScale = 1.E-4F;

// --- cube
// -------------------------------------------------------------------
/**
 * @brief x**3 with the multiplications of gfortran.
 * @param x The value.
 * @return (x * x) * x.
 */
constexpr float cube(const float x) noexcept { return x * x * x; }

// --- fifth_power
// ------------------------------------------------------------
/**
 * @brief x**5 with the multiplications of gfortran (x**3 * x**2).
 * @param x The value.
 * @return ((x * x) * x) * (x * x).
 */
constexpr float fifth_power(const float x) noexcept {
  const float x2 = x * x;
  return (x2 * x) * x2;
}

// --- peak_fit
// ---------------------------------------------------------------
/**
 * @brief Fit of the nondimensional peak frequency to the nondimensional
 * input peak frequency.
 * @param fpistr The nondimensional input peak frequency.
 * @return 3.6e-4 + 0.92 fpistr - 6.3e-10 / fpistr**3.
 */
constexpr float peak_fit(const float fpistr) noexcept {
  return kFitA + (kFitB * fpistr) - (kFitC / cube(fpistr));
}

/// Number of entries of the table along the frequency.
constexpr std::size_t kSigaSize = (2 * BetaTable::kNrSiga) + 2;
/// Number of entries of the table along the drag coefficient.
constexpr std::size_t kDragSize = BetaTable::kNrDrag + 1;

// --- table_index
// ------------------------------------------------------------
/**
 * @brief 0-based index of BETATB(isiga, idrag).
 * @param isiga Index of the nondimensional frequency.
 * @param idrag Index of the drag coefficient.
 * @return The index.
 */
constexpr std::size_t table_index(const int isiga, const int idrag) noexcept {
  return static_cast<std::size_t>(isiga + BetaTable::kNrSiga) +
         (kSigaSize * static_cast<std::size_t>(idrag - 1));
}

} // namespace

// --- BetaTable
// --------------------------------------------------------------
/**
 * @brief Constructs the table with all entries zero.
 * @param dsiga Increment of the nondimensional frequency (DSIGA).
 * @param ddrag Increment of the drag coefficient (DDRAG).
 */
BetaTable::BetaTable(const float dsiga, const float ddrag)
    : dsiga_(dsiga), ddrag_(ddrag), table_(kSigaSize * kDragSize, 0.0F) {}

/**
 * @brief Entry BETATB(isiga, idrag).
 * @param isiga Index of the nondimensional frequency.
 * @param idrag Index of the drag coefficient.
 * @return The entry.
 */
float BetaTable::at(const int isiga, const int idrag) const noexcept {
  return table_[table_index(isiga, idrag)];
}

/**
 * @brief Sets entry BETATB(isiga, idrag).
 * @param isiga Index of the nondimensional frequency.
 * @param idrag Index of the drag coefficient.
 * @param value The value.
 */
void BetaTable::set(const int isiga, const int idrag,
                    const float value) noexcept {
  table_[table_index(isiga, idrag)] = value;
}

// --- compute_w3beta
// ---------------------------------------------------------
/**
 * @brief Wind-wave interaction parameter beta of Chalikov and Belevich
 * (W3BETA).
 * @details Translation of W3BETA (Chalikov and Belevich, 1993, see also the
 * manual): a piecewise polynomial in the nondimensional apparent frequency
 * with coefficients that depend linearly on the drag coefficient, multiplied
 * by 1e-4 (beta times the density ratio).
 * @param oma Nondimensional apparent frequency.
 * @param cl Drag coefficient at height l.
 * @return Beta, multiplied by the density ratio.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3BETA (w3src2md.F90) by Hendrik
 * L. Tolman and D. Chalikov.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
float compute_w3beta(const float oma, const float cl) noexcept {
  // calculate Omegas
  const float om1 = 1.075F + (75.F * cl);
  const float om2 = 1.2F + (300.F * cl);
  // calculate factors a
  const float a1 = 0.25F + (395.F * cl);
  const float a2 = 0.35F + (150.F * cl);
  const float a4 = 0.3F + (300.F * cl);
  const float a9 = 0.35F + (240.F * cl);
  const float a10 = -0.06F + (470.F * cl);
  const float a5 = a4 * om1;
  const float a0 = 0.25F * (a5 * a5) / a4;
  const float a3 = (a0 - a2 - a1) / (a0 + a4 + a5);
  const float a6 = a0 * (1.F - a3);
  const float a7 = ((a9 * ((om2 - 1.F) * (om2 - 1.F))) + a10) / (om2 - om1);
  const float a8 = a7 * om1;
  // calculate beta * 1.e4
  float beta = 0.0F;
  if (oma < -1.F) {
    beta = (-a1 * (oma * oma)) - a2;
  } else if (oma < om1 / 2.F) {
    beta = (a3 * oma * ((a4 * oma) - a5)) - a6;
  } else if (oma < om1) {
    beta = oma * ((a4 * oma) - a5);
  } else if (oma < om2) {
    beta = (a7 * oma) - a8;
  } else {
    beta = (a9 * ((oma - 1.F) * (oma - 1.F))) + a10;
  }
  // beta * dwat / dair
  return beta * kBetaScale;
}

// --- compute_inptab
// ---------------------------------------------------------
/**
 * @brief Interpolation table of beta (INPTAB).
 * @details Translation of INPTAB: the increments DSIGA = SIGAMX / NRSIGA
 * and DDRAG = DRAGMX / NRDRAG, and beta (compute_w3beta) for all entries.
 * @return The table.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INPTAB (w3src2md.F90) by Hendrik
 * L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
BetaTable compute_inptab() {
  // 1. Determine range and increments of table
  const float dsiga = kSigaMax / static_cast<float>(BetaTable::kNrSiga);
  const float ddrag = kDragMax / static_cast<float>(BetaTable::kNrDrag);
  BetaTable table(dsiga, ddrag);
  // 2. Fill table
  for (int isiga = -BetaTable::kNrSiga; isiga <= BetaTable::kNrSiga + 1;
       ++isiga) {
    const float siga = static_cast<float>(isiga) * dsiga;
    for (int idrag = 1; idrag <= BetaTable::kNrDrag + 1; ++idrag) {
      const float drag = static_cast<float>(idrag) * ddrag;
      table.set(isiga, idrag, compute_w3beta(siga, drag));
    }
  }
  return table;
}

// --- beta_table
// -------------------------------------------------------------
/**
 * @brief The table of beta used by the C interface, computed by
 * compute_inptab at the first call.
 * @details The table is immutable and computed once (thread-safe
 * initialization of a function-local static); it depends only on the
 * constants of the table.
 * @return The table.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
const BetaTable &beta_table() {
  static const BetaTable table = compute_inptab();
  return table;
}

// --- compute_w3spr2
// ---------------------------------------------------------
/**
 * @brief Mean wave parameters for the ST2 source terms (W3SPR2).
 * @details Translation of W3SPR2: (1) integral over directions and maximum,
 * (2) Phillips' constant and the integrals over frequencies, (3) the
 * parametric tail and the mean parameters, and (4) the peak frequency
 * estimated from the input peak frequency.
 * @param action_density Action density A(ith, ik) (size nth * nk).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param input_peak_frequency Input peak frequency in rad/s (FPI).
 * @param friction_velocity Friction velocity (USTAR).
 * @param grid Dimensions, settings and constants.
 * @param radian_frequency Radian frequencies SIG(1:NK) (size nk).
 * @param dden Integration factors DDEN (size nk).
 * @param[out] alfa Phillips' constant ALFA (size nk).
 * @return The mean parameters.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SPR2 (w3src2md.F90) by Hendrik
 * L. Tolman and D. Chalikov.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
St2MeanParameters compute_w3spr2(const std::span<const float> action_density,
                                 const std::span<const float> group_velocity,
                                 const std::span<const float> wavenumber,
                                 const float input_peak_frequency,
                                 const float friction_velocity,
                                 const St2Grid &grid,
                                 const std::span<const float> radian_frequency,
                                 const std::span<const float> dden,
                                 const std::span<float> alfa) noexcept {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const float ust = std::max(kUstarMin, friction_velocity);
  St2MeanParameters m{
      .emean = 0.0F,
      .fmean = 0.0F,
      .wnmean = 0.0F,
      .amax = 0.0F,
      .fp = 0.0F,
  };
  float eb_last = 0.0F;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    // 1. Integral over directions and maximum
    float eb = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const float a = action_density[ith + (nth * ik)];
      eb = eb + a;
      m.amax = std::max(m.amax, a);
    }
    // 2. Integrate over directions
    const float wn = wavenumber[ik];
    alfa[ik] = 2.F * grid.dth * radian_frequency[ik] * eb * cube(wn);
    eb = eb * dden[ik] / group_velocity[ik];
    m.emean = m.emean + eb;
    m.fmean = m.fmean + (eb / radian_frequency[ik]);
    m.wnmean = m.wnmean + (eb / std::sqrt(wn));
    eb_last = eb;
  }
  // 3. Add tail beyond discrete spectrum and get mean pars
  const float eband = eb_last / dden[nk - 1];
  m.emean = m.emean + (eband * grid.fte);
  m.fmean = m.fmean + (eband * grid.ftf);
  m.wnmean = m.wnmean + (eband * grid.ftwn);
  m.fmean = grid.tpiinv * m.emean / std::max(kMinMoment, m.fmean);
  const float wnratio = m.emean / std::max(kMinMoment, m.wnmean);
  m.wnmean = wnratio * wnratio;
  // 4. Estimate peak frequency from FPI. Possible bug (kept): the limit
  // 0.008 instead of FPIMIN, and FPI in rad/s (see the file description)
  const float fpistr =
      std::max(kFpiStarMin, input_peak_frequency * ust / grid.grav);
  m.fp = peak_fit(fpistr) / ust * grid.grav;
  m.fp = m.fp * grid.tpiinv;
  return m;
}

namespace {

// --- interpolate_beta
// -------------------------------------------------------
/**
 * @brief Bilinear interpolation of beta in the table (section 2 of W3SIN2).
 * @param table The table.
 * @param oma Nondimensional apparent frequency.
 * @param clam Drag coefficient at the height of the wavelength.
 * @return Beta.
 */
float interpolate_beta(const BetaTable &table, const float oma,
                       const float clam) noexcept {
  int ioma = static_cast<int>(oma / table.dsiga()) +
             std::min(0, static_cast<int>(std::copysign(1.1F, oma)));
  int icl = static_cast<int>(clam / table.ddrag());
  // Possible bug (kept): the fractions are computed before the indices are
  // limited (see the file description)
  const float rd1 = (oma / table.dsiga()) - static_cast<float>(ioma);
  const float rd2 = (clam / table.ddrag()) - static_cast<float>(icl);
  ioma = std::max(-BetaTable::kNrSiga, std::min(BetaTable::kNrSiga, ioma));
  icl = std::max(1, std::min(BetaTable::kNrDrag, icl));
  return ((1.F - rd1) * (1.F - rd2) * table.at(ioma, icl)) +
         (rd1 * (1.F - rd2) * table.at(ioma + 1, icl)) +
         ((1.F - rd1) * rd2 * table.at(ioma, icl + 1)) +
         (rd1 * rd2 * table.at(ioma + 1, icl + 1));
}

// --- input_peak_frequency
// ---------------------------------------------------
/**
 * @brief Input peak frequency FPI from the positive part of the input
 * (section 3 of W3SIN2).
 * @param source_term Source term (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies of the spectral bins.
 * @return FPI in rad/s.
 */
float input_peak_frequency(const std::span<const float> source_term,
                           const std::span<const float> group_velocity,
                           const St2Grid &grid, const St2Bins &bins) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  std::vector<float> sin1a(nk, 0.0F);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    for (std::size_t is = ik * nth; is < (ik + 1) * nth; ++is) {
      sin1a[ik] = sin1a[ik] + std::max(0.F, source_term[is]);
    }
  }
  float m0 = 0.0F;
  float m1 = 0.0F;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const float sig = bins.sig[ik];
    sin1a[ik] = sin1a[ik] * bins.dden[ik] / (group_velocity[ik] * cube(sig));
    m0 = m0 + sin1a[ik];
    m1 = m1 + (sin1a[ik] / sig);
  }
  // Tail with the energy tail factors (see the file description)
  sin1a[nk - 1] = sin1a[nk - 1] / bins.dden[nk - 1];
  m0 = m0 + (sin1a[nk - 1] * grid.fte);
  m1 = m1 + (sin1a[nk - 1] * grid.fttr);
  if (m1 < kMinM1) {
    return grid.xfr * bins.sig[nk - 1];
  }
  return m0 / m1;
}

// --- swell_filter
// -----------------------------------------------------------
/**
 * @brief Filter of the negative input for swell (section 4 of W3SIN2).
 * @param action_density Action density (size nspec).
 * @param fpi Input peak frequency.
 * @param wind Wind (speed and drag coefficient).
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies of the spectral bins.
 * @param[in,out] source_term Source term (size nspec).
 * @param[in,out] diagonal_term Diagonal term (size nspec).
 */
void swell_filter(const std::span<const float> action_density, const float fpi,
                  const St2Wind &wind, const St2Grid &grid, const St2Bins &bins,
                  const std::span<float> source_term,
                  const std::span<float> diagonal_term) noexcept {
  const auto nth = static_cast<std::size_t>(grid.nth);
  // Possible bug (kept): FPI in rad/s (see the file description)
  const float ustar = wind.speed * std::sqrt(wind.drag);
  const float fpistr = std::max(grid.fpimin, fpi * ustar / grid.grav);
  const float fp1str = peak_fit(fpistr);
  const float fp1 = kPeakfc * fp1str * grid.grav / ustar;
  const int nkfilt = std::min(
      grid.nk, static_cast<int>(grid.facti2 + (grid.facti1 * std::log(fp1))));
  int nkfil2 = std::min(
      grid.nk,
      static_cast<int>(grid.facti2 + (grid.facti1 * std::log(kTransf * fp1))));
  nkfil2 = std::max(0, nkfil2);
  const auto nfil2 = static_cast<std::size_t>(nkfil2);
  for (std::size_t is = 0; is < nfil2 * nth; ++is) {
    diagonal_term[is] =
        std::max(diagonal_term[is], grid.fswell * diagonal_term[is]);
    source_term[is] = action_density[is] * diagonal_term[is];
  }
  for (int ik = nkfil2 + 1; ik <= nkfilt; ++ik) {
    const auto k = static_cast<std::size_t>(ik - 1);
    const float trans = ((bins.sig[k] / fp1) - kTransf) / (1.F - kTransf);
    for (std::size_t is = k * nth; is < (k + 1) * nth; ++is) {
      diagonal_term[is] =
          ((1.F - trans) *
           std::max(diagonal_term[is], grid.fswell * diagonal_term[is])) +
          (trans * diagonal_term[is]);
      source_term[is] = action_density[is] * diagonal_term[is];
    }
  }
}

} // namespace

// --- compute_w3sin2
// ---------------------------------------------------------
/**
 * @brief Wind input source term (W3SIN2).
 * @details Translation of W3SIN2: (1) preparations, (2) beta from the table
 * for each spectral bin, with the wind speed and drag coefficient at the
 * height of the wavelength, (3) the input peak frequency FPI, and (4) the
 * filter for swell.
 * @param action_density Action density (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumber of each spectral bin (size nspec).
 * @param wind Wind speed, direction, drag coefficient and roughness length.
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies and directions of the spectral bins.
 * @param table Interpolation table of beta.
 * @param[out] source_term Source term (size nspec).
 * @param[out] diagonal_term Diagonal term (size nspec).
 * @return The input peak frequency FPI in rad/s.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SIN2 (w3src2md.F90) by Hendrik
 * L. Tolman and D. Chalikov.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
float compute_w3sin2(const std::span<const float> action_density,
                     const std::span<const float> group_velocity,
                     const std::span<const float> wavenumber,
                     const St2Wind &wind, const St2Grid &grid,
                     const St2Bins &bins, const BetaTable &table,
                     const std::span<float> source_term,
                     const std::span<float> diagonal_term) {
  // 1. Preparations
  const float cosu = std::cos(wind.direction);
  const float sinu = std::sin(wind.direction);
  // 2. Loop over spectrum
  const float facln1 = wind.speed / std::log(grid.zwind / wind.z0);
  const float facln2 = std::log(wind.z0);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  for (std::size_t is = 0; is < nspec; ++is) {
    float cosfac = (bins.ecos[is] * cosu) + (bins.esin[is] * sinu);
    cosfac = std::copysign(std::max(kMinCos, std::abs(cosfac)), cosfac);
    const float k = wavenumber[is];
    const float lambda = grid.tpi / (k * std::abs(cosfac));
    const float ulam = facln1 * (std::log(lambda) - facln2);
    const float uratio = wind.speed / ulam;
    const float clam = wind.drag * (uratio * uratio);
    const float oma = k * ulam * cosfac / bins.sig2[is];
    const float beta = interpolate_beta(table, oma, clam);
    diagonal_term[is] = beta * bins.sig2[is];
    source_term[is] = action_density[is] * diagonal_term[is];
  }
  // 3. Calculate FPI
  const float fpi =
      input_peak_frequency(source_term, group_velocity, grid, bins);
  // 4. Filter for swell
  swell_filter(action_density, fpi, wind, grid, bins, source_term,
               diagonal_term);
  return fpi;
}

namespace {

// --- mixing_scale
// -----------------------------------------------------------
/**
 * @brief Mixing scale HW from the energy above XFH FPI (section 1.a of
 * W3SDS2).
 * @param action_density Action density A(ith, ik) (size nth * nk).
 * @param group_velocity Group velocities (size nk).
 * @param fpi Input peak frequency.
 * @param grid Dimensions, settings and constants.
 * @param sig Radian frequencies SIG(1:NK+1).
 * @param dden Integration factors (size nk).
 * @return HW.
 */
float mixing_scale(const std::span<const float> action_density,
                   const std::span<const float> group_velocity, const float fpi,
                   const St2Grid &grid, const std::span<const float> sig,
                   const std::span<const float> dden) {
  const int nk = grid.nk;
  const auto nth = static_cast<std::size_t>(grid.nth);
  const float fhw = grid.xfh * fpi;
  float xhw = grid.facti2 + (grid.facti1 * std::log(fhw));
  // Possible bug (kept): no lower limit of IKHW (see the file description).
  // INT truncates the shifted index (as the Fortran code, not a rounding)
  const float xhw_shifted = xhw + 0.5F;
  const int ikhw = std::min(nk, static_cast<int>(xhw_shifted));
  // EBD(IK) for IK = IKHW to NK (1-based), as the Fortran code
  std::vector<float> ebd(static_cast<std::size_t>(nk), 0.0F);
  const auto band = [&](const int ik) -> float & {
    return ebd[static_cast<std::size_t>(ik - 1)];
  };
  for (int ik = ikhw; ik <= nk; ++ik) {
    const auto k = static_cast<std::size_t>(ik - 1);
    band(ik) = 0.0F;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      band(ik) = band(ik) + action_density[ith + (nth * k)];
    }
  }
  const auto last = static_cast<std::size_t>(nk - 1);
  float hw = 0.0F;
  if (fhw < sig[last + 1]) {
    xhw = 1.F - std::fmod(xhw_shifted, 1.F);
    if (ikhw == nk) {
      xhw = std::max(0.F, xhw - 0.5F);
    }
    const auto kh = static_cast<std::size_t>(ikhw - 1);
    hw = xhw * band(ikhw) * dden[kh] / group_velocity[kh];
    for (int ik = ikhw + 1; ik <= nk; ++ik) {
      const auto k = static_cast<std::size_t>(ik - 1);
      hw = hw + (band(ik) * dden[k] / group_velocity[k]);
    }
    hw = 4.F * std::sqrt(hw + (band(nk) / group_velocity[last] * grid.fte));
  } else {
    const float ehigh = band(nk) / group_velocity[last] * sig[last] * grid.dth *
                        fifth_power(sig[last] / fhw);
    hw = 4.F * std::sqrt(0.25F * fhw * ehigh);
  }
  return hw;
}

} // namespace

// --- compute_w3sds2
// ---------------------------------------------------------
/**
 * @brief Whitecapping dissipation source term (W3SDS2).
 * @details Translation of W3SDS2: (1) the mixing scale HW, the function PHI,
 * the filter and the constants, (2) the combined diagonal factor for each
 * frequency, and (3) the diagonal term and the source term for all
 * directions.
 * @param action_density Action density A(ith, ik) (size nth * nk).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param input_peak_frequency Input peak frequency in rad/s (FPI).
 * @param friction_velocity Friction velocity (USTAR).
 * @param alfa Phillips' constant (size nk).
 * @param grid Dimensions, settings and constants.
 * @param radian_frequency Radian frequencies SIG(1:NK+1) (size nk + 1).
 * @param dden Integration factors DDEN (size nk).
 * @param[out] source_term Source term (size nth * nk).
 * @param[out] diagonal_term Diagonal term (size nth * nk).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SDS2 (w3src2md.F90) by Hendrik
 * L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void compute_w3sds2(const std::span<const float> action_density,
                    const std::span<const float> group_velocity,
                    const std::span<const float> wavenumber,
                    const float input_peak_frequency,
                    const float friction_velocity,
                    const std::span<const float> alfa, const St2Grid &grid,
                    const std::span<const float> radian_frequency,
                    const std::span<const float> dden,
                    const std::span<float> source_term,
                    const std::span<float> diagonal_term) {
  const float fpi = input_peak_frequency;
  const float ustar = friction_velocity;
  // 1.a HW
  const float hw = mixing_scale(action_density, group_velocity, fpi, grid,
                                radian_frequency, dden);
  // 1.b PHI
  const float fpit =
      std::max(grid.fpimin, fpi * grid.tpiinv * ustar / grid.grav);
  const float phi = grid.cdsb0 + (grid.cdsb1 * fpit) +
                    (grid.cdsb2 / std::pow(fpit, grid.cdsb3));
  // 1.c Set-up filter
  const float af2 = grid.xf2 * fpi;
  const float af1 = grid.xf1 * fpi;
  const float bfilt = 1.F / (af2 - af1);
  const float afilt = -bfilt * af1;
  // 1.d Constants
  const float cdist = -2.F * ustar * hw * phi;
  const float cdish = grid.g2pi3i * (ustar * ustar);
  const float cdisp = grid.g1pi1i * ustar;
  // 2. Combined diagonal factor and 3. 2-D diagonal array
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const float sig = radian_frequency[ik];
    const float k = wavenumber[ik];
    const float filt = std::min(1.F, std::max(0.F, afilt + (bfilt * sig)));
    const float pow =
        std::min(kMaxPower, grid.cdsa1 / std::pow(cdisp * sig, grid.cdsa2));
    float d = 0.0F;
    if (filt > 0.F) {
      d = ((1.F - filt) * cdist * (k * k)) -
          (filt * grid.cdsa0 * cdish * cube(sig) *
           std::pow(alfa[ik] / grid.sdsaln, pow));
    } else {
      d = (1.F - filt) * cdist * (k * k);
    }
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (nth * ik);
      diagonal_term[is] = d;
      source_term[is] = d * action_density[is];
    }
  }
}

} // namespace ww4_st2

// Layout of the structures shared with the BIND(C) types of w3src2md.F90
static_assert(std::is_standard_layout_v<St2Grid>);
static_assert(std::is_standard_layout_v<St2MeanParameters>);
static_assert(sizeof(St2Grid) == (3 * sizeof(int)) + (27 * sizeof(float)));
static_assert(sizeof(St2MeanParameters) == 5 * sizeof(float));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- inptab_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st2::beta_table (INPTAB).
 * @details Computes the table of beta at the first call. Bound in
 * w3src2md.F90 as BIND(C, name="inptab_cpp").
 * @return 0 on success, 1 if the table could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int inptab_cpp() noexcept {
  try {
    static_cast<void>(ww4_st2::beta_table());
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- w3spr2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st2::compute_w3spr2.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st2::compute_w3spr2. Bound in w3src2md.F90 as
 * BIND(C, name="w3spr2_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param FPI Input peak frequency.
 * @param USTAR Friction velocity.
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param[out] MEAN Mean parameters (ST2_MEAN).
 * @param[out] ALFA Phillips' constant (NK).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void w3spr2_cpp(const float *const A, const float *const CG,
                const float *const WN, const float FPI, const float USTAR,
                const St2Grid *const GRID, const float *const SIG,
                const float *const DDEN, St2MeanParameters *const MEAN,
                float *const ALFA) noexcept {
  const St2Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const std::size_t nspec = static_cast<std::size_t>(grid.nth) * nk;
  *MEAN = ww4_st2::compute_w3spr2(
      std::span<const float>(A, nspec), std::span<const float>(CG, nk),
      std::span<const float>(WN, nk), FPI, USTAR, grid,
      std::span<const float>(SIG, nk), std::span<const float>(DDEN, nk),
      std::span<float>(ALFA, nk));
}

// --- w3sin2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st2::compute_w3sin2.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st2::compute_w3sin2 with the table of beta_table. Bound in
 * w3src2md.F90 as BIND(C, name="w3sin2_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param K Wavenumber of each spectral bin (NSPEC).
 * @param U Wind speed.
 * @param UDIR Wind direction in rad.
 * @param CD Drag coefficient.
 * @param Z0 Roughness length.
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DDEN Integration factors (NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param[out] FPI Input peak frequency.
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the table or the work array could not be
 * allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int w3sin2_cpp(const float *const A, const float *const CG,
               const float *const K, const float U, const float UDIR,
               const float CD, const float Z0, const St2Grid *const GRID,
               const float *const SIG, const float *const SIG2,
               const float *const DDEN, const float *const ECOS,
               const float *const ESIN, float *const FPI, float *const S,
               float *const D) noexcept {
  const St2Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st2::St2Wind wind{
      .speed = U,
      .direction = UDIR,
      .drag = CD,
      .z0 = Z0,
  };
  const ww4_st2::St2Bins bins{
      .sig = std::span<const float>(SIG, nk),
      .sig2 = std::span<const float>(SIG2, nspec),
      .dden = std::span<const float>(DDEN, nk),
      .ecos = std::span<const float>(ECOS, nspec),
      .esin = std::span<const float>(ESIN, nspec),
  };
  try {
    *FPI = ww4_st2::compute_w3sin2(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(K, nspec), wind, grid, bins,
        ww4_st2::beta_table(), std::span<float>(S, nspec),
        std::span<float>(D, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- w3sds2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st2::compute_w3sds2.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st2::compute_w3sds2. Bound in w3src2md.F90 as
 * BIND(C, name="w3sds2_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param K Wavenumbers (NK).
 * @param FPI Input peak frequency.
 * @param USTAR Friction velocity.
 * @param ALFA Phillips' constant (NK).
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK+1).
 * @param DDEN Integration factors (NK).
 * @param[out] S Source term (NTH,NK).
 * @param[out] D Diagonal term (NTH,NK).
 * @return 0 on success, 1 if the work array could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int w3sds2_cpp(const float *const A, const float *const CG,
               const float *const K, const float FPI, const float USTAR,
               const float *const ALFA, const St2Grid *const GRID,
               const float *const SIG, const float *const DDEN, float *const S,
               float *const D) noexcept {
  const St2Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const std::size_t nspec = static_cast<std::size_t>(grid.nth) * nk;
  try {
    ww4_st2::compute_w3sds2(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(K, nk), FPI, USTAR,
        std::span<const float>(ALFA, nk), grid,
        std::span<const float>(SIG, nk + 1), std::span<const float>(DDEN, nk),
        std::span<float>(S, nspec), std::span<float>(D, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
