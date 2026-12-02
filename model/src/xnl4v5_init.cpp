/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_init.cpp
 * @brief Implementation of the setup of the spectral grid of the Xnl library
 * for the WRT (exact) nonlinear four-wave interactions.
 * @details Pure C++20 translation of Q_INIT of the Xnl library by G. Ph. van
 * Vledder, with a C-compatible interface called from Q_INIT in
 * mod_xnl4v5.f90. Sixth stage of the translation of the Xnl library, which
 * is kept as a separate library (namespace xnl4v5, CMake target
 * xnl4v5_lib). The method, the changes from the Fortran code, and the parts
 * of the WW3 code that are kept for review are described in xnl4v5_init.h.
 * The possible bugs that are kept are also marked with a "Possible bug"
 * comment at the corresponding lines of code below.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**y) are evaluated with std::pow in single
 * precision (powf), as gfortran does. The order of all operations follows
 * the Fortran expressions.
 *
 * Attribution: original Xnl library (GurboQuad version 5.03), 1999-2003,
 * Gerbrant Ph. van Vledder, ALKYON Hydraulic Consultancy & Research. No
 * separate copyright statement was included in the original source. The
 * author shared the code through WAVEWATCH III (WW3) before WW3 was licensed;
 * the history of the code is documented in the WW3 repository.
 *
 * The C++ code is a straight translation of the Fortran code, without further
 * development or refactoring of the method: the computations and their order
 * are unchanged, and the results are bitwise identical to those of the
 * Fortran code. The code is only organized in C++ functions and structures
 * as required by the C++ coding rules, and variables that were computed but
 * not used are omitted.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from the Xnl library by Gerbrant Ph. van
 * Vledder: mod_xnl4v5.f90 (Q_INIT), as included in WAVEWATCH III (WW3) for
 * the NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */

// Local
#include "xnl4v5_init.h"
#include "xnl4v5_physics.h"

// System
#include <climits>
#include <cmath>
#include <cstddef>
#include <span>

namespace xnl4v5 {

namespace {

// --- Constants --------------------------------------------------------------
/// Threshold for a straight locus, |q| (EPS_Q).
constexpr float kEpsQ = 0.001F;

/// Wavenumber step above the grid (SK_MAX, "maximum wave number").
constexpr float kSkMax = 50.0F;

/// Offset of the largest wavenumber position (WK_MAX = NKQ + 0.9999).
constexpr float kWkOffset = 0.9999F;

/// Power of the filter (k1/k)**7.5 (Q_KPOW).
constexpr float kFilterPower = 7.5F;

/// Factor of pi for the number of directions on a circle (NCIRC).
constexpr float kCircleFactor = 2.00001F;

/// Full circle in degrees.
constexpr float kFullCircleDeg = 360.0F;

/// Limits of an int conversion that gfortran makes exactly (CVTTSS2SI).
constexpr float kIntLowerLimit = -2147483648.0F;
constexpr float kIntUpperLimit = 2147483648.0F; ///< See kIntLowerLimit.

// --- fortran_int ------------------------------------------------------------
/**
 * @brief Conversion of a real to a default integer, as gfortran on x86-64.
 * @param value The value.
 * @return The value truncated toward zero, INT_MIN outside the range of int
 * and for NaN.
 */
int fortran_int(const float value) noexcept {
  if (value >= kIntLowerLimit && value < kIntUpperLimit) {
    return static_cast<int>(value);
  }
  return INT_MIN;
}

// --- wavenumber_grid --------------------------------------------------------
/**
 * @brief Frequencies, wavenumbers and bandwidths (first part of Q_INIT).
 * @param settings Input of the setup.
 * @param arrays The grid arrays.
 * @param[in,out] result The scalar results.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void wavenumber_grid(const XnlInitSettings &settings, const InitArrays &arrays,
                     XnlInitResult &result) noexcept {
  const auto nkq = static_cast<std::size_t>(settings.nkq);
  const float depth = settings.q_depth;
  const float gravity = settings.q_grav;

  result.q_ffac = std::pow(settings.fqmax / settings.fqmin,
                           1.0F / (static_cast<float>(settings.nkq) - 1.0F));
  float ff = settings.fqmin;
  for (std::size_t ikq = 0; ikq < nkq; ++ikq) {
    arrays.frequency[ikq] = ff;
    arrays.radian_frequency[ikq] = ff * 2.0F * settings.pi;
    arrays.wavenumber[ikq] =
        compute_z_wnumb(arrays.radian_frequency[ikq], depth, gravity);
    arrays.filter_power[ikq] =
        std::pow(arrays.wavenumber[0] / arrays.wavenumber[ikq], kFilterPower);
    ff = ff * result.q_ffac;
    arrays.group_velocity[ikq] =
        compute_z_cmpcg(arrays.radian_frequency[ikq], depth, gravity);
  }

  // Steps above each wavenumber, Q_SK(0:NKQ). Possible bug: the step above
  // the grid is SK_MAX = 50, described as "maximum wave number"
  arrays.step_above[0] = arrays.wavenumber[0];
  for (std::size_t ikq = 1; ikq < nkq; ++ikq) {
    arrays.step_above[ikq] =
        arrays.wavenumber[ikq] - arrays.wavenumber[ikq - 1U];
  }
  arrays.step_above[nkq] = kSkMax;

  result.kqmin = arrays.wavenumber[0];
  result.kqmax = arrays.wavenumber[nkq - 1U];
  result.q_kfac = std::pow(result.kqmax / result.kqmin,
                           1.0F / static_cast<float>(settings.nkq - 1));

  compute_z_steps(arrays.frequency, arrays.frequency_step);
  compute_z_steps(arrays.radian_frequency, arrays.radian_frequency_step);
  compute_z_steps(arrays.wavenumber, arrays.wavenumber_step);
}

// --- direction_grid ---------------------------------------------------------
/**
 * @brief Directions and direction indices (second part of Q_INIT).
 * @param settings Input of the setup.
 * @param arrays The grid arrays.
 * @param[in,out] result The scalar results.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void direction_grid(const XnlInitSettings &settings, const InitArrays &arrays,
                    XnlInitResult &result) noexcept {
  const int naq = settings.naq;
  const bool sector = settings.iq_grid == 1 || settings.iq_grid == 2;
  const bool circle = settings.iq_grid == 3;

  // Possible bug: for other IQ_GRID, the Fortran indices are undefined
  if (sector) {
    result.iaref = (naq / 2) + 1;
  } else if (circle) {
    result.iaref = 1;
  }
  if (settings.iq_grid == 1) {
    result.iaq1 = result.iaref;
    result.iaq2 = naq;
  } else if (settings.iq_grid == 2 || circle) {
    result.iaq1 = 1;
    result.iaq2 = naq;
  }

  // Possible bug: the directions of the host model are expected in degrees,
  // WW3 passes radians (no effect for the full circle used by WW3)
  result.q_sector =
      0.5F * (std::abs(settings.q_dird1) + std::abs(settings.q_dird2));
  if (sector) {
    result.q_deltad = 2.0F * result.q_sector / (static_cast<float>(naq) - 1.0F);
    result.q_ang1 = -result.q_sector;
    result.q_ang2 = result.q_sector;
  } else if (circle) {
    result.q_deltad = kFullCircleDeg / static_cast<float>(naq);
    // Possible bug: the first direction is 0, offsets of WW3 are ignored
    result.q_ang1 = 0.0F;
    // Possible bug: Q_DELTA in radians and from the previous call
    result.q_ang2 = kFullCircleDeg - settings.q_delta_in;
  }
  result.q_delta = result.q_deltad * settings.dera;
  result.ncirc = fortran_int(kCircleFactor * settings.pi / result.q_delta);

  const auto num_directions = static_cast<std::size_t>(naq);
  for (std::size_t iaq = 0; iaq < num_directions; ++iaq) {
    arrays.direction_deg[iaq] =
        result.q_ang1 + (result.q_deltad * static_cast<float>(iaq));
    arrays.direction[iaq] = arrays.direction_deg[iaq] * settings.dera;
  }

  if (sector) {
    result.iag1 = result.iaref;
    result.iag2 = naq;
  } else if (circle) {
    result.iag1 = 1;
    result.iag2 = (naq / 2) + 1;
  }
  result.iamax = result.iag2 - result.iag1 + 1;
}

} // namespace

// --- compute_q_init ---------------------------------------------------------
/**
 * @brief Sets up the spectral grid of the Xnl library (Q_INIT).
 * @details Translation of Q_INIT of mod_xnl4v5.f90 (see xnl4v5_init.h). The
 * factor (iaq - 1.) of the directions is exact in single precision, so that
 * it is computed from the 0-based index.
 * @param settings Input of the setup.
 * @param[out] arrays The grid arrays.
 * @return The scalar results.
 * @pre nkq >= 1, naq >= 1, the array sizes as described in InitArrays.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
XnlInitResult compute_q_init(const XnlInitSettings &settings,
                             const InitArrays &arrays) noexcept {
  XnlInitResult result{};
  result.qk_tail = (settings.qf_tail - 2.0F) / 2.0F;
  result.eps_q = kEpsQ;
  result.sk_max = kSkMax;
  result.wk_max = static_cast<float>(settings.nkq) + kWkOffset;
  wavenumber_grid(settings, arrays, result);
  direction_grid(settings, arrays, result);
  return result;
}

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- q_init_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::compute_q_init (Q_INIT).
 * @param[in] settings Input (XNL_INIT_SETTINGS).
 * @param[out] q_f Frequencies (size nkq).
 * @param[out] q_sig Radian frequencies (size nkq).
 * @param[out] q_k Wavenumbers (size nkq).
 * @param[out] q_kpow Filter powers (size nkq).
 * @param[out] q_cg Group velocities (size nkq).
 * @param[out] q_sk Steps above the wavenumbers (size nkq + 1, from index 0).
 * @param[out] q_df Frequency bandwidths (size nkq).
 * @param[out] q_dsig Radian frequency bandwidths (size nkq).
 * @param[out] q_dk Wavenumber bandwidths (size nkq).
 * @param[out] q_ad Directions in degrees (size naq).
 * @param[out] q_a Directions in radians (size naq).
 * @param[out] result Scalar results (XNL_INIT_RESULT).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_init_cpp(const XnlInitSettings *const settings, float *const q_f,
                float *const q_sig, float *const q_k, float *const q_kpow,
                float *const q_cg, float *const q_sk, float *const q_df,
                float *const q_dsig, float *const q_dk, float *const q_ad,
                float *const q_a, XnlInitResult *const result) noexcept {
  const auto nkq = static_cast<std::size_t>(settings->nkq);
  const auto naq = static_cast<std::size_t>(settings->naq);
  const xnl4v5::InitArrays arrays{
      .frequency = std::span<float>(q_f, nkq),
      .radian_frequency = std::span<float>(q_sig, nkq),
      .wavenumber = std::span<float>(q_k, nkq),
      .filter_power = std::span<float>(q_kpow, nkq),
      .group_velocity = std::span<float>(q_cg, nkq),
      .step_above = std::span<float>(q_sk, nkq + 1U),
      .frequency_step = std::span<float>(q_df, nkq),
      .radian_frequency_step = std::span<float>(q_dsig, nkq),
      .wavenumber_step = std::span<float>(q_dk, nkq),
      .direction_deg = std::span<float>(q_ad, naq),
      .direction = std::span<float>(q_a, naq),
  };
  *result = xnl4v5::compute_q_init(*settings, arrays);
}

} // extern "C"
