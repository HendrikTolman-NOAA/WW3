/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLD2_ww3.h
 * @brief Declarations of the diagnostic wind stress of Donelan et al. (2012)
 * (FLD2) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLD2 and of the routine WND2SAT of
 * the WAVEWATCH III (WW3) Fortran module w3fld2md.F90 for one spatial point,
 * and their C-compatible interfaces called from that module. The helper
 * routines APPENDTAIL, SIG2WN and WND2Z0M and the structures of the settings
 * (Fld1Grid) and of the input (Fld1Input) are those of FLD1 (FLD1_ww3.h).
 * The method, the changes from the Fortran code, the possible bugs that are
 * kept and the references are described in FLD2_ww3.cpp. The structures and
 * the extern "C" wrappers keep the WW3 Fortran names for easy
 * cross-referencing with w3fld2md.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3fld2md.F90
 * (W3FLD2, WND2SAT) by B. G. Reichl, with contributions by J. Meixner and
 * X. Chen.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */

#pragma once

// Local
#include "FLD1_ww3.h"

// System
#include <span>

// --- Fld2Output -------------------------------------------------------------
/**
 * @brief Results of FLD2 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * FLD2_OUT in w3fld2md.F90. The status is a sum of the flags
 * ww4_fld2::kNotConverged, ww4_fld2::kBulkStress and ww4_fld2::kGridTooSmall,
 * for the messages that the Fortran code writes. CD and UST_CALC are the
 * values of the calculated stress written in the message of the bulk stress.
 */
struct Fld2Output {
  int status;     ///< Sum of the status flags.
  float ust;      ///< Friction velocity (UST).
  float ustd;     ///< Direction of the friction velocity (USTD).
  float z0;       ///< Roughness length (Z0).
  float taunux;   ///< Viscous stress, x component (TAUNUX).
  float tauny;    ///< Viscous stress, y component (TAUNUY).
  float charn;    ///< Charnock parameter (CHARN).
  float cd;       ///< Drag coefficient of the calculated stress (CD).
  float ust_calc; ///< Friction velocity of the calculated stress.
};

namespace ww4_fld2 {

/// Status flag: the stress iteration did not converge ("Stress not
/// converged").
inline constexpr int kNotConverged = ww4_fld1::kNotConverged;
/// Status flag: the bulk stress is used ("W3FLD2 failed, using bulk").
inline constexpr int kBulkStress = ww4_fld1::kBulkStress;
/// Status flag: the extended spectrum has less than 6 wavenumbers; no result.
inline constexpr int kGridTooSmall = ww4_fld1::kGridTooSmall;

// --- compute_wnd2sat --------------------------------------------------------
/**
 * @brief Saturation level of the tail from the 10 m wind (WND2SAT of FLD2).
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The 1-D saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
[[nodiscard]] float compute_wnd2sat(float wind_10m) noexcept;

// --- compute_w3fld2 ---------------------------------------------------------
/**
 * @brief Diagnostic wind stress from the wave spectrum (W3FLD2).
 * @param action_density Action density A(ith, ik) (size nk * nth).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param direction Directions TH(1:NTH) in rad.
 * @param grid Settings and constants.
 * @param input Peak frequency, wind, height, depth and air density.
 * @return The friction velocity and direction, the roughness length, the
 * viscous stress, the Charnock parameter and the status.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
[[nodiscard]] Fld2Output compute_w3fld2(std::span<const float> action_density,
                                        std::span<const float> frequency,
                                        std::span<const float> direction,
                                        const Fld1Grid &grid,
                                        const Fld1Input &input);

} // namespace ww4_fld2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_fld2::compute_w3fld2, bound in
 * w3fld2md.F90 as BIND(C, name="w3fld2_cpp").
 * @param ASPC Action density (NK * NTH).
 * @param SIG Radian frequencies (NK).
 * @param TH Directions (NTH).
 * @param GRID Settings and constants (FLD1_GRID).
 * @param INPUT Peak frequency, wind, height, depth and air density (FLD1_IN).
 * @param[out] OUT Results and status (FLD2_OUT).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3fld2_cpp(const float *ASPC, const float *SIG, const float *TH,
               const Fld1Grid *GRID, const Fld1Input *INPUT,
               Fld2Output *OUT) noexcept;

/**
 * @brief Fortran interface to ww4_fld2::compute_wnd2sat, bound in
 * w3fld2md.F90 as BIND(C, name="wnd2sat_fld2_cpp").
 * @param WND10 Wind speed at 10 m.
 * @return The saturation level.
 */
float wnd2sat_fld2_cpp(float WND10) noexcept;

} // extern "C"
