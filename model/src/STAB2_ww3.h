/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file STAB2_ww3.h
 * @brief Declarations of the stability correction of the ST2 source terms
 * (STAB2) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of the stability correction of the
 * effective wind speed of WAVEWATCH III (WW3) (switch STAB2, section 5 of
 * W3UWND in w3updtmd.F90, and the point output programs ww3_outp, ww3_ounp
 * and gx_outp) for one spatial point, and its C-compatible interface called
 * from w3stab2md.F90. The method and the changes from the Fortran code are
 * described in STAB2_ww3.cpp.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3updtmd.F90
 * (W3UWND, switch STAB2) by H. L. Tolman.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */

#pragma once

// --- Stab2Settings ----------------------------------------------------------
/**
 * @brief Settings and constants of the stability correction (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * STAB2_GRID in w3stab2md.F90. The member names are the WW3 Fortran names.
 */
struct Stab2Settings {
  float zwind;  ///< Height of the wind speed in m (ZWIND).
  float grav;   ///< Acceleration of gravity (GRAV of CONSTANTS).
  float shstab; ///< Mean factor of the effective wind speed (SHSTAB).
  float ofstab; ///< Offset of the stability parameter (OFSTAB).
  float ccng;   ///< Correction for negative stability (CCNG).
  float ccps;   ///< Correction for positive stability (CCPS).
  float ffng;   ///< Scale factor for negative stability (FFNG).
  float ffps;   ///< Scale factor for positive stability (FFPS).
};

namespace ww4_stab2 {

// --- compute_stab2_factor ---------------------------------------------------
/**
 * @brief Stability correction factor of the effective wind speed (STAB2).
 * @param air_sea_difference Air-sea temperature difference in K (AS).
 * @param wind_speed Wind speed at the height zwind (U10).
 * @param settings Settings and constants.
 * @return The factor ASF; the effective wind speed is U10 / ASF.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
[[nodiscard]] float
compute_stab2_factor(float air_sea_difference, float wind_speed,
                     const Stab2Settings &settings) noexcept;

} // namespace ww4_stab2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_stab2::compute_stab2_factor, bound in
 * w3stab2md.F90 as BIND(C, name="w3stab2_cpp").
 * @param AS Air-sea temperature difference.
 * @param U10 Wind speed.
 * @param GRID Settings and constants (STAB2_GRID).
 * @return The factor ASF.
 */
float w3stab2_cpp(float AS, float U10, const Stab2Settings *GRID) noexcept;

} // extern "C"
