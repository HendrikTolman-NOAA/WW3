/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX1_ww3.h
 * @brief Declarations of the friction velocity and drag of Wu (1980) (FLX1)
 * for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLX1 of the WAVEWATCH III (WW3)
 * Fortran module w3flx1md.F90 for one spatial point, and its C-compatible
 * interface called from w3flx1md.F90. The method, the changes from the
 * Fortran code and the possible bugs that are kept are described in
 * FLX1_ww3.cpp. This is a separate unit for now; it may become a service
 * routine of WW4.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx1md.F90
 * (W3FLX1) by H. L. Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

#ifndef WW4_FLX1_WW3_H
#define WW4_FLX1_WW3_H

namespace ww4_flx1 {

// --- Flx1Result -------------------------------------------------------------
/**
 * @brief Friction velocity and drag of FLX1.
 */
struct Flx1Result {
  float friction_velocity; ///< Friction velocity (UST).
  float direction;         ///< Direction of the friction velocity (USTD).
  float roughness;         ///< Roughness length z0 (Z0).
  float drag;              ///< Drag coefficient (CD).
};

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m, as required by FLX1
 * (within 0.01 m).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] bool valid_wind_height(float wind_height) noexcept;

// --- compute_w3flx1 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Wu (1980) (W3FLX1).
 * @pre valid_wind_height(wind_height).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @param wind_speed Wind speed at 10 m (U10).
 * @param wind_direction Wind direction (U10D).
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] Flx1Result compute_w3flx1(float wind_height, float wind_speed,
                                        float wind_direction) noexcept;

} // namespace ww4_flx1

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_flx1::compute_w3flx1, bound in
 * w3flx1md.F90 as BIND(C, name="w3flx1_cpp").
 * @param ZWND Height of the wind speed in m.
 * @param U10 Wind speed.
 * @param U10D Wind direction.
 * @param[out] UST Friction velocity.
 * @param[out] USTD Direction of the friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CD Drag coefficient.
 * @return 0 on success, 1 if ZWND is not 10 m (outputs not set).
 */
int w3flx1_cpp(float ZWND, float U10, float U10D, float *UST, float *USTD,
               float *Z0, float *CD) noexcept;

} // extern "C"

#endif // WW4_FLX1_WW3_H
