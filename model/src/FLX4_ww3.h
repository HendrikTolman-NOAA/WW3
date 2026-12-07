/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX4_ww3.h
 * @brief Declarations of the friction velocity and drag of Hwang (2011)
 * (FLX4) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLX4 of the WAVEWATCH III (WW3)
 * Fortran module w3flx4md.F90 for one spatial point, and its C-compatible
 * interface called from w3flx4md.F90. The method, the changes from the
 * Fortran code and the possible bugs that are kept are described in
 * FLX4_ww3.cpp. This is a separate unit for now; it may become a service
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx4md.F90
 * (W3FLX4) by H. L. Tolman, S. Zieger and Q. Liu.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

#ifndef WW4_FLX4_WW3_H
#define WW4_FLX4_WW3_H

namespace ww4_flx4 {

// --- Flx4Result -------------------------------------------------------------
/**
 * @brief Friction velocity and drag of FLX4.
 */
struct Flx4Result {
  float friction_velocity; ///< Friction velocity (UST).
  float direction;         ///< Direction of the friction velocity (USTD).
  float roughness;         ///< Roughness length z0 (Z0).
  float drag;              ///< Drag coefficient (CD).
};

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m, as required by FLX4
 * (within 0.01 m).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] bool valid_wind_height(float wind_height) noexcept;

// --- compute_w3flx4 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Hwang (2011)
 * (W3FLX4).
 * @pre valid_wind_height(wind_height).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @param wind_speed Wind speed at 10 m (U10).
 * @param wind_direction Wind direction (U10D).
 * @param drag_factor Scaling factor of the drag (FLX4A0 of W3GDATMD).
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] Flx4Result compute_w3flx4(float wind_height, float wind_speed,
                                        float wind_direction,
                                        float drag_factor) noexcept;

} // namespace ww4_flx4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_flx4::compute_w3flx4, bound in
 * w3flx4md.F90 as BIND(C, name="w3flx4_cpp").
 * @param ZWND Height of the wind speed in m.
 * @param U10 Wind speed.
 * @param U10D Wind direction.
 * @param FLX4A0 Scaling factor of the drag.
 * @param[out] UST Friction velocity.
 * @param[out] USTD Direction of the friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CD Drag coefficient.
 * @return 0 on success, 1 if ZWND is not 10 m (outputs not set).
 */
int w3flx4_cpp(float ZWND, float U10, float U10D, float FLX4A0, float *UST,
               float *USTD, float *Z0, float *CD) noexcept;

} // extern "C"

#endif // WW4_FLX4_WW3_H
