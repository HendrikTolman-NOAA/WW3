/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX1_ww3.cpp
 * @brief Implementation of the friction velocity and drag of Wu (1980)
 * (FLX1) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLX1 of w3flx1md.F90 (declarations in
 * FLX1_ww3.h). FLX1 is one of the flux options of WW3 (FLX1 to FLX5),
 * originally used with the ST1 source terms. The Fortran routine W3FLX1 is a
 * wrapper of the C interface (for W3SRCE and the point output programs).
 * This is a separate unit for now; it may become a service routine of WW4.
 *
 * Method: the drag coefficient of Wu (1980), Cd = 0.001 (0.8 + 0.065 U10),
 * the friction velocity u* = U10 SQRT(Cd), the roughness length of the
 * logarithmic profile z0 = ZWND EXP(-0.4 / SQRT(Cd)), and the direction of
 * u* is the wind direction. The method requires a wind height of 10 m.
 *
 * Changes from the Fortran code:
 * - The check of the wind height is a separate function
 *   (valid_wind_height); the C interface returns 1 for another height and
 *   the Fortran code writes the message and stops the program, as before.
 * - The S switch code (subroutine tracing) is removed.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - The von Karman constant is the fixed value 0.4, not KAPPA of CONSTANTS.
 * - Cd grows linearly with the wind speed without an upper limit.
 * - The error message for the wind height names W3STR1 instead of W3FLX1
 *   and has the typing errors "HIGHT" and "APPRACH" (kept in the message of
 *   the Fortran wrapper).
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code, with the order of the operations of the Fortran
 * expressions.
 *
 * References:
 * - Wu, J., 1980: Wind-stress coefficients over sea surface near neutral
 *   conditions - A revisit. J. Phys. Oceanogr., 10, 727-740.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section on
 *   the flux computations (FLX1).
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

// Local
#include "FLX1_ww3.h"

// System
#include <cmath>

namespace ww4_flx1 {

namespace {

/// Required height of the wind speed in m.
constexpr float kWindHeight = 10.F;
/// Tolerance of the height of the wind speed in m.
constexpr float kWindHeightTolerance = 0.01F;
/// von Karman constant of the logarithmic profile (fixed in W3FLX1).
constexpr float kKarman = 0.4F;

} // namespace

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m (within 0.01 m).
 * @details Section 1 of W3FLX1: ABS(ZWND - 10.) <= 0.01.
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX1 (w3flx1md.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
bool valid_wind_height(const float wind_height) noexcept {
  return !(std::abs(wind_height - kWindHeight) > kWindHeightTolerance);
}

// --- compute_w3flx1 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Wu (1980) (W3FLX1).
 * @details Section 2 of W3FLX1, see the file description.
 * @pre valid_wind_height(wind_height).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @param wind_speed Wind speed at 10 m (U10).
 * @param wind_direction Wind direction (U10D).
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX1 (w3flx1md.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
Flx1Result compute_w3flx1(const float wind_height, const float wind_speed,
                          const float wind_direction) noexcept {
  Flx1Result r{};
  r.drag = 0.001F * (0.8F + (0.065F * wind_speed));
  r.roughness = wind_height * std::exp(-kKarman / std::sqrt(r.drag));
  r.friction_velocity = wind_speed * std::sqrt(r.drag);
  r.direction = wind_direction;
  return r;
}

} // namespace ww4_flx1

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3flx1_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_flx1::compute_w3flx1.
 * @details Bound in w3flx1md.F90 as BIND(C, name="w3flx1_cpp").
 * @param ZWND Height of the wind speed in m.
 * @param U10 Wind speed.
 * @param U10D Wind direction.
 * @param[out] UST Friction velocity.
 * @param[out] USTD Direction of the friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CD Drag coefficient.
 * @return 0 on success, 1 if ZWND is not 10 m (outputs not set).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3flx1_cpp(const float ZWND, const float U10, const float U10D,
               float *const UST, float *const USTD, float *const Z0,
               float *const CD) noexcept {
  if (!ww4_flx1::valid_wind_height(ZWND)) {
    return 1;
  }
  const ww4_flx1::Flx1Result r = ww4_flx1::compute_w3flx1(ZWND, U10, U10D);
  *UST = r.friction_velocity;
  *USTD = r.direction;
  *Z0 = r.roughness;
  *CD = r.drag;
  return 0;
}

} // extern "C"
