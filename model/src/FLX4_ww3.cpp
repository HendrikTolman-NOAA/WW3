/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX4_ww3.cpp
 * @brief Implementation of the friction velocity and drag of Hwang (2011)
 * (FLX4) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLX4 of w3flx4md.F90 (declarations in
 * FLX4_ww3.h). FLX4 is one of the flux options of WW3 (FLX1 to FLX5), used
 * with the ST6 source terms. The Fortran routine W3FLX4 is a wrapper of the C
 * interface (for W3SRCE and the point output programs). This is a separate
 * unit for now; it may become a service routine of WW4.
 *
 * Method: the drag coefficient of Hwang (2011) scaled with FLX4A0 (CDFAC of
 * the namelist), Cd = FLX4A0 (8.058 + 0.967 U10 - 0.016 U10^2) 1E-4, with
 * u* = U10 SQRT(Cd), for U10 < 50.33 m/s. For higher winds the friction
 * velocity is constant, u* = 2.026 SQRT(FLX4A0) (the value at 50.33 m/s),
 * and Cd = (u* / U10)^2. The roughness length follows from the logarithmic
 * profile, z0 = ZWND EXP(-0.4 / SQRT(Cd)), and the direction of u* is the
 * wind direction. The method requires a wind height of 10 m.
 *
 * Changes from the Fortran code:
 * - The check of the wind height is a separate function
 *   (valid_wind_height); the C interface returns 1 for another height and
 *   the Fortran code writes the message and stops the program, as before.
 * - FLX4A0 of W3GDATMD is passed in.
 * - The S switch code (subroutine tracing) is removed.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - The von Karman constant is the fixed value 0.4, not KAPPA of CONSTANTS.
 * - The Fortran documentation gives USTAR = U10 SQRT(U10) instead of U10
 *   SQRT(CD); the code uses SQRT(CD).
 * - The polynomial of Cd decreases above 30.2 m/s (its maximum); the
 *   constant u* above 50.33 m/s is continuous with the polynomial.
 * - The error message for the wind height has the typing error "HIGHT"
 *   (kept in the message of the Fortran wrapper).
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. U10^2 and (u* / U10)^2 are products, and the order of the
 * operations follows the Fortran expressions.
 *
 * References:
 * - Hwang, P. A., 2011: A note on the ocean surface roughness spectrum. J.
 *   Atmos. Oceanic Technol., 28, 436-443.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section on
 *   the flux computations (FLX4).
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

// Local
#include "FLX4_ww3.h"

// System
#include <cmath>

namespace ww4_flx4 {

namespace {

/// Required height of the wind speed in m.
constexpr float kWindHeight = 10.F;
/// Tolerance of the height of the wind speed in m.
constexpr float kWindHeightTolerance = 0.01F;
/// Wind speed above which the friction velocity is constant.
constexpr float kMaxWindSpeed = 50.33F;
/// Friction velocity above kMaxWindSpeed, divided by SQRT(FLX4A0).
constexpr float kMaxFrictionVelocity = 2.026F;
/// von Karman constant of the logarithmic profile (fixed in W3FLX4).
constexpr float kKarman = 0.4F;

} // namespace

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m (within 0.01 m).
 * @details Section 1 of W3FLX4: ABS(ZWND - 10.) <= 0.01.
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX4 (w3flx4md.F90) by H. L.
 * Tolman, S. Zieger and Q. Liu.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
bool valid_wind_height(const float wind_height) noexcept {
  return !(std::abs(wind_height - kWindHeight) > kWindHeightTolerance);
}

// --- compute_w3flx4 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Hwang (2011)
 * (W3FLX4).
 * @details Section 2 of W3FLX4, see the file description.
 * @pre valid_wind_height(wind_height).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @param wind_speed Wind speed at 10 m (U10).
 * @param wind_direction Wind direction (U10D).
 * @param drag_factor Scaling factor of the drag (FLX4A0).
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX4 (w3flx4md.F90) by H. L.
 * Tolman, S. Zieger and Q. Liu.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
Flx4Result compute_w3flx4(const float wind_height, const float wind_speed,
                          const float wind_direction,
                          const float drag_factor) noexcept {
  Flx4Result r{};
  if (wind_speed >= kMaxWindSpeed) {
    r.friction_velocity = kMaxFrictionVelocity * std::sqrt(drag_factor);
    const float ratio = r.friction_velocity / wind_speed;
    r.drag = ratio * ratio;
  } else {
    r.drag = drag_factor *
             (8.058F + (0.967F * wind_speed) -
              (0.016F * (wind_speed * wind_speed))) *
             1E-4F;
    r.friction_velocity = wind_speed * std::sqrt(r.drag);
  }
  r.roughness = wind_height * std::exp(-kKarman / std::sqrt(r.drag));
  r.direction = wind_direction;
  return r;
}

} // namespace ww4_flx4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3flx4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_flx4::compute_w3flx4.
 * @details Bound in w3flx4md.F90 as BIND(C, name="w3flx4_cpp").
 * @param ZWND Height of the wind speed in m.
 * @param U10 Wind speed.
 * @param U10D Wind direction.
 * @param FLX4A0 Scaling factor of the drag.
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
int w3flx4_cpp(const float ZWND, const float U10, const float U10D,
               const float FLX4A0, float *const UST, float *const USTD,
               float *const Z0, float *const CD) noexcept {
  if (!ww4_flx4::valid_wind_height(ZWND)) {
    return 1;
  }
  const ww4_flx4::Flx4Result r =
      ww4_flx4::compute_w3flx4(ZWND, U10, U10D, FLX4A0);
  *UST = r.friction_velocity;
  *USTD = r.direction;
  *Z0 = r.roughness;
  *CD = r.drag;
  return 0;
}

} // extern "C"
