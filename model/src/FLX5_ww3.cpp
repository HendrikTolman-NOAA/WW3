/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX5_ww3.cpp
 * @brief Implementation of the friction velocity and drag from the stress of
 * an atmospheric model (FLX5) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLX5 of w3flx5md.F90 (declarations in
 * FLX5_ww3.h). FLX5 is one of the flux options of WW3 (FLX1 to FLX5) and is
 * used with the ST4 and ST6 source terms. The Fortran routine W3FLX5 is a
 * wrapper of the C interface (for W3SRCE, the point output programs and
 * ST6); the C++ version of W3SPR4 (ST4_ww3.cpp) calls compute_w3flx5
 * directly. This is a separate unit for now; it may become a service routine
 * of WW4.
 *
 * Method: the friction velocity follows from the total stress TAUA of the
 * atmospheric model and the air density, u* = MAX(1E-4, SQRT(TAUA /
 * RHOAIR)), its direction is the direction of the stress TAUADIR, and with
 * the wind speed U = MAX(0.01, U10) the drag coefficient is Cd = (u* / U)^2.
 * The roughness length follows from the logarithmic profile, z0 = ZWND
 * EXP(-KAPPA MIN(U / u*, 100)), and the Charnock coefficient, for U > 2.5
 * m/s, from z0 without the viscous roughness 0.11 NU_AIR / u* (Smith,
 * 1988), CHARN = (z0 - 0.11 NU_AIR / u*) GRAV / u*^2, limited to 0.0095 to
 * 0.035 (0.0095 for U <= 2.5 m/s). The method requires a wind height of 10
 * m.
 *
 * Changes from the Fortran code:
 * - The check of the wind height is a separate function
 *   (valid_wind_height); the C interface returns 1 for another height and
 *   the Fortran code writes the message and stops the program, as before.
 * - The constants KAPPA, GRAV and NU_AIR of CONSTANTS are passed in.
 * - The S switch code (subroutine tracing) is removed.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - The Charnock coefficient is limited to 0.0095 to 0.035, independent of
 *   the settings of the source terms (for instance AALPHA of ST4).
 * - The wind direction U10D is not used; the direction of the friction
 *   velocity is the direction of the stress of the atmospheric model.
 * - Only a wind height of 10 m is accepted, while the roughness length is
 *   computed for the height ZWND.
 * - The Fortran documentation lists only W3SRCE as caller; W3FLX5 is also
 *   called by W3SPR4 (ST4), W3OUTP (ww3_outp), ww3_ounp and gx_outp.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. u*^2 and (u* / U)^2 are evaluated as products (as gfortran),
 * MAX(x, c) and MIN(x, c) with a constant c as std::max(c, x) and
 * std::min(c, x), and the order of the operations follows the Fortran
 * expressions.
 *
 * References:
 * - Smith, S. D., 1988: Coefficients for sea surface wind stress, heat flux,
 *   and wind profiles as a function of wind speed and temperature. J.
 *   Geophys. Res., 93, 15467-15472.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section on
 *   the flux computations (FLX5).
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx5md.F90
 * (W3FLX5) by N. G. Valiente, J. Edward and A. Saulter.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

// Local
#include "FLX5_ww3.h"

// System
#include <algorithm>
#include <cmath>

namespace ww4_flx5 {

namespace {

/// Required height of the wind speed in m.
constexpr float kWindHeight = 10.F;
/// Tolerance of the height of the wind speed in m.
constexpr float kWindHeightTolerance = 0.01F;
/// Lower limit of the friction velocity.
constexpr float kMinFrictionVelocity = 1E-4F;
/// Lower limit of the wind speed.
constexpr float kMinWindSpeed = 0.01F;
/// Upper limit of U / u* (inverse square root of the drag coefficient).
constexpr float kMaxSqrtCdInverse = 100.0F;
/// Wind speed above which the Charnock coefficient is computed.
constexpr float kCharnockWindSpeed = 2.5F;
/// Factor of the viscous roughness length (Smith, 1988).
constexpr float kViscousRoughness = 0.11F;
/// Lower limit of the Charnock coefficient.
constexpr float kMinCharnock = 0.0095F;
/// Upper limit of the Charnock coefficient.
constexpr float kMaxCharnock = 0.035F;

} // namespace

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m (within 0.01 m).
 * @details Section 1 of W3FLX5: ABS(ZWND - 10.) <= 0.01.
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX5 (w3flx5md.F90) by N. G.
 * Valiente, J. Edward and A. Saulter.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
bool valid_wind_height(const float wind_height) noexcept {
  return !(std::abs(wind_height - kWindHeight) > kWindHeightTolerance);
}

// --- compute_w3flx5 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag, roughness length and Charnock coefficient
 * from the stress of an atmospheric model (W3FLX5).
 * @details Section 2 of W3FLX5, see the file description.
 * @pre valid_wind_height(input.wind_height).
 * @param input Wind and stress of the atmospheric model.
 * @param constants Physical constants.
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX5 (w3flx5md.F90) by N. G.
 * Valiente, J. Edward and A. Saulter.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
Flx5Result compute_w3flx5(const Flx5Input &input,
                          const Flx5Constants &constants) noexcept {
  Flx5Result r{};
  const float ust = std::max(kMinFrictionVelocity,
                             std::sqrt(input.stress / input.air_density));
  const float unz = std::max(kMinWindSpeed, input.wind_speed);
  const float ratio = ust / unz;
  r.friction_velocity = ust;
  r.drag = ratio * ratio;
  r.direction = input.stress_direction;
  const float sqrtcdm1 = std::min(kMaxSqrtCdInverse, unz / ust);
  r.roughness = input.wind_height * std::exp(-constants.kappa * sqrtcdm1);
  if (unz > kCharnockWindSpeed) {
    float charn =
        (r.roughness - (kViscousRoughness * constants.air_viscosity / ust)) *
        constants.gravity / (ust * ust);
    charn = std::max(kMinCharnock, charn);
    r.charnock = std::min(kMaxCharnock, charn);
  } else {
    r.charnock = kMinCharnock;
  }
  return r;
}

} // namespace ww4_flx5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3flx5_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_flx5::compute_w3flx5.
 * @details Bound in w3flx5md.F90 as BIND(C, name="w3flx5_cpp").
 * @param ZWND Height of the wind speed in m.
 * @param U10 Wind speed.
 * @param U10D Wind direction (not used).
 * @param TAUA Total stress of the atmosphere.
 * @param TAUADIR Direction of the stress.
 * @param RHOAIR Air density.
 * @param KAPPA von Karman constant.
 * @param GRAV Acceleration of gravity.
 * @param NU_AIR Kinematic viscosity of air.
 * @param[out] UST Friction velocity.
 * @param[out] USTD Direction of the friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CD Drag coefficient.
 * @param[out] CHARN Charnock coefficient.
 * @return 0 on success, 1 if ZWND is not 10 m (outputs not set).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
int w3flx5_cpp(const float ZWND, const float U10, const float U10D,
               const float TAUA, const float TAUADIR, const float RHOAIR,
               const float KAPPA, const float GRAV, const float NU_AIR,
               float *const UST, float *const USTD, float *const Z0,
               float *const CD, float *const CHARN) noexcept {
  if (!ww4_flx5::valid_wind_height(ZWND)) {
    return 1;
  }
  const ww4_flx5::Flx5Result r = ww4_flx5::compute_w3flx5(
      ww4_flx5::Flx5Input{
          .wind_height = ZWND,
          .wind_speed = U10,
          .wind_direction = U10D,
          .stress = TAUA,
          .stress_direction = TAUADIR,
          .air_density = RHOAIR,
      },
      ww4_flx5::Flx5Constants{
          .kappa = KAPPA,
          .gravity = GRAV,
          .air_viscosity = NU_AIR,
      });
  *UST = r.friction_velocity;
  *USTD = r.direction;
  *Z0 = r.roughness;
  *CD = r.drag;
  *CHARN = r.charnock;
  return 0;
}

} // extern "C"
