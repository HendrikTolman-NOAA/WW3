/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX3_ww3.cpp
 * @brief Implementation of the friction velocity and drag of Tolman and
 * Chalikov (1996) with a cap on the drag (FLX3) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLX3 of w3flx3md.F90 (declarations in
 * FLX3_ww3.h). FLX3 is one of the flux options of WW3 (FLX1 to FLX5), used
 * with the ST2 source terms. The Fortran routine W3FLX3 is a wrapper of the
 * C interface (for W3SRCE and the point output programs). This is a
 * separate unit for now; it may become a service routine of WW4.
 *
 * Method: the drag of FLX2 (Tolman and Chalikov, 1996, see FLX2_ww3.cpp;
 * the code of W3FLX3 before the cap is the same as that of W3FLX2), capped
 * with Cd = MIN(CD_MAX, Cd) for CAP_ID = 0 and with Cd = CD_MAX TANH(Cd /
 * CD_MAX) otherwise. The friction velocity and the roughness length then
 * follow from the capped drag: u* = SQRT(Cd) U and z0 = ZWIND EXP(-0.4 /
 * SQRT(Cd)), with U = MAX(0.01, U10).
 *
 * Changes from the Fortran code:
 * - The code before the cap is ww4_flx2::compute_w3flx2 (the same as the
 *   Fortran code of W3FLX3), and the cap is the function apply_cap.
 * - NITTIN, CINXSI, CD_MAX and CAP_ID of W3GDATMD, the table EWN1, DSIE and
 *   N1MAX of W3DISPMD and TPI and GRAV of CONSTANTS are passed in.
 * - The S switch code (subroutine tracing) is removed.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - The possible bugs of FLX2 (FLX2_ww3.cpp). With NITTIN < 1, the Fortran
 *   code caps the drag CD that is not set (INTENT(OUT)); the C interface
 *   then caps the input value of CD, as the Fortran code does in practice.
 * - The von Karman constant is the fixed value 0.4, not KAPPA of CONSTANTS.
 *
 * Floating point: as FLX2 (FLX2_ww3.cpp); MIN(CD_MAX, Cd) is evaluated as
 * std::min(CD_MAX, Cd).
 *
 * References:
 * - Tolman, H. L. and D. Chalikov, 1996: Source terms in a third-generation
 *   wind wave model. J. Phys. Oceanogr., 26, 2497-2518.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section on
 *   the flux computations (FLX3).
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx3md.F90
 * (W3FLX3) by H. L. Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

// Local
#include "FLX3_ww3.h"
#include "FLX2_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

namespace ww4_flx3 {

namespace {

/// Lower limit of the wind speed.
constexpr float kMinWindSpeed = 0.01F;
/// von Karman constant of the logarithmic profile (fixed in W3FLX3).
constexpr float kKarman = 0.4F;

} // namespace

// --- apply_cap --------------------------------------------------------------
/**
 * @brief Cap on the drag coefficient, with the friction velocity and the
 * roughness length of the capped drag (last section of W3FLX3).
 * @param result Friction velocity and drag of FLX2.
 * @param wind_height Height of the wind speed in m (ZWIND).
 * @param wind_speed Wind speed (U).
 * @param cap Cap on the drag.
 * @return The friction velocity and drag with the cap.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX3 (w3flx3md.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
ww4_flx2::Flx2Result apply_cap(ww4_flx2::Flx2Result result,
                               const float wind_height, const float wind_speed,
                               const Flx3Cap &cap) noexcept {
  if (cap.type == 0) {
    result.drag = std::min(cap.maximum, result.drag);
  } else {
    result.drag = cap.maximum * std::tanh(result.drag / cap.maximum);
  }
  const float unz = std::max(kMinWindSpeed, wind_speed);
  result.friction_velocity = std::sqrt(result.drag) * unz;
  result.roughness = wind_height * std::exp(-kKarman / std::sqrt(result.drag));
  return result;
}

// --- compute_w3flx3 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Tolman and Chalikov
 * (1996) with a cap on the drag (W3FLX3).
 * @details ww4_flx2::compute_w3flx2 followed by apply_cap.
 * @param input Wind, depth, peak frequency and first guess of u*.
 * @param settings Settings and constants.
 * @param table Interpolation table of the dispersion relation.
 * @param cap Cap on the drag.
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX3 (w3flx3md.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
ww4_flx2::Flx2Result compute_w3flx3(const ww4_flx2::Flx2Input &input,
                                    const ww4_flx2::Flx2Settings &settings,
                                    const ww4_flx2::DispersionTable &table,
                                    const Flx3Cap &cap) noexcept {
  return apply_cap(ww4_flx2::compute_w3flx2(input, settings, table),
                   input.wind_height, input.wind_speed, cap);
}

} // namespace ww4_flx3

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3flx3_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_flx3::compute_w3flx3.
 * @details Bound in w3flx3md.F90 as BIND(C, name="w3flx3_cpp"). For NITTIN <
 * 1, the input value of CD is capped (see the possible bugs).
 * @param ZWIND Height of the wind speed in m.
 * @param DEPTH Water depth.
 * @param FP Peak frequency.
 * @param U Wind speed.
 * @param UDIR Wind direction.
 * @param[in,out] UST Friction velocity (first guess on input).
 * @param[out] USTD Direction of the friction velocity.
 * @param[in,out] Z0 Roughness length.
 * @param[in,out] CD Drag coefficient.
 * @param NITTIN Number of iterations.
 * @param CINXSI Constant of the Charnock relation.
 * @param CD_MAX Largest drag coefficient.
 * @param CAP_ID Type of cap.
 * @param TPI 2 pi.
 * @param GRAV Acceleration of gravity.
 * @param EWN1 Wavenumber table EWN1(0:N1MAX+1) of W3DISPMD.
 * @param DSIE Step of the table.
 * @param N1MAX Last interpolation index of the table.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
void w3flx3_cpp(const float ZWIND, const float DEPTH, const float FP,
                const float U, const float UDIR, float *const UST,
                float *const USTD, float *const Z0, float *const CD,
                const int NITTIN, const float CINXSI, const float CD_MAX,
                const int CAP_ID, const float TPI, const float GRAV,
                const float *const EWN1, const float DSIE,
                const int N1MAX) noexcept {
  const ww4_flx2::Flx2Input input{
      .wind_height = ZWIND,
      .depth = DEPTH,
      .peak_frequency = FP,
      .wind_speed = U,
      .wind_direction = UDIR,
      .friction_velocity = *UST,
  };
  ww4_flx2::Flx2Result r = ww4_flx2::compute_w3flx2(
      input,
      ww4_flx2::Flx2Settings{
          .iterations = NITTIN,
          .cinxsi = CINXSI,
          .tpi = TPI,
          .gravity = GRAV,
      },
      ww4_flx2::DispersionTable{
          .wavenumber = std::span<const float>(
              EWN1, static_cast<std::size_t>(std::max(N1MAX, 0)) + 2),
          .step = DSIE,
          .last = N1MAX,
      });
  if (NITTIN < 1) {
    r.drag = *CD; // not set by the iterations (see the possible bugs)
  }
  r = ww4_flx3::apply_cap(r, ZWIND, U,
                          ww4_flx3::Flx3Cap{.type = CAP_ID, .maximum = CD_MAX});
  *UST = r.friction_velocity;
  *USTD = r.direction;
  *Z0 = r.roughness;
  *CD = r.drag;
}

} // extern "C"
