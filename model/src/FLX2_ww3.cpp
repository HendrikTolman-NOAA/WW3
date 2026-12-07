/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX2_ww3.cpp
 * @brief Implementation of the friction velocity and drag of Tolman and
 * Chalikov (1996) (FLX2) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLX2 of w3flx2md.F90 (declarations in
 * FLX2_ww3.h). FLX2 is one of the flux options of WW3 (FLX1 to FLX5),
 * originally used with the ST2 source terms. The Fortran routine W3FLX2 is a
 * wrapper of the C interface (for W3SRCE and the point output programs);
 * FLX3 (FLX3_ww3.cpp) uses compute_w3flx2 and adds a cap on the drag. This
 * is a separate unit for now; it may become a service routine of WW4.
 *
 * Method: the drag of Tolman and Chalikov (1996) with a Charnock parameter
 * that depends on the wave age. The phase speed at the peak frequency, CP =
 * SIGMA_P / K_P with SIGMA_P = 2 pi MAX(FP, 0.001), follows from the
 * interpolation table EWN1 of W3DISPMD (DISTAB) for SIGMA_P SQRT(DEPTH) in
 * the table, and from the deep water relation otherwise. With U = MAX(0.01,
 * U10), NITTIN iterations of
 *   ALPHA = 0.57 / (CP / MAX(u*, 0.0001))^1.5,
 *   RDCH  = MAX(0, LN(ZWIND GRAV / (CINXSI SQRT(ALPHA) U^2))),
 *   Cd    = 0.001 (0.021 + 10.4 / (RDCH^1.23 + 1.85)),
 *   u*    = SQRT(Cd) U,  z0 = ZWIND EXP(-0.4 / SQRT(Cd)),
 * start from the friction velocity of the previous time step. The direction
 * of u* is the wind direction.
 *
 * Changes from the Fortran code:
 * - The table EWN1, DSIE and N1MAX of W3DISPMD, NITTIN and CINXSI of
 *   W3GDATMD and TPI and GRAV of CONSTANTS are passed in.
 * - For a table index that is not a finite value from 0 to N1MAX + 1 (a
 *   negative or NaN DEPTH), the deep water relation is used; the Fortran
 *   code then converts a NaN or a value beyond the integer range with INT,
 *   which gives an index outside EWN1 (undefined behaviour).
 * - The S switch code (subroutine tracing) is removed.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: with NITTIN < 1 the drag and the roughness length are not
 *   set (INTENT(OUT) arguments of the Fortran code); the C interface then
 *   leaves CD and Z0 unchanged, and compute_w3flx2 returns zero.
 * - Possible bug: the interpolation in EWN1 is also used for the index 0
 *   (between EWN1(0) = 0 and EWN1(1)), while WAVNU1 of W3DISPMD uses the
 *   shallow water relation for this range; for DEPTH = 0 the wavenumber is
 *   0 / 0 (NaN).
 * - The von Karman constant is the fixed value 0.4, not KAPPA of CONSTANTS.
 * - The Fortran documentation lists only W3SRCE as caller; W3FLX2 is also
 *   called by W3OUTP (ww3_outp), ww3_ounp and gx_outp.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. The real powers x^1.5 and x^1.23 use std::pow (powf, as
 * gfortran), U^2 is a product, MAX(x, c) with a constant c is evaluated as
 * std::max(c, x), INT as truncation, and the order of the operations follows
 * the Fortran expressions.
 *
 * References:
 * - Tolman, H. L. and D. Chalikov, 1996: Source terms in a third-generation
 *   wind wave model. J. Phys. Oceanogr., 26, 2497-2518.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section on
 *   the flux computations (FLX2).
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx2md.F90
 * (W3FLX2) by H. L. Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

// Local
#include "FLX2_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

namespace ww4_flx2 {

namespace {

/// Lower limit of the peak frequency in Hz.
constexpr float kMinPeakFrequency = 0.001F;
/// Lower limit of the wind speed.
constexpr float kMinWindSpeed = 0.01F;
/// Lower limit of the friction velocity in the wave age.
constexpr float kMinFrictionVelocity = 0.0001F;
/// von Karman constant of the logarithmic profile (fixed in W3FLX2).
constexpr float kKarman = 0.4F;

} // namespace

// --- compute_w3flx2 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Tolman and Chalikov
 * (1996) (W3FLX2).
 * @details See the file description.
 * @param input Wind, depth, peak frequency and first guess of u*.
 * @param settings Settings and constants.
 * @param table Interpolation table of the dispersion relation.
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLX2 (w3flx2md.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
Flx2Result compute_w3flx2(const Flx2Input &input, const Flx2Settings &settings,
                          const DispersionTable &table) noexcept {
  // Wavenumber and phase speed at the peak frequency
  const float afp =
      settings.tpi * std::max(kMinPeakFrequency, input.peak_frequency);
  const float sqrth = std::sqrt(input.depth);
  const float six = afp * sqrth;
  const float x = six / table.step;
  float wnp = 0.0F;
  if (x >= 0.0F && x < static_cast<float>(table.last) + 1.0F) {
    const int i1 = static_cast<int>(x); // INT, I1 <= N1MAX
    const float r1 = (six / table.step) - static_cast<float>(i1);
    const auto i = static_cast<std::size_t>(i1);
    wnp =
        (((1.F - r1) * table.wavenumber[i]) + (r1 * table.wavenumber[i + 1])) /
        input.depth;
  } else {
    wnp = afp * afp / settings.gravity;
  }
  const float cp = afp / wnp;
  const float unz = std::max(kMinWindSpeed, input.wind_speed);
  Flx2Result r{
      .friction_velocity = input.friction_velocity,
      .direction = input.wind_direction,
      .roughness = 0.0F,
      .drag = 0.0F,
  };
  // Iterations for the friction velocity
  for (int itt = 1; itt <= settings.iterations; ++itt) {
    const float alpha = 0.57F / std::pow(cp / std::max(kMinFrictionVelocity,
                                                       r.friction_velocity),
                                         1.5F);
    const float rdch = std::max(
        0.F, std::log((input.wind_height * settings.gravity) /
                      (settings.cinxsi * std::sqrt(alpha) * (unz * unz))));
    r.drag = 0.001F * (0.021F + (10.4F / (std::pow(rdch, 1.23F) + 1.85F)));
    r.friction_velocity = std::sqrt(r.drag) * unz;
    r.roughness = input.wind_height * std::exp(-kKarman / std::sqrt(r.drag));
  }
  return r;
}

} // namespace ww4_flx2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3flx2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_flx2::compute_w3flx2.
 * @details Bound in w3flx2md.F90 as BIND(C, name="w3flx2_cpp"). For NITTIN <
 * 1, Z0 and CD are left unchanged (see the possible bugs).
 * @param ZWIND Height of the wind speed in m.
 * @param DEPTH Water depth.
 * @param FP Peak frequency.
 * @param U Wind speed.
 * @param UDIR Wind direction.
 * @param[in,out] UST Friction velocity (first guess on input).
 * @param[out] USTD Direction of the friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CD Drag coefficient.
 * @param NITTIN Number of iterations.
 * @param CINXSI Constant of the Charnock relation.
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
void w3flx2_cpp(const float ZWIND, const float DEPTH, const float FP,
                const float U, const float UDIR, float *const UST,
                float *const USTD, float *const Z0, float *const CD,
                const int NITTIN, const float CINXSI, const float TPI,
                const float GRAV, const float *const EWN1, const float DSIE,
                const int N1MAX) noexcept {
  const ww4_flx2::Flx2Result r = ww4_flx2::compute_w3flx2(
      ww4_flx2::Flx2Input{
          .wind_height = ZWIND,
          .depth = DEPTH,
          .peak_frequency = FP,
          .wind_speed = U,
          .wind_direction = UDIR,
          .friction_velocity = *UST,
      },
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
  *UST = r.friction_velocity;
  *USTD = r.direction;
  if (NITTIN >= 1) {
    *Z0 = r.roughness;
    *CD = r.drag;
  }
}

} // extern "C"
