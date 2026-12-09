/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file STAB2_ww3.cpp
 * @brief Implementation of the stability correction of the ST2 source terms
 * (STAB2) for WAVEWATCH IV (WW4).
 * @details Translation of the stability correction of the effective wind
 * speed (switch STAB2, declarations in STAB2_ww3.h). In WW3 the same
 * computation is in section 5 of W3UWND (w3updtmd.F90) and in the point
 * output programs ww3_outp, ww3_ounp and gx_outp. All four call the Fortran
 * function W3STAB2 of w3stab2md.F90, a wrapper of the C interface.
 *
 * Method (Tolman, 2002): the bulk stability parameter
 * ST = ZWIND g / 273 * dT / MAX(5, U10)^2, with dT the air-sea temperature
 * difference and 273 K a reference temperature, limited to [-1, 1], gives
 * the factor
 * ASF = SQRT( (1 + CCNG TANH(MAX(0, FFNG (ST - OFSTAB)))
 *            + CCPS TANH(MAX(0, FFPS (ST - OFSTAB))) ) / SHSTAB ).
 * FFNG < 0 and FFPS > 0 (set by ww3_grid from the namelist SIN2), so that
 * the first term acts for unstable (ST < OFSTAB) and the second for stable
 * stratification. The effective wind speed U10 / ASF is used by the ST2
 * source terms; ASF is kept by WW3 (for instance for the output of the
 * friction velocity).
 *
 * Changes from the Fortran code: the four copies of the computation are one
 * routine. STAB0 = ZWIND g / 273 is computed for each point (it was computed
 * once before the loop over the sea points in W3UWND), with the same result.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code, with the order of the operations of the Fortran expressions.
 * MAX(c, x) and MIN(c, x) with a constant c are std::max(c, x) and
 * std::min(c, x), as in the other C++ units.
 *
 * References:
 * - Tolman, H. L., 2002: Validation of WAVEWATCH III version 1.15 for a
 *   global domain. NOAA/NWS/NCEP/OMB Technical Note 213, 33 pp.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section ST2
 *   (stability correction).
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

// Local
#include "STAB2_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <type_traits>

namespace ww4_stab2 {

namespace {

/// Reference temperature of the stability parameter in K.
constexpr float kReferenceTemperature = 273.F;
/// Lower limit of the wind speed in the stability parameter in m/s.
constexpr float kMinWindSpeed = 5.F;
/// Limit of the magnitude of the stability parameter.
constexpr float kMaxStability = 1.F;

} // namespace

// --- compute_stab2_factor ---------------------------------------------------
/**
 * @brief Stability correction factor of the effective wind speed (STAB2).
 * @details Section 5 of W3UWND, see the file description.
 * @param air_sea_difference Air-sea temperature difference in K (AS).
 * @param wind_speed Wind speed at the height zwind (U10).
 * @param settings Settings and constants.
 * @return The factor ASF; the effective wind speed is U10 / ASF.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3UWND (w3updtmd.F90) by H. L.
 * Tolman.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float compute_stab2_factor(const float air_sea_difference,
                           const float wind_speed,
                           const Stab2Settings &settings) noexcept {
  const float stab0 = settings.zwind * settings.grav / kReferenceTemperature;
  const float umin = std::max(kMinWindSpeed, wind_speed);
  float stab = stab0 * air_sea_difference / (umin * umin);
  stab = std::max(-kMaxStability, std::min(kMaxStability, stab));
  const float tharg1 = std::max(0.F, settings.ffng * (stab - settings.ofstab));
  const float tharg2 = std::max(0.F, settings.ffps * (stab - settings.ofstab));
  const float cor1 = settings.ccng * std::tanh(tharg1);
  const float cor2 = settings.ccps * std::tanh(tharg2);
  return std::sqrt((1.F + cor1 + cor2) / settings.shstab);
}

} // namespace ww4_stab2

// Layout of the structure shared with the BIND(C) type of w3stab2md.F90
static_assert(std::is_standard_layout_v<Stab2Settings>);
static_assert(sizeof(Stab2Settings) == 8 * sizeof(float));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3stab2_cpp ------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_stab2::compute_stab2_factor.
 * @details Bound in w3stab2md.F90 as BIND(C, name="w3stab2_cpp").
 * @param AS Air-sea temperature difference.
 * @param U10 Wind speed.
 * @param GRID Settings and constants (STAB2_GRID).
 * @return The factor ASF.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float w3stab2_cpp(const float AS, const float U10,
                  const Stab2Settings *const GRID) noexcept {
  return ww4_stab2::compute_stab2_factor(AS, U10, *GRID);
}

} // extern "C"
