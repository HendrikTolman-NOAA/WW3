/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX3_ww3.h
 * @brief Declarations of the friction velocity and drag of Tolman and
 * Chalikov (1996) with a cap on the drag (FLX3) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLX3 of the WAVEWATCH III (WW3)
 * Fortran module w3flx3md.F90 for one spatial point, and its C-compatible
 * interface called from w3flx3md.F90. The computation of FLX2 (FLX2_ww3.h)
 * is used, followed by the cap. The method, the changes from the Fortran
 * code and the possible bugs that are kept are described in FLX3_ww3.cpp.
 * This is a separate unit for now; it may become a service routine of WW4.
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

#ifndef WW4_FLX3_WW3_H
#define WW4_FLX3_WW3_H

// Local
#include "FLX2_ww3.h"

namespace ww4_flx3 {

// --- Flx3Cap ----------------------------------------------------------------
/**
 * @brief Cap on the drag coefficient of FLX3.
 */
struct Flx3Cap {
  int type;      ///< 0 for MIN(CD_MAX, Cd), otherwise CD_MAX TANH (CAP_ID).
  float maximum; ///< Largest drag coefficient (CD_MAX).
};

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
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] ww4_flx2::Flx2Result apply_cap(ww4_flx2::Flx2Result result,
                                             float wind_height,
                                             float wind_speed,
                                             const Flx3Cap &cap) noexcept;

// --- compute_w3flx3 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Tolman and Chalikov
 * (1996) with a cap on the drag (W3FLX3).
 * @param input Wind, depth, peak frequency and first guess of u*.
 * @param settings Settings and constants.
 * @param table Interpolation table of the dispersion relation.
 * @param cap Cap on the drag.
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] ww4_flx2::Flx2Result compute_w3flx3(
    const ww4_flx2::Flx2Input &input, const ww4_flx2::Flx2Settings &settings,
    const ww4_flx2::DispersionTable &table, const Flx3Cap &cap) noexcept;

} // namespace ww4_flx3

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_flx3::compute_w3flx3, bound in
 * w3flx3md.F90 as BIND(C, name="w3flx3_cpp").
 * @param ZWIND Height of the wind speed in m.
 * @param DEPTH Water depth.
 * @param FP Peak frequency.
 * @param U Wind speed.
 * @param UDIR Wind direction.
 * @param[in,out] UST Friction velocity (first guess on input).
 * @param[out] USTD Direction of the friction velocity.
 * @param[in,out] Z0 Roughness length.
 * @param[in,out] CD Drag coefficient (the value before the cap is the input
 * value for zero iterations, see FLX3_ww3.cpp).
 * @param NITTIN Number of iterations.
 * @param CINXSI Constant of the Charnock relation.
 * @param CD_MAX Largest drag coefficient.
 * @param CAP_ID Type of cap.
 * @param TPI 2 pi.
 * @param GRAV Acceleration of gravity.
 * @param EWN1 Wavenumber table EWN1(0:N1MAX+1) of W3DISPMD.
 * @param DSIE Step of the table.
 * @param N1MAX Last interpolation index of the table.
 */
void w3flx3_cpp(float ZWIND, float DEPTH, float FP, float U, float UDIR,
                float *UST, float *USTD, float *Z0, float *CD, int NITTIN,
                float CINXSI, float CD_MAX, int CAP_ID, float TPI, float GRAV,
                const float *EWN1, float DSIE, int N1MAX) noexcept;

} // extern "C"

#endif // WW4_FLX3_WW3_H
