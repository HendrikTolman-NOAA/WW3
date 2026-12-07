/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX2_ww3.h
 * @brief Declarations of the friction velocity and drag of Tolman and
 * Chalikov (1996) (FLX2) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLX2 of the WAVEWATCH III (WW3)
 * Fortran module w3flx2md.F90 for one spatial point, and its C-compatible
 * interface called from w3flx2md.F90. The computation is also used by FLX3
 * (FLX3_ww3.h), which adds a cap on the drag. The method, the changes from
 * the Fortran code and the possible bugs that are kept are described in
 * FLX2_ww3.cpp. This is a separate unit for now; it may become a service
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx2md.F90
 * (W3FLX2) by H. L. Tolman.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

#ifndef WW4_FLX2_WW3_H
#define WW4_FLX2_WW3_H

// System
#include <span>

namespace ww4_flx2 {

// --- Flx2Input --------------------------------------------------------------
/**
 * @brief Wind, depth and peak frequency at one point.
 */
struct Flx2Input {
  float wind_height;       ///< Height of the wind speed in m (ZWIND).
  float depth;             ///< Water depth (DEPTH).
  float peak_frequency;    ///< Peak frequency in Hz (FP).
  float wind_speed;        ///< Wind speed (U).
  float wind_direction;    ///< Wind direction (UDIR).
  float friction_velocity; ///< First guess of the friction velocity (UST).
};

// --- Flx2Settings -----------------------------------------------------------
/**
 * @brief Settings and constants of FLX2.
 */
struct Flx2Settings {
  int iterations; ///< Number of iterations (NITTIN of W3GDATMD).
  float cinxsi;   ///< Constant of the Charnock relation (CINXSI).
  float tpi;      ///< 2 pi (TPI of CONSTANTS).
  float gravity;  ///< Acceleration of gravity (GRAV of CONSTANTS).
};

// --- DispersionTable --------------------------------------------------------
/**
 * @brief Interpolation table of the wavenumbers of W3DISPMD (DISTAB).
 */
struct DispersionTable {
  std::span<const float> wavenumber; ///< EWN1(0:N1MAX+1) of W3DISPMD.
  float step;                        ///< Step of SIGMA SQRT(DEPTH) (DSIE).
  int last;                          ///< Last interpolation index (N1MAX).
};

// --- Flx2Result -------------------------------------------------------------
/**
 * @brief Friction velocity and drag of FLX2.
 */
struct Flx2Result {
  float friction_velocity; ///< Friction velocity (UST).
  float direction;         ///< Direction of the friction velocity (USTD).
  float roughness;         ///< Roughness length z0 (Z0).
  float drag;              ///< Drag coefficient (CD).
};

// --- compute_w3flx2 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag and roughness length of Tolman and Chalikov
 * (1996) (W3FLX2).
 * @param input Wind, depth, peak frequency and first guess of u*.
 * @param settings Settings and constants.
 * @param table Interpolation table of the dispersion relation.
 * @return The friction velocity and drag (the first guess of u* and zero
 * drag and roughness for zero iterations, see FLX2_ww3.cpp).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] Flx2Result compute_w3flx2(const Flx2Input &input,
                                        const Flx2Settings &settings,
                                        const DispersionTable &table) noexcept;

} // namespace ww4_flx2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_flx2::compute_w3flx2, bound in
 * w3flx2md.F90 as BIND(C, name="w3flx2_cpp").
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
 */
void w3flx2_cpp(float ZWIND, float DEPTH, float FP, float U, float UDIR,
                float *UST, float *USTD, float *Z0, float *CD, int NITTIN,
                float CINXSI, float TPI, float GRAV, const float *EWN1,
                float DSIE, int N1MAX) noexcept;

} // extern "C"

#endif // WW4_FLX2_WW3_H
