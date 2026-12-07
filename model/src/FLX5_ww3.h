/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLX5_ww3.h
 * @brief Declarations of the friction velocity and drag from the stress of an
 * atmospheric model (FLX5) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLX5 of the WAVEWATCH III (WW3)
 * Fortran module w3flx5md.F90 for one spatial point, and its C-compatible
 * interface called from w3flx5md.F90. It is also called directly by the C++
 * version of W3SPR4 (ST4_ww3.cpp). The method, the changes from the Fortran
 * code and the possible bugs that are kept are described in FLX5_ww3.cpp.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3flx5md.F90
 * (W3FLX5) by N. G. Valiente, J. Edward and A. Saulter.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

#ifndef WW4_FLX5_WW3_H
#define WW4_FLX5_WW3_H

namespace ww4_flx5 {

// --- Flx5Input --------------------------------------------------------------
/**
 * @brief Wind and stress of the atmospheric model at one point.
 */
struct Flx5Input {
  float wind_height;      ///< Height of the wind speed in m (ZWND).
  float wind_speed;       ///< Wind speed (U10).
  float wind_direction;   ///< Wind direction (U10D, not used).
  float stress;           ///< Total stress of the atmosphere (TAUA).
  float stress_direction; ///< Direction of the stress (TAUADIR).
  float air_density;      ///< Air density (RHOAIR).
};

// --- Flx5Constants ----------------------------------------------------------
/**
 * @brief Physical constants of FLX5 (CONSTANTS of WW3).
 */
struct Flx5Constants {
  float kappa;         ///< von Karman constant (KAPPA).
  float gravity;       ///< Acceleration of gravity (GRAV).
  float air_viscosity; ///< Kinematic viscosity of air (NU_AIR).
};

// --- Flx5Result -------------------------------------------------------------
/**
 * @brief Friction velocity and drag of FLX5.
 */
struct Flx5Result {
  float friction_velocity; ///< Friction velocity (UST).
  float direction;         ///< Direction of the friction velocity (USTD).
  float roughness;         ///< Roughness length z0 (Z0).
  float drag;              ///< Drag coefficient (CD).
  float charnock;          ///< Charnock coefficient (CHARN).
};

// --- valid_wind_height ------------------------------------------------------
/**
 * @brief True if the height of the wind speed is 10 m, as required by FLX5
 * (within 0.01 m).
 * @param wind_height Height of the wind speed in m (ZWND).
 * @return The flag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] bool valid_wind_height(float wind_height) noexcept;

// --- compute_w3flx5 ---------------------------------------------------------
/**
 * @brief Friction velocity, drag, roughness length and Charnock coefficient
 * from the stress of an atmospheric model (W3FLX5).
 * @pre valid_wind_height(input.wind_height).
 * @param input Wind and stress of the atmospheric model.
 * @param constants Physical constants.
 * @return The friction velocity and drag.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] Flx5Result
compute_w3flx5(const Flx5Input &input, const Flx5Constants &constants) noexcept;

} // namespace ww4_flx5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_flx5::compute_w3flx5, bound in
 * w3flx5md.F90 as BIND(C, name="w3flx5_cpp").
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
 */
int w3flx5_cpp(float ZWND, float U10, float U10D, float TAUA, float TAUADIR,
               float RHOAIR, float KAPPA, float GRAV, float NU_AIR, float *UST,
               float *USTD, float *Z0, float *CD, float *CHARN) noexcept;

} // extern "C"

#endif // WW4_FLX5_WW3_H
