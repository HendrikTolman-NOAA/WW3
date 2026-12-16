/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file IC4_ww3.h
 * @brief Declarations of the empirical/parametric damping of waves by sea ice
 * (IC4) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3SIC4 of the WAVEWATCH III (WW3)
 * Fortran module w3sic4md.F90 for one spatial point, and its C-compatible
 * interface called from that module. The spectrum is the wave action density
 * spectrum N(k,theta), stored as a 1-D array in Fortran order. The methods,
 * the changes from the Fortran code, the possible bugs that are kept and the
 * references are described in IC4_ww3.cpp. The structures and the extern "C"
 * wrapper keep the WW3 Fortran names for easy cross-referencing with
 * w3sic4md.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3sic4md.F90
 * (W3SIC4) by C. Collins and E. Rogers, with contributions by E. Thomas.
 * @date Initial: 2026-12-15
 * @date Last update: 2026-12-15
 */

#pragma once

// System
#include <span>

// --- Ic4Settings ------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of IC4 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * IC4_SETTINGS in w3sic4md.F90. The member names are the WW3 Fortran names.
 */
struct Ic4Settings {
  int nk;     ///< Number of frequencies (NK).
  int nth;    ///< Number of directions (NTH).
  int method; ///< Method of IC4 (IC4PARS(1), IC4METHOD).
  int nic4;   ///< Number of steps of method 6 (NIC4).
  float fmin; ///< Frequency below which k_i is IC4_KIBK (IC4_FMIN, Hz).
  float kibk; ///< Background k_i for frequencies below fmin (IC4_KIBK).
  float tpi;  ///< 2 pi (TPI of CONSTANTS).
};

// --- Ic4Coefficients --------------------------------------------------------
/**
 * @brief Local ice coefficients of IC4 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * IC4_COEFS in w3sic4md.F90. coef1 to coef5 are the ice parameters ICEP1 to
 * ICEP5, coef6 to coef8 the mud parameters MUDD, MUDT and MUDV (ICECOEF1 to
 * ICECOEF8), zero if not an input field. given1 to given5 are nonzero if
 * ICEP1 to ICEP5 are input fields (INFLAGS2(-7) to INFLAGS2(-3)).
 */
struct Ic4Coefficients {
  int given1;  ///< ICEP1 is an input field.
  int given2;  ///< ICEP2 is an input field.
  int given3;  ///< ICEP3 is an input field.
  int given4;  ///< ICEP4 is an input field.
  int given5;  ///< ICEP5 is an input field.
  float coef1; ///< ICECOEF1 (ICEP1).
  float coef2; ///< ICECOEF2 (ICEP2).
  float coef3; ///< ICECOEF3 (ICEP3).
  float coef4; ///< ICECOEF4 (ICEP4).
  float coef5; ///< ICECOEF5 (ICEP5).
  float coef6; ///< ICECOEF6 (MUDD).
  float coef7; ///< ICECOEF7 (MUDT).
  float coef8; ///< ICECOEF8 (MUDV).
};

namespace ww4_ic4 {

/// Status of compute_w3sic4: ice parameters of method 5 or 6 missing
/// (EXTCDE code 201 of W3SIC4).
inline constexpr int kMissingParameters = 201;

// --- compute_w3sic4 ---------------------------------------------------------
/**
 * @brief Damping of waves by sea ice with empirical/parametric methods
 * (W3SIC4).
 * @pre action_density, source_term and diagonal_term have nth * nk values;
 * group_velocity, frequency and integration_factor have nk values;
 * step_ki and step_fc have nic4 >= 3 values; poly_coefficients has 5 values.
 * @param action_density Action density A(ith, ik).
 * @param group_velocity Group velocities CG.
 * @param frequency Radian frequencies SIG(1:NK).
 * @param integration_factor Integration factor DDEN.
 * @param step_ki Dissipation rates of method 6 (IC4_KI).
 * @param step_fc Frequency boundaries of method 6 (IC4_FC, Hz).
 * @param poly_coefficients Coefficients of methods 2, 8 and 9 (IC4_CN).
 * @param settings Dimensions, method and constants.
 * @param coefficients Local ice coefficients.
 * @param[out] source_term Source term S.
 * @param[out] diagonal_term Diagonal term D.
 * @return 0, or kMissingParameters (source term not computed).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-15
 * @date Last update: 2026-12-15
 */
[[nodiscard]] int compute_w3sic4(
    std::span<const float> action_density,
    std::span<const float> group_velocity, std::span<const float> frequency,
    std::span<const float> integration_factor, std::span<const float> step_ki,
    std::span<const float> step_fc, std::span<const float> poly_coefficients,
    const Ic4Settings &settings, const Ic4Coefficients &coefficients,
    std::span<float> source_term, std::span<float> diagonal_term);

} // namespace ww4_ic4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_ic4::compute_w3sic4, bound in w3sic4md.F90
 * as BIND(C, name="w3sic4_cpp").
 * @param A Action density (NTH * NK).
 * @param CG Group velocities (NK).
 * @param SIG Radian frequencies (NK).
 * @param DDEN Integration factor (NK).
 * @param KI Dissipation rates of method 6 (NIC4).
 * @param FC Frequency boundaries of method 6 (NIC4).
 * @param CN Coefficients of methods 2, 8 and 9 (5).
 * @param SETTINGS Dimensions, method and constants (IC4_SETTINGS).
 * @param COEFS Local ice coefficients (IC4_COEFS).
 * @param[out] S Source term (NTH * NK).
 * @param[out] D Diagonal term (NTH * NK).
 * @return 0, 201 if the ice parameters of method 5 or 6 are missing, or 1 if
 * the work arrays could not be allocated.
 */
int w3sic4_cpp(const float *A, const float *CG, const float *SIG,
               const float *DDEN, const float *KI, const float *FC,
               const float *CN, const Ic4Settings *SETTINGS,
               const Ic4Coefficients *COEFS, float *S, float *D) noexcept;

} // extern "C"
