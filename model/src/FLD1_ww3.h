/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLD1_ww3.h
 * @brief Declarations of the diagnostic wind stress of Reichl et al. (2014)
 * (FLD1) and its helper routines for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3FLD1 and of the routines
 * SIG2WN, WND2Z0M, WND2SAT and APPENDTAIL of the WAVEWATCH III (WW3)
 * Fortran module w3fld1md.F90 for one spatial point, and their
 * C-compatible interfaces called from that module. The helper routines are
 * also used by FLD2 (w3fld2md.F90). The spectrum is the wave action density
 * spectrum N(k,theta), stored as a 1-D array in Fortran order. The method,
 * the changes from the Fortran code, the possible bugs that are kept and the
 * references are described in FLD1_ww3.cpp. The structures and the extern
 * "C" wrappers keep the WW3 Fortran names for easy cross-referencing with
 * w3fld1md.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3fld1md.F90
 * (W3FLD1, SIG2WN, WND2Z0M, WND2SAT, APPENDTAIL) by B. G. Reichl, with
 * contributions by J. Meixner and X. Chen.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */

#pragma once

// System
#include <span>

// --- Fld1Grid ---------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of FLD1 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * FLD1_GRID in w3fld1md.F90. The member names are the WW3 Fortran names.
 */
struct Fld1Grid {
  int nk;            ///< Number of wavenumbers (NK).
  int nth;           ///< Number of directions (NTH).
  int tail_choice;   ///< Method of the tail level (Tail_Choice).
  float xfr;         ///< Frequency increment factor (XFR).
  float dth;         ///< Directional increment in rad (DTH).
  float tail_level;  ///< Constant tail level (Tail_Level).
  float tail_ratio1; ///< Start of the tail transition (f / fpi).
  float tail_ratio2; ///< End of the tail transition (f / fpi).
  float grav;        ///< Acceleration of gravity (GRAV of CONSTANTS).
  float dwat;        ///< Density of water (DWAT of CONSTANTS).
  float tpi;         ///< 2 pi (TPI of CONSTANTS).
  float pi;          ///< pi (PI of CONSTANTS).
  float kappa;       ///< von Karman constant (KAPPA of CONSTANTS).
};

// --- Fld1Input --------------------------------------------------------------
/**
 * @brief Peak frequency, wind, height, depth and air density of FLD1 (C
 * layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * FLD1_IN in w3fld1md.F90.
 */
struct Fld1Input {
  float fpi;   ///< Peak input frequency in Hz (FPI).
  float wndx;  ///< Wind, x component (WNDX).
  float wndy;  ///< Wind, y component (WNDY).
  float zwnd;  ///< Height of the wind in m (ZWND).
  float depth; ///< Water depth (DEPTH).
  float dair;  ///< Air density (DAIR).
};

// --- Fld1Output -------------------------------------------------------------
/**
 * @brief Results of FLD1 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * FLD1_OUT in w3fld1md.F90. The status is a sum of the flags
 * ww4_fld1::kNotConverged, ww4_fld1::kBulkStress and ww4_fld1::kGridTooSmall,
 * for the messages that the Fortran code writes.
 */
struct Fld1Output {
  int status;   ///< Sum of the status flags.
  float ust;    ///< Friction velocity (UST).
  float ustd;   ///< Direction of the friction velocity (USTD).
  float z0;     ///< Roughness length (Z0).
  float taunux; ///< Viscous stress, x component (TAUNUX).
  float tauny;  ///< Viscous stress, y component (TAUNUY).
  float charn;  ///< Charnock parameter (CHARN).
};

namespace ww4_fld1 {

/// Status flag: the iteration did not converge ("W3FLD1 not converged").
inline constexpr int kNotConverged = 1;
/// Status flag: the bulk stress is used ("W3FLD1 failed, will output bulk").
inline constexpr int kBulkStress = 2;
/// Status flag: the extended spectrum has less than 6 wavenumbers; no result.
inline constexpr int kGridTooSmall = 4;

// --- compute_sig2wn ---------------------------------------------------------
/**
 * @brief Wavenumber of a radian frequency at a depth (SIG2WN).
 * @param sig Radian frequency (rad/s).
 * @param depth Water depth.
 * @param grav Acceleration of gravity.
 * @return The wavenumber.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
[[nodiscard]] float compute_sig2wn(float sig, float depth, float grav) noexcept;

// --- compute_wnd2z0m --------------------------------------------------------
/**
 * @brief Bulk roughness length of the 10 m wind of the HWRF (WND2Z0M).
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The roughness length z0 (m).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
[[nodiscard]] float compute_wnd2z0m(float wind_10m) noexcept;

// --- compute_wnd2sat --------------------------------------------------------
/**
 * @brief Saturation level of the tail from the 10 m wind (WND2SAT of FLD1).
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The 1-D saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
[[nodiscard]] float compute_wnd2sat(float wind_10m) noexcept;

// --- TailIndices ------------------------------------------------------------
/**
 * @brief Wavenumber indices of the tail transitions (KA1, KA2, KA3).
 * @details One-based indices, as in the Fortran code.
 */
struct TailIndices {
  int ka1; ///< Start of the first transition (1.25 fpi by default).
  int ka2; ///< End of the first transition (3 fpi by default).
  int ka3; ///< End of the directional transition.
};

// --- compute_appendtail -----------------------------------------------------
/**
 * @brief Sets the tail of the spectrum for the stress calculation
 * (APPENDTAIL).
 * @pre inspc has nkt * nth values, as INSPC(NKT, NTH) in Fortran order;
 * wavenumber has nkt values; 1 < ka1 < ka2 < ka3 <= nkt.
 * @param[in,out] inspc The variance spectrum E(k,theta).
 * @param wavenumber Wavenumbers of the extended spectrum (WN2).
 * @param nkt Number of wavenumbers of the extended spectrum.
 * @param indices Indices of the transitions.
 * @param wind_direction Direction of the wind (WNDDIR) in rad.
 * @param saturation Saturation level of the tail (SAT).
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH) in rad.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
void compute_appendtail(std::span<float> inspc,
                        std::span<const float> wavenumber, int nkt,
                        const TailIndices &indices, float wind_direction,
                        float saturation, const Fld1Grid &grid,
                        std::span<const float> direction);

// --- compute_w3fld1 ---------------------------------------------------------
/**
 * @brief Diagnostic wind stress from the wave spectrum (W3FLD1).
 * @param action_density Action density A(ith, ik) (size nk * nth).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param direction Directions TH(1:NTH) in rad.
 * @param grid Settings and constants.
 * @param input Peak frequency, wind, height, depth and air density.
 * @return The friction velocity and direction, the roughness length, the
 * viscous stress, the Charnock parameter and the status.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
[[nodiscard]] Fld1Output compute_w3fld1(std::span<const float> action_density,
                                        std::span<const float> frequency,
                                        std::span<const float> direction,
                                        const Fld1Grid &grid,
                                        const Fld1Input &input);

} // namespace ww4_fld1

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_fld1::compute_w3fld1, bound in
 * w3fld1md.F90 as BIND(C, name="w3fld1_cpp").
 * @param ASPC Action density (NK * NTH).
 * @param SIG Radian frequencies (NK).
 * @param TH Directions (NTH).
 * @param GRID Settings and constants (FLD1_GRID).
 * @param INPUT Peak frequency, wind, height, depth and air density (FLD1_IN).
 * @param[out] OUT Results and status (FLD1_OUT).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3fld1_cpp(const float *ASPC, const float *SIG, const float *TH,
               const Fld1Grid *GRID, const Fld1Input *INPUT,
               Fld1Output *OUT) noexcept;

/**
 * @brief Fortran interface to ww4_fld1::compute_sig2wn, bound in
 * w3fld1md.F90 as BIND(C, name="sig2wn_cpp").
 * @param SIG Radian frequency.
 * @param DEPTH Water depth.
 * @param GRAV Acceleration of gravity.
 * @return The wavenumber.
 */
float sig2wn_cpp(float SIG, float DEPTH, float GRAV) noexcept;

/**
 * @brief Fortran interface to ww4_fld1::compute_wnd2z0m, bound in
 * w3fld1md.F90 as BIND(C, name="wnd2z0m_cpp").
 * @param W10M Wind speed at 10 m.
 * @return The roughness length.
 */
float wnd2z0m_cpp(float W10M) noexcept;

/**
 * @brief Fortran interface to ww4_fld1::compute_wnd2sat, bound in
 * w3fld1md.F90 as BIND(C, name="wnd2sat_cpp").
 * @param WND10 Wind speed at 10 m.
 * @return The saturation level.
 */
float wnd2sat_cpp(float WND10) noexcept;

/**
 * @brief Fortran interface to ww4_fld1::compute_appendtail, bound in
 * w3fld1md.F90 as BIND(C, name="appendtail_cpp").
 * @param[in,out] INSPC Variance spectrum INSPC(NKT, NTH).
 * @param WN2 Wavenumbers (NKT).
 * @param NKT Number of wavenumbers.
 * @param KA1 First index of the transitions.
 * @param KA2 Second index of the transitions.
 * @param KA3 Third index of the transitions.
 * @param WNDDIR Wind direction.
 * @param SAT Saturation level.
 * @param GRID Settings and constants (FLD1_GRID; only NTH, DTH, TPI and PI).
 * @param TH Directions (NTH).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int appendtail_cpp(float *INSPC, const float *WN2, int NKT, int KA1, int KA2,
                   int KA3, float WNDDIR, float SAT, const Fld1Grid *GRID,
                   const float *TH) noexcept;

} // extern "C"
