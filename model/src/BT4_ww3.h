/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file BT4_ww3.h
 * @brief Declarations of the single-point SHOWEX movable-bed bottom friction
 * (BT4) source term routines for WAVEWATCH IV (WW4).
 * @details Declares the C++20 BT4 routines for the SHOWEX bottom friction
 * source term (W3SBT4) for one spatial point and for its initialization
 * (TABU_ERF, called from INSBT4), and their C-compatible interfaces called from
 * the WAVEWATCH III (WW3) Fortran module w3sbt4md.F90. The spectra are wave
 * action density spectra N(k,theta), stored as 1-D arrays in Fortran order. The
 * method, the sub-grid depth treatment, the other outputs, the spectrum layout,
 * the possible bugs that are kept and the references are described in
 * BT4_ww3.cpp. The ww4_bt4 routines use descriptive variable names. The extern
 * "C" wrappers keep the WW3 Fortran names (A, CG, WN, DEPTH, D50, PSIC, TAUBBL,
 * BEDFORM, S, D, ...) for easy cross-referencing with w3sbt4md.F90.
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
 * @author Code Heritage: Converted and adapted from WAVEWATCH III (WW3)
 * w3sbt4md.F90 (W3SBT4, INSBT4 and TABU_ERF) by F. Ardhuin and J. Lepesqueur.
 * @date Initial: 2026-11-24
 * @date Last update: 2026-12-03
 */

#ifndef WW4_BT4_WW3_H
#define WW4_BT4_WW3_H

// System
#include <cstddef>
#include <span>

namespace ww4_bt4 {

// --- compute_tabu_erf -------------------------------------------------------
/**
 * @brief Tabulates the function (1 + erf(x)) / 2 used in the sub-grid
 * treatment (TABU_ERF).
 * @details The table has equally spaced values of x from -x_max to x_max,
 * see BT4_ww3.cpp.
 * @param[out] erf_table Tabulated values (size n + 1 for n intervals,
 * ERFTABLE(0:SIZEERFTABLE)).
 * @param[in] max_stdev Range x_max of the table (XERFMAX).
 * @return The spacing of the table in x (DELXERF).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
[[nodiscard]] float compute_tabu_erf(std::span<float> erf_table,
                                     float max_stdev) noexcept;

// --- compute_w3sbt4 ---------------------------------------------------------
/**
 * @brief Computes the BT4 SHOWEX bottom friction source term (W3SBT4).
 * @details Movable-bed bottom friction with ripple, sheet flow and relict
 * roughness and a sub-grid treatment of the depth, see BT4_ww3.cpp.
 * @param[in] action_density Action density spectrum N(k,theta) as 1-D array
 * (size nspec = nth * nk), see BT4_ww3.cpp.
 * @param[in] group_velocity Group velocity c_g of each frequency band (size
 * nk).
 * @param[in] wavenumber Wavenumber k of each frequency band (size nk).
 * @param[in] depth Mean water depth d.
 * @param[in] grain_size Median grain size D_50 (D50).
 * @param[in] critical_shields Critical Shields number psi_c (PSIC).
 * @param[out] bottom_stress Momentum flux to the bottom boundary layer
 * (TAUBBL, size 2).
 * @param[out] bedform Bedform roughness and ripple wavelength components
 * (BEDFORM, size 3).
 * @param[out] source_term Bottom friction source term S_bt as 1-D array (size
 * nspec).
 * @param[out] diagonal_term Diagonal term of the source term derivative as 1-D
 * array (size nspec).
 * @param[in] num_directions Number of directions nth.
 * @param[in] radian_frequency Radian frequency sigma of each frequency band
 * (size nk).
 * @param[in] integration_factor Factor DDEN = d_sigma d_theta sigma of each
 * frequency band (size nk).
 * @param[in] cos_table WW3 array ECOS, cosines of the directions in the first
 * nth elements (size nspec), see BT4_ww3.cpp.
 * @param[in] sin_table WW3 array ESIN, sines of the directions in the first nth
 * elements (size nspec).
 * @param[in] parameters Empirical coefficients SBTCX(1:7): A_1, A_2, A_3, A_4,
 * sigma_d, A_5, A_6 (size 7).
 * @param[in] friction_table Friction factor table FWTABLE(0:SIZEFWTABLE).
 * @param[in] friction_log_min Lower limit of log10(a_b / k_N) in the friction
 * factor table (ABMIN).
 * @param[in] friction_log_step Step of log10(a_b / k_N) in the friction factor
 * table (DELAB).
 * @param[in] erf_table Table of (1 + erf(x)) / 2 (ERFTABLE(0:SIZEERFTABLE)).
 * @param[in] erf_max Range x_max of the erf table (XERFMAX).
 * @param[in] erf_step Spacing of the erf table (DELXERF).
 * @param[in] gravity Acceleration of gravity g.
 * @param[in] sediment_gravity Specific gravity s of the sediment (SED_SG).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
void compute_w3sbt4(
    std::span<const float> action_density,
    std::span<const float> group_velocity, std::span<const float> wavenumber,
    float depth, float grain_size, float critical_shields,
    std::span<float> bottom_stress, std::span<float> bedform,
    std::span<float> source_term, std::span<float> diagonal_term,
    std::size_t num_directions, std::span<const float> radian_frequency,
    std::span<const float> integration_factor, std::span<const float> cos_table,
    std::span<const float> sin_table, std::span<const float> parameters,
    std::span<const float> friction_table, float friction_log_min,
    float friction_log_step, std::span<const float> erf_table, float erf_max,
    float erf_step, float gravity, float sediment_gravity) noexcept;

} // namespace ww4_bt4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- tabu_erf_cpp -----------------------------------------------------------
/**
 * @brief Fortran interface to ww4_bt4::compute_tabu_erf.
 * @details Bound in w3sbt4md.F90 as BIND(C, name="tabu_erf_cpp").
 * @param[out] erftable Tabulated values ERFTABLE(0:sizeerftable) (size
 * sizeerftable + 1).
 * @param[in] sizeerftable Number of intervals of the table (SIZEERFTABLE).
 * @param[in] xerfmax Range of the table (XERFMAX).
 * @return The spacing of the table (DELXERF).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
float tabu_erf_cpp(float *erftable, int sizeerftable, float xerfmax) noexcept;

// --- w3sbt4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_bt4::compute_w3sbt4.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_bt4::compute_w3sbt4. Bound in w3sbt4md.F90 as
 * BIND(C, name="w3sbt4_cpp").
 * @param[in] A Action density spectrum as 1-D array (size nth * nk).
 * @param[in] CG Group velocities (size nk).
 * @param[in] WN Wavenumbers (size nk).
 * @param[in] depth Water depth.
 * @param[in] d50 Median grain size.
 * @param[in] psic Critical Shields number.
 * @param[out] TAUBBL Momentum flux to the bottom boundary layer (size 2).
 * @param[out] BEDFORM Bedform parameters (size 3).
 * @param[out] S Bottom friction source term (size nth * nk).
 * @param[out] D Diagonal term of the derivative (size nth * nk).
 * @param[in] nth Number of directions.
 * @param[in] nk Number of wavenumbers.
 * @param[in] sig Radian frequencies (size nk).
 * @param[in] dden Integration factor DDEN (size nk).
 * @param[in] ecos Array ECOS (size nth * nk).
 * @param[in] esin Array ESIN (size nth * nk).
 * @param[in] sbtcx Coefficients SBTCX(1:7) (size 7).
 * @param[in] fwtable Friction factor table (size sizefwtable + 1).
 * @param[in] sizefwtable Number of intervals of the friction factor table.
 * @param[in] abmin Lower limit of the friction factor table (ABMIN).
 * @param[in] delab Step of the friction factor table (DELAB).
 * @param[in] erftable Erf table (size sizeerftable + 1).
 * @param[in] sizeerftable Number of intervals of the erf table.
 * @param[in] xerfmax Range of the erf table (XERFMAX).
 * @param[in] delxerf Spacing of the erf table (DELXERF).
 * @param[in] grav Acceleration of gravity.
 * @param[in] sed_sg Specific gravity of the sediment (SED_SG).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
void w3sbt4_cpp(const float *A, const float *CG, const float *WN, float depth,
                float d50, float psic, float *TAUBBL, float *BEDFORM, float *S,
                float *D, int nth, int nk, const float *sig, const float *dden,
                const float *ecos, const float *esin, const float *sbtcx,
                const float *fwtable, int sizefwtable, float abmin, float delab,
                const float *erftable, int sizeerftable, float xerfmax,
                float delxerf, float grav, float sed_sg) noexcept;

} // extern "C"

#endif // WW4_BT4_WW3_H
