/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file DB2_ww3.h
 * @brief Declarations of the single-point Thornton-Guza type depth-induced
 * breaking (DB2) source term routine for WAVEWATCH IV (WW4).
 * @details Declares the C++20 DB2 routine for the depth-induced breaking source
 * term for one spatial point, and its C-compatible interface for the WAVEWATCH
 * III (WW3) Fortran code. The spectra are wave action density spectra
 * N(k,theta), stored as 1-D arrays in Fortran order. The method, the sign of
 * the source term, the spectrum layout and the references are described in
 * DB2_ww3.cpp. The ww4_db2 routine uses descriptive variable names. The extern
 * "C" wrapper uses the WW3 Fortran names (A, CG, DEPTH, EMEAN, FMEAN, S, D,
 * ...).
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
 * @author Code Heritage: Converted and adapted from the IWB = 2 option of
 * WAVEWATCH III (WW3) w3sdb1md.F90 (W3SDB1) by J. H. G. M. Alves and Hendrik
 * L. Tolman, with contributions by A. Roland.
 * @date Initial: 2026-11-20
 * @date Last update: 2026-12-03
 */

#ifndef WW4_DB2_WW3_H
#define WW4_DB2_WW3_H

// System
#include <cstddef>
#include <optional>
#include <span>

namespace ww4_db2 {

// --- compute_w3sdb2 ---------------------------------------------------------
/**
 * @brief Computes the DB2 Thornton-Guza type depth-induced breaking source
 * term (W3SDB1 option IWB = 2).
 * @details Source term S_db = D_db N with
 * D_db = alpha (sqrt(pi) / 16) f_m H_rms^3 / (d E), see DB2_ww3.cpp for
 * the sign. If the mean wave energy is zero, nothing is computed and the output
 * arrays are not changed.
 * @param[in] action_density Action density spectrum N(k,theta) as 1-D array
 * (size nspec = nth * nk), see DB2_ww3.cpp.
 * @param[in] group_velocity Group velocity c_g of each frequency band (size
 * nk).
 * @param[in] depth Mean water depth d.
 * @param[in] mean_energy Mean wave energy E_m (EMEAN).
 * @param[in] mean_frequency Mean frequency f_m in Hz (FMEAN).
 * @param[out] source_term Depth-induced breaking source term S_db as 1-D array
 * (size nspec).
 * @param[out] diagonal_term Diagonal term D_db of the source term derivative
 * as 1-D array (size nspec).
 * @param[in] num_directions Number of directions nth.
 * @param[in] integration_factor Factor DDEN = d_sigma d_theta sigma of each
 * frequency band for the energy integral (size nk).
 * @param[in] proportionality_constant Proportionality constant alpha (SDBC1).
 * @return Empty if the mean wave energy is zero (outputs not changed),
 * otherwise true if waves are breaking (LBREAK).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-20
 * @date Last update: 2026-11-20
 */
[[nodiscard]] std::optional<bool>
compute_w3sdb2(std::span<const float> action_density,
               std::span<const float> group_velocity, float depth,
               float mean_energy, float mean_frequency,
               std::span<float> source_term, std::span<float> diagonal_term,
               std::size_t num_directions,
               std::span<const float> integration_factor,
               float proportionality_constant) noexcept;

} // namespace ww4_db2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3sdb2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_db2::compute_w3sdb2.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_db2::compute_w3sdb2. For binding as BIND(C, name="w3sdb2_cpp").
 * @param[in] A Action density spectrum as 1-D array (size nth * nk).
 * @param[in] CG Group velocities (size nk).
 * @param[in] depth Mean water depth.
 * @param[in] emean Mean wave energy.
 * @param[in] fmean Mean frequency (Hz).
 * @param[out] S Depth-induced breaking source term as 1-D array (size
 * nth * nk).
 * @param[out] D Diagonal term of the derivative as 1-D array (size nth * nk).
 * @param[in] nth Number of directions.
 * @param[in] nk Number of wavenumbers.
 * @param[in] dden Integration factor DDEN (size nk).
 * @param[in] sdbc1 Proportionality constant (SDBC1).
 * @return -1 if nothing was computed (S, D and LBREAK not changed), 1 if waves
 * are breaking, 0 otherwise.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-20
 * @date Last update: 2026-11-20
 */
int w3sdb2_cpp(const float *A, const float *CG, float depth, float emean,
               float fmean, float *S, float *D, int nth, int nk,
               const float *dden, float sdbc1) noexcept;

} // extern "C"

#endif // WW4_DB2_WW3_H
