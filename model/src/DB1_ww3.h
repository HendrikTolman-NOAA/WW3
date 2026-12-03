/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file DB1_ww3.h
 * @brief Declarations of the single-point Battjes-Janssen depth-induced
 * breaking (DB1) source term routine for WAVEWATCH IV (WW4).
 * @details Declares the C++20 DB1 routine for the depth-induced breaking source
 * term (W3SDB1) for one spatial point, and its C-compatible interface called
 * from the WAVEWATCH III (WW3) Fortran module w3sdb1md.F90. The spectra are
 * wave action density spectra N(k,theta), stored as 1-D arrays in Fortran
 * order. The method, the differences from the WW3 code, the spectrum layout and
 * the references are described in DB1_ww3.cpp. The ww4_db1 routine uses
 * descriptive variable names. The extern "C" wrapper keeps the WW3 Fortran
 * names (A, DEPTH, EMEAN, FMEAN, WNMEAN, S, D, ...) for easy cross-referencing
 * with w3sdb1md.F90.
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
 * w3sdb1md.F90 (W3SDB1) by J. H. G. M. Alves and Hendrik L. Tolman, with
 * contributions by A. Roland.
 * @date Initial: 2026-11-19
 * @date Last update: 2026-12-03
 */

#ifndef WW4_DB1_WW3_H
#define WW4_DB1_WW3_H

// System
#include <optional>
#include <span>

namespace ww4_db1 {

// --- compute_w3sdb1 ---------------------------------------------------------
/**
 * @brief Computes the DB1 Battjes-Janssen depth-induced breaking source term
 * (W3SDB1).
 * @details Source term S_db = D_db N with a diagonal term D_db that is the same
 * for all spectral components, see DB1_ww3.cpp. If the mean wave energy
 * is zero, nothing is computed and the output arrays are not changed.
 * @param[in] action_density Action density spectrum N(k,theta) as 1-D array
 * (size nspec = nth * nk), see DB1_ww3.cpp.
 * @param[in] depth Mean water depth d.
 * @param[in] mean_energy Total wave energy E (EMEAN).
 * @param[in] mean_frequency Mean frequency f_m in Hz (FMEAN).
 * @param[in] mean_wavenumber Mean wavenumber k_m (WNMEAN).
 * @param[out] source_term Depth-induced breaking source term S_db as 1-D array
 * (size nspec).
 * @param[out] diagonal_term Diagonal term D_db of the source term derivative
 * as 1-D array (size nspec).
 * @param[in] proportionality_constant Proportionality constant alpha (SDBC1).
 * @param[in] breaker_index Breaker index gamma, ratio H_max / d (SDBC2).
 * @param[in] depth_only Use the McCowan-type limit H_max = gamma d (FDONLY).
 * @return Empty if the mean wave energy is zero (outputs not changed),
 * otherwise true if waves are breaking (LBREAK).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-19
 * @date Last update: 2026-11-20
 */
[[nodiscard]] std::optional<bool>
compute_w3sdb1(std::span<const float> action_density, float depth,
               float mean_energy, float mean_frequency, float mean_wavenumber,
               std::span<float> source_term, std::span<float> diagonal_term,
               float proportionality_constant, float breaker_index,
               bool depth_only) noexcept;

} // namespace ww4_db1

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3sdb1_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_db1::compute_w3sdb1.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_db1::compute_w3sdb1. Bound in w3sdb1md.F90 as
 * BIND(C, name="w3sdb1_cpp").
 * @param[in] A Action density spectrum as 1-D array (size nspec).
 * @param[in] depth Mean water depth.
 * @param[in] emean Total wave energy.
 * @param[in] fmean Mean frequency (Hz).
 * @param[in] wnmean Mean wavenumber.
 * @param[out] S Depth-induced breaking source term as 1-D array (size nspec).
 * @param[out] D Diagonal term of the derivative as 1-D array (size nspec).
 * @param[in] nspec Number of spectral components nth * nk.
 * @param[in] sdbc1 Proportionality constant (SDBC1).
 * @param[in] sdbc2 Breaker index, ratio H_max / d (SDBC2).
 * @param[in] fdonly 1 for the depth-only (McCowan-type) limit, 0 for the
 * Miche-type limit (FDONLY).
 * @return -1 if nothing was computed (S, D and LBREAK not changed), 1 if waves
 * are breaking, 0 otherwise.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-19
 * @date Last update: 2026-11-20
 */
int w3sdb1_cpp(const float *A, float depth, float emean, float fmean,
               float wnmean, float *S, float *D, int nspec, float sdbc1,
               float sdbc2, int fdonly) noexcept;

} // extern "C"

#endif // WW4_DB1_WW3_H
