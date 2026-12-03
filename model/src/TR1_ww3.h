/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file TR1_ww3.h
 * @brief Declarations of the single-point Lumped Triad Approximation (TR1)
 * triad interaction source term routine for WAVEWATCH IV (WW4).
 * @details Declares the C++20 TR1 routine for the triad nonlinear interaction
 * source term (W3STR1) for one spatial point, and its C-compatible interface
 * called from the WAVEWATCH III (WW3) Fortran module w3str1md.F90. The spectra
 * are wave action density spectra N(k,theta), stored as 1-D arrays in Fortran
 * order. The method (LTA), the limits on the Ursell number, the spectrum layout
 * and the references are described in TR1_ww3.cpp. The ww4_tr1 routine uses
 * descriptive variable names. The extern "C" wrapper keeps the WW3 Fortran
 * names (A, CG, WN, DEPTH, S, D, ...) for easy cross-referencing with
 * w3str1md.F90.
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
 * w3str1md.F90 (W3STR1) by A. J. van der Westhuysen, with contributions by A.
 * Roland, based on the SWAN code by M. Zijlema.
 * @date Initial: 2026-11-24
 * @date Last update: 2026-12-03
 */

#ifndef WW4_TR1_WW3_H
#define WW4_TR1_WW3_H

// System
#include <cstddef>
#include <span>

namespace ww4_tr1 {

// --- compute_w3str1 ---------------------------------------------------------
/**
 * @brief Computes the TR1 Lumped Triad Approximation source term (W3STR1).
 * @details Self-sum triad interactions of Eldeberky (1996) per direction, see
 * file description. If the spectrum is zero, nothing is computed and the
 * output arrays are not changed. The highest wavenumber band of the outputs is
 * never set.
 * @param[in] action_density Action density spectrum N(k,theta) as 1-D array
 * (size nspec = nth * nk), see TR1_ww3.cpp.
 * @param[in] group_velocity Group velocity c_g of each frequency band (size
 * nk).
 * @param[in] wavenumber Wavenumber k of each frequency band (size nk).
 * @param[in] depth Mean water depth d.
 * @param[in,out] source_term Triad source term S in action density form as
 * 1-D array (size nspec).
 * @param[in,out] diagonal_term Diagonal term D of the source term derivative
 * as 1-D array (size nspec).
 * @param[in] num_directions Number of directions nth.
 * @param[in] radian_frequency Radian frequency sigma of each frequency band
 * (size nk).
 * @param[in] integration_factor Factor DDEN = d_sigma d_theta sigma of each
 * frequency band for the spectral integrals (size nk).
 * @param[in] tail_energy_factor Tail factor for the energy integral (FTE).
 * @param[in] tail_frequency_factor Tail factor for the first moment (FTF).
 * @param[in] gravity Acceleration of gravity g.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
void compute_w3str1(std::span<const float> action_density,
                    std::span<const float> group_velocity,
                    std::span<const float> wavenumber, float depth,
                    std::span<float> source_term,
                    std::span<float> diagonal_term, std::size_t num_directions,
                    std::span<const float> radian_frequency,
                    std::span<const float> integration_factor,
                    float tail_energy_factor, float tail_frequency_factor,
                    float gravity) noexcept;

} // namespace ww4_tr1

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3str1_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_tr1::compute_w3str1.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_tr1::compute_w3str1. Bound in w3str1md.F90 as
 * BIND(C, name="w3str1_cpp").
 * @param[in] A Action density spectrum as 1-D array (size nth * nk).
 * @param[in] CG Group velocities (size nk).
 * @param[in] WN Wavenumbers (size nk).
 * @param[in] depth Mean water depth.
 * @param[in,out] S Triad source term as 1-D array (size nth * nk).
 * @param[in,out] D Diagonal term of the derivative as 1-D array (size
 * nth * nk).
 * @param[in] nth Number of directions.
 * @param[in] nk Number of wavenumbers.
 * @param[in] sig Radian frequencies (size nk).
 * @param[in] dden Integration factor DDEN (size nk).
 * @param[in] fte Tail factor for the energy integral (FTE).
 * @param[in] ftf Tail factor for the first moment (FTF).
 * @param[in] grav Acceleration of gravity.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-24
 * @date Last update: 2026-11-24
 */
void w3str1_cpp(const float *A, const float *CG, const float *WN, float depth,
                float *S, float *D, int nth, int nk, const float *sig,
                const float *dden, float fte, float ftf, float grav) noexcept;

} // extern "C"

#endif // WW4_TR1_WW3_H
