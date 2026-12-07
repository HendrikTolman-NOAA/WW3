/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST6_ww3.h
 * @brief Declarations of the single-point BYDB (ST6) source term routines for
 * WAVEWATCH IV (WW4).
 * @details Declares the C++20 versions of the ST6 mean parameters W3SPR6 and
 * the dissipation W3SDS6 of the WAVEWATCH III (WW3) Fortran module
 * w3src6md.F90, and of the swell dissipation W3SWL6 of w3swldmd.F90, for one
 * spatial point, and their C-compatible interfaces called from these
 * modules. The wind input W3SIN6 follows in a later stage. The spectra are
 * wave action density spectra N(k,theta), stored as 1-D arrays in Fortran
 * order. The method, the changes from the Fortran code, the possible bugs
 * that are kept and the references are described in ST6_ww3.cpp. The
 * structures and the extern "C" wrappers keep the WW3 Fortran names for easy
 * cross-referencing with the Fortran code.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src6md.F90
 * (W3SPR6, W3SDS6) by S. Zieger and Q. Liu, and w3swldmd.F90 (W3SWL6) by
 * H. L. Tolman and S. Zieger.
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */

#ifndef WW4_ST6_WW3_H
#define WW4_ST6_WW3_H

// System
#include <span>

// --- St6Grid ----------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the ST6 source terms (C
 * layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST6_GRID in w3src6md.F90. The member names are the WW3 Fortran names.
 */
struct St6Grid {
  int nk;        ///< Number of wavenumbers (NK).
  int nth;       ///< Number of directions (NTH).
  int nspec;     ///< Number of spectral bins (NSPEC).
  int sds6p1;    ///< Power of the inherent breaking (SDS6P1).
  int sds6p2;    ///< Power of the forced dissipation (SDS6P2).
  int sds6et;    ///< 1 to normalise by the threshold density (SDS6ET).
  int swl6cstb1; ///< 1 for a constant swell coefficient (SWL6CSTB1).
  float dth;     ///< Directional increment in rad (DTH).
  float xfr;     ///< Frequency increment factor (XFR).
  float fte;     ///< Tail factor of the energy (FTE).
  float ftf;     ///< Tail factor of the mean frequency (FTF).
  float ftwn;    ///< Tail factor of the mean wavenumber (FTWN).
  float sds6a1;  ///< Coefficient of the inherent breaking (SDS6A1).
  float sds6a2;  ///< Coefficient of the forced dissipation (SDS6A2).
  float swl6b1;  ///< Coefficient of the swell dissipation (SWL6B1).
  float tpi;     ///< 2 pi (TPI of CONSTANTS).
  float tpiinv;  ///< 1 / (2 pi) (TPIINV of CONSTANTS).
};

// --- St6MeanParameters ------------------------------------------------------
/**
 * @brief Results of W3SPR6 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST6_MEAN in w3src6md.F90.
 */
struct St6MeanParameters {
  float emean;  ///< Total energy (EMEAN).
  float fmean;  ///< Mean frequency (FMEAN).
  float wnmean; ///< Mean wavenumber (WNMEAN).
  float amax;   ///< Maximum of the action density (AMAX).
  float fp;     ///< Peak frequency in Hz (FP).
};

namespace ww4_st6 {

// --- St6Bins ----------------------------------------------------------------
/**
 * @brief Frequencies and bandwidths of the spectral grid.
 */
struct St6Bins {
  std::span<const float> sig;  ///< Radian frequencies SIG(1:NK).
  std::span<const float> sig2; ///< Radian frequency of each bin (SIG2).
  std::span<const float> dden; ///< Integration factors DDEN(1:NK).
  std::span<const float> dsii; ///< Frequency bandwidths DSII(1:NK).
};

// --- compute_w3spr6 ---------------------------------------------------------
/**
 * @brief Mean wave parameters for ST6 (W3SPR6).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and bandwidths (sig, dden, dsii).
 * @return The mean parameters.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
St6MeanParameters compute_w3spr6(std::span<const float> action_density,
                                 std::span<const float> group_velocity,
                                 std::span<const float> wavenumber,
                                 const St6Grid &grid, const St6Bins &bins);

// --- compute_w3sds6 ---------------------------------------------------------
/**
 * @brief ST6 dissipation for one spatial point (W3SDS6).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and bandwidths (sig2, dsii).
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
void compute_w3sds6(std::span<const float> action_density,
                    std::span<const float> group_velocity,
                    std::span<const float> wavenumber, const St6Grid &grid,
                    const St6Bins &bins, std::span<float> source_term,
                    std::span<float> diagonal_term);

// --- compute_w3swl6 ---------------------------------------------------------
/**
 * @brief ST6 swell dissipation for one spatial point (W3SWL6).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param grid Settings and constants.
 * @param bins Frequencies and integration factors (sig, dden).
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
void compute_w3swl6(std::span<const float> action_density,
                    std::span<const float> group_velocity,
                    std::span<const float> wavenumber, const St6Grid &grid,
                    const St6Bins &bins, std::span<float> source_term,
                    std::span<float> diagonal_term);

} // namespace ww4_st6

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_st6::compute_w3spr6, bound in
 * w3src6md.F90 as BIND(C, name="w3spr6_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param DSII Frequency bandwidths DSII(1:NK).
 * @param[out] MEAN Results (ST6_MEAN).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3spr6_cpp(const float *A, const float *CG, const float *WN,
               const St6Grid *GRID, const float *SIG, const float *DDEN,
               const float *DSII, St6MeanParameters *MEAN) noexcept;

/**
 * @brief Fortran interface to ww4_st6::compute_w3sds6, bound in
 * w3src6md.F90 as BIND(C, name="w3sds6_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DSII Frequency bandwidths DSII(1:NK).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3sds6_cpp(const float *A, const float *CG, const float *WN,
               const St6Grid *GRID, const float *SIG2, const float *DSII,
               float *S, float *D) noexcept;

/**
 * @brief Fortran interface to ww4_st6::compute_w3swl6, bound in
 * w3swldmd.F90 as BIND(C, name="w3swl6_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param GRID Settings and constants (ST6_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3swl6_cpp(const float *A, const float *CG, const float *WN,
               const St6Grid *GRID, const float *SIG, const float *DDEN,
               float *S, float *D) noexcept;

} // extern "C"

#endif // WW4_ST6_WW3_H
