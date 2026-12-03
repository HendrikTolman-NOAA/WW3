/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL3_ww3.h
 * @brief Declarations of the single-point Generalized Multiple DIA (GMD, NL3)
 * source term routine for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3SNL3 of the WAVEWATCH III (WW3)
 * Fortran module w3snl3md.F90 for one spatial point, and its C-compatible
 * interface called from w3snl3md.F90. Implementations are in NL3_ww3.cpp.
 * The ww4_nl3 routine uses descriptive variable names; the structures and
 * the extern "C" wrapper keep the WW3 Fortran names (A, NFRMIN, QST1, ...)
 * for easy cross-referencing with w3snl3md.F90.
 *
 * Generalized Multiple DIA (Tolman, 2013): the Discrete Interaction
 * Approximation (DIA, Hasselmann et al., 1985) with several representative
 * quadruplets of a generalized layout (lambda, mu, Delta theta), for
 * arbitrary depths. Each quadruplet has a proportionality constant C_d for
 * the deep water scaling and C_s for the shallow water scaling. The outer
 * loop is over the quadruplet realizations (two for the traditional layout,
 * four for the extended layout). For each realization, the contributions are
 * first computed for the entire spectral space (with the spectral densities
 * at the quadruplet components interpolated from the expanded pseudo
 * spectrum), and then combined into the interactions and the diagonal term.
 * The layout of the quadruplets for each relative depth is given by lookup
 * tables (QST1 to QST6) for NKD relative depths, computed by INSNL3 in
 * w3snl3md.F90. The spectral space is expanded to lower and higher
 * frequencies (NFRMIN to NFRMAX) and directionally (NTHMAX extra directions
 * on each side) for relative addressing.
 *
 * Input and output spectrum: the routine takes the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). Internally the pseudo spectrum
 * 2 pi N sigma / c_g is used. The source term and the diagonal term are
 * returned on the same grid; the source term in action density form.
 *
 * Changes from the Fortran code:
 * - The wavenumbers and group velocities of the extended frequencies
 *   (NFR+1 to NFRMAX) are computed by the Fortran wrapper with WAVNU1 (or
 *   WAVNU3 with the PDLIB switch) of W3DISPMD and passed in, so that the
 *   dispersion relation stays with W3DISPMD.
 * - The S switch code (subroutine tracing) is removed, as for the other
 *   converted source terms; W3SNL3 had no test output.
 * - The work arrays are zero at the start, instead of undefined. All values
 *   are set before they are used, so this does not change the results.
 * - If the work arrays cannot be allocated, the source term and the
 *   diagonal term are set to zero (the automatic arrays of the Fortran code
 *   would stop the program).
 * - With no quadruplet realizations (NQA = 0, not possible with the checks
 *   of INSNL3), the frequency range of section 5 was undefined; it is 1 to
 *   NFR here.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: the conversion of the source term back to action density
 *   (section 5) uses the frequency range IF2MIN to IF2MAX of the last
 *   quadruplet realization only. With several quadruplets with different
 *   ranges (for example a quadruplet with deep water scaling only, C_s = 0,
 *   after one with shallow water scaling), the contributions of the other
 *   quadruplets at lower frequencies are not converted. For the default
 *   single quadruplet (and in the regression tests) this has no effect,
 *   since the other frequencies have no contributions.
 * - Possible bug: EXPND2 is called with the same array as input and output
 *   (EXPND2(DSB(1:NTH*NFRCUT), DSB)), which the Fortran standard does not
 *   allow; it works because EXPND2 first copies the input. The C++ code
 *   copies the input explicitly.
 * - The results depend on the PDLIB switch, which selects WAVNU3 instead of
 *   WAVNU1 for the extended frequencies.
 * - Possible bug (reproducibility, tested): the results of the Fortran code
 *   depend on the vectorization by the compiler. gfortran vectorizes the
 *   loop of the scaling functions SCALE1 and SCALE2 (section 1.c) in blocks
 *   of frequencies (4 with the default flags on x86-64), and uses for these
 *   blocks the vector powf of glibc (libmvec, _ZGVbN4vv_powf), which differs
 *   from the scalar powf in the last bit; the remaining frequencies use the
 *   scalar powf. The results therefore change with the compiler version and
 *   flags (for example -march) and with NFRCUT. The C++ code uses the scalar
 *   powf for all frequencies: it is bitwise identical to the Fortran code
 *   compiled without vectorization (-fno-tree-vectorize), and differs from
 *   the vectorized Fortran code at round-off level (largest difference
 *   about 6e-7 of the largest value of the source term in the tests).
 *
 * References:
 * - Hasselmann, S., K. Hasselmann, J. H. Allender and T. P. Barnett, 1985:
 *   Computations and parameterizations of the nonlinear energy transfer in
 *   a gravity-wave spectrum. Part II: Parameterizations of the nonlinear
 *   energy transfer for application in wave models. J. Phys. Oceanogr., 15,
 *   1378-1391.
 * - Tolman, H. L., 2004: Inverse modeling of Discrete Interaction
 *   Approximations for nonlinear interactions in wind waves. Ocean
 *   Modelling, 6, 405-422.
 * - Tolman, H. L. and V. M. Krasnopolsky, 2004: Nonlinear interactions in
 *   practical wind wave models. 8th International Workshop on Wave
 *   Hindcasting and Forecasting, JCOMM Tech. Rep. 29, WMO/TD-No. 1319,
 *   Paper E1.
 * - Tolman, H. L., 2009: Practical nonlinear interaction algorithms. 11th
 *   International Workshop on Wave Hindcasting and Forecasting & Coastal
 *   Hazards Symposium, JCOMM Tech. Rep. 52, WMO/TD-No. 1533, Paper J2.
 * - Tolman, H. L., 2010: Optimum Discrete Interaction Approximations for
 *   wind waves. Part 4: Parameter optimization. NOAA/NWS/NCEP/MMAB Tech.
 *   Note 288, 175 pp.
 * - Tolman, H. L., 2010: A genetic optimization package for the Generalized
 *   Multiple DIA in WAVEWATCH III. NOAA/NWS/NCEP/MMAB Tech. Note 289, 21 pp.
 * - Tolman, H. L., 2011: On the impact of nonlinear interaction
 *   parameterizations in practical wave models. 12th International Workshop
 *   on Wave Hindcasting and Forecasting & 3rd Coastal Hazards Symposium,
 *   Paper I15, 10 pp.
 * - Tolman, H. L., 2013: A Generalized Multiple Discrete Interaction
 *   Approximation for resonant four-wave nonlinear interactions in wind wave
 *   models with arbitrary depth. Ocean Modelling, 70, 11-24.
 * - Tolman, H. L. and R. W. Grumbine, 2013: Holistic genetic optimization of
 *   a Generalized Multiple Discrete Interaction Approximation for wind waves.
 *   Ocean Modelling, 70, 25-37.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section NL3.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3snl3md.F90
 * (W3SNL3, EXPAND, EXPND2) by Hendrik L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

#ifndef WW4_NL3_WW3_H
#define WW4_NL3_WW3_H

// System
#include <span>

// --- Nl3Grid ----------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the GMD (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * NL3_GRID in w3snl3md.F90. The member names are the WW3 Fortran names.
 */
struct Nl3Grid {
  int nfr;      ///< Number of frequencies (NK).
  int nth;      ///< Number of directions (NTH).
  int nfrmin;   ///< Lowest frequency of the expanded space (NFRMIN).
  int nfrmax;   ///< Highest frequency of the expanded space (NFRMAX).
  int nfrcut;   ///< Highest frequency of the contributions (NFRCUT).
  int nthmax;   ///< Directional expansion on each side (NTHMAX).
  int nthexp;   ///< Directions of the expanded space (NTHEXP).
  int nspmin;   ///< First 1-D index of the expanded space (NSPMIN).
  int nspmax;   ///< Last 1-D index of the expanded spectrum (NSPMAX).
  int nspmx2;   ///< Last 1-D index of the contributions (NSPMX2).
  int nqa;      ///< Number of quadruplet realizations (NQA).
  int nkd;      ///< Number of relative depths of the tables (NKD).
  float fachfe; ///< Factor of the parametric tail (FACHFE).
  float facti1; ///< Factor for the frequency index (FACTI1).
  float facti2; ///< Offset for the frequency index (FACTI2).
  float snlmsc; ///< Tuning power of the deep scaling (SNLMSC).
  float snlnsc; ///< Tuning power of the shallow scaling (SNLNSC).
  float snlsfd; ///< Nondimensional filter frequency, deep (SNLSFD).
  float snlsfs; ///< Nondimensional filter frequency, shallow (SNLSFS).
  float sitmin; ///< Lowest nondimensional frequency of the tables (SITMIN).
  float xsit;   ///< Increment factor of the tables (XSIT).
  float grav;   ///< Acceleration of gravity (GRAV of CONSTANTS).
  float tpi;    ///< 2 pi (TPI of CONSTANTS).
  float tpiinv; ///< 1 / (2 pi) (TPIINV of CONSTANTS).
  float tpi11;  ///< (2 pi)**11, folded by the Fortran compiler (TPI**11).
};

namespace ww4_nl3 {

// --- Nl3Tables --------------------------------------------------------------
/**
 * @brief Lookup tables of the GMD (computed by INSNL3), in Fortran order.
 */
struct Nl3Tables {
  std::span<const int> qst1;   ///< Offsets of the components (16,NQA,NKD).
  std::span<const float> qst2; ///< Weights of the components (16,NQA,NKD).
  std::span<const float> qst3; ///< Factors and constants (6,NQA,NKD).
  std::span<const int> qst4;   ///< Offsets for combining (16,NQA,NKD).
  std::span<const float> qst5; ///< Weights for the interactions (16,NQA,NKD).
  std::span<const float> qst6; ///< Weights for the diagonal (16,NQA,NKD).
  std::span<const float> xsi;  ///< Expanded radian frequencies (NFRMAX).
};

// --- compute_w3snl3 ---------------------------------------------------------
/**
 * @brief Generalized Multiple DIA for one spatial point (W3SNL3).
 * @param action_density Action density A(ith, ik) (size nth * nfr).
 * @param wavenumber Wavenumbers of the expanded frequencies, the model
 * wavenumbers WN for 1 to NFR (size nfrmax).
 * @param group_velocity Group velocities of the expanded frequencies, the
 * model group velocities CG for 1 to NFR (size nfrmax).
 * @param depth Water depth in m.
 * @param grid Dimensions, settings and constants.
 * @param tables Lookup tables.
 * @param[out] source_term Source term S(ith, ik) (size nth * nfr).
 * @param[out] diagonal_term Diagonal term D(ith, ik) (size nth * nfr).
 * @pre The sizes of the spans follow the dimensions of grid, and the tables
 * were computed by INSNL3 for the same spectral grid.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void compute_w3snl3(std::span<const float> action_density,
                    std::span<const float> wavenumber,
                    std::span<const float> group_velocity, float depth,
                    const Nl3Grid &grid, const Nl3Tables &tables,
                    std::span<float> source_term,
                    std::span<float> diagonal_term);

} // namespace ww4_nl3

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_nl3::compute_w3snl3, bound in
 * w3snl3md.F90 as BIND(C, name="w3snl3_cpp").
 * @param A Action density A(NTH,NFR).
 * @param XWN Wavenumbers of the expanded frequencies (NFRMAX).
 * @param XCG Group velocities of the expanded frequencies (NFRMAX).
 * @param DEPTH Water depth in m.
 * @param GRID Dimensions, settings and constants (NL3_GRID).
 * @param QST1 Lookup table QST1(16,NQA,NKD).
 * @param QST2 Lookup table QST2(16,NQA,NKD).
 * @param QST3 Lookup table QST3(6,NQA,NKD).
 * @param QST4 Lookup table QST4(16,NQA,NKD).
 * @param QST5 Lookup table QST5(16,NQA,NKD).
 * @param QST6 Lookup table QST6(16,NQA,NKD).
 * @param XSI Expanded radian frequencies (NFRMAX).
 * @param[out] S Source term S(NTH,NFR).
 * @param[out] D Diagonal term D(NTH,NFR).
 */
void w3snl3_cpp(const float *A, const float *XWN, const float *XCG, float DEPTH,
                const Nl3Grid *GRID, const int *QST1, const float *QST2,
                const float *QST3, const int *QST4, const float *QST5,
                const float *QST6, const float *XSI, float *S,
                float *D) noexcept;

} // extern "C"

#endif // WW4_NL3_WW3_H
