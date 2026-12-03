/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL3_ww3.h
 * @brief Declarations of the single-point Generalized Multiple DIA (GMD, NL3)
 * source term routine for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3SNL3 (Generalized Multiple DIA,
 * GMD) of the WAVEWATCH III (WW3) Fortran module w3snl3md.F90 for one
 * spatial point, and its C-compatible interface called from w3snl3md.F90.
 * The lookup tables are computed by INSNL3 in w3snl3md.F90. The routine takes
 * the wave action density spectrum N(k,theta) in Fortran order A(ith, ik) and
 * returns the source term and the diagonal term on the same grid. The
 * method, the changes from the Fortran code, the possible bugs that are kept
 * and the references are described in NL3_ww3.cpp. The structures and the
 * extern "C" wrapper keep the WW3 Fortran names (A, NFRMIN, QST1, ...) for
 * easy cross-referencing with w3snl3md.F90.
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
