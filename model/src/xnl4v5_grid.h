/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_grid.h
 * @brief Declarations of the interaction grid computation of the Xnl library
 * for the WRT (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 translation of the computation of the
 * interaction grid of the Xnl library by G. Ph. van Vledder (mod_xnl4v5.f90
 * and serv_xnl4v5.f90), used by WAVEWATCH III (WW3) for the NL2 source term,
 * and its C-compatible interface called from Q_MAKEGRID in mod_xnl4v5.f90.
 * The Xnl library is kept as a separate library (namespace xnl4v5, CMake
 * target xnl4v5_lib). Implementations are in xnl4v5_grid.cpp. The xnl4v5
 * routines use descriptive variable names. The extern "C" interface keeps
 * the Xnl Fortran names for easy cross-referencing with mod_xnl4v5.f90.
 *
 * This is the third stage of the translation of the Xnl library. For each
 * reference combination of the wavenumbers k1 and k3 (k1 at the first
 * wavenumbers and the reference direction, k3 at all wavenumbers above k1
 * and all directions of the grid sector), the locus of the wavenumbers k2
 * (and k4 = k1 + k2 - k3) that satisfy the resonance conditions is computed
 * (Q_CMPLOCUS with Q_LOCPOS, Q_POLAR2 and Q_LOC_W1W3), redistributed along
 * the locus (Q_MODIFY with Z_INTP1 or Y_GAULEG, and lumping), and the
 * symmetry factor (Q_SYMMETRY), the interpolation weights of k2 and k4 on
 * the spectral grid (Q_WEIGHT), and the combined factor Z of the coupling
 * coefficient, step along the locus, symmetry factor, Jacobian and tail
 * factor are computed and stored in the QUAD arrays (Q_MAKEGRID). The
 * physics functions of xnl4v5_physics.h are used for the dispersion
 * relation, the locus functions, the Jacobian and the coupling coefficient,
 * and the root finder Z_ROOT2 and the polygon area Z_POLYAREA are
 * translated here. All options of the Fortran code are translated (IQ_LOCUS
 * 0 to 3, IQ_MOD, IQ_LUMP, IQ_GAULEG, IQ_COMPACT, IQ_SYM, IQ_GEOM, IQ_DISP
 * and IQ_CPLE). The setup of the grid (Q_INIT), the selection, reading and
 * writing of the BQF files (Q_CTRGRID, Q_MAKEGRID), logging and error
 * reporting remain in Fortran. The Fortran versions of the translated
 * routines, including Z_ROOT2, Z_INTP1, Z_POLYAREA and Y_GAULEG of
 * serv_xnl4v5.f90, are removed from the WW3 code. Their possible bugs are
 * documented here and in xnl4v5_grid.cpp.
 *
 * Changes from the Fortran code:
 * - Before the computation, all QUAD arrays are set to zero (QUAD_NLOC to
 *   -1, as in Q_MAKEGRID), so that the entries that are not computed are
 *   zero instead of undefined, and the BQF files are reproducible.
 * - If a locus has more points than the QUAD arrays hold (KLOCUS), the
 *   Fortran code writes beyond its arrays (and stops with a segmentation
 *   fault in the tests). The C++ code returns an error instead
 *   (kLocusTooLong). This occurs for IQ_GAULEG > NLOCUS0 or IQ_LUMP >
 *   NLOCUS0, and would occur for IQ_MOD = 0 with IQ_LOCUS = 2 or an odd
 *   NLOCUS0 (IQ_MOD = 0 is presently always rejected by Q_CHKCONFIG, which
 *   tests KLOCUS before it is set).
 * - Diagnostic output inside the loops (test output with IQ_TEST, screen
 *   output with IQ_SCREEN, trace output with IQ_TRACE, the output of Z_ROOT2
 *   and the messages of Z_INTP1 to the screen) is not reproduced. Errors are
 *   returned and reported by the Fortran code as before. The interpolation
 *   messages written to the error file by Q_MODIFY are reproduced for the
 *   locus that caused the error only.
 * - The work arrays of the loci are kept in C++ across all loci, as the
 *   module arrays in the Fortran code, but start with zero values.
 *
 * Kept as in the WW3 code (please review, see xnl4v5_grid.cpp for details):
 * - Q_LOC_W1W3 computes the angle of the symmetry axis with 180 (degrees)
 *   from directions in radians.
 * - Q_CMPLOCUS uses a straight locus for |q| < 0.001 (EPS_Q), while
 *   Q_MODIFY treats the locus as straight only for |q| < 1e-5.
 * - Q_MODIFY does not check the interpolation errors for |q| < 1e-5.
 * - With lumping, the entries of the Jacobian and coupling coefficient that
 *   are not set keep the values of earlier loci.
 * - With IQ_LOCUS = 0 (accepted by Q_CHKCONFIG), Q_POLAR2 does not compute
 *   the wavenumbers along the symmetry axis, and the polar arrays of the
 *   previous locus are used (for the first locus, the zero initial values
 *   in C++, undefined values in Fortran). In the tests, the computation of
 *   the grid then fails in both codes.
 * - In one of its calls of Z_ROOT2 (kb for finite depth and q > 0),
 *   Q_LOCPOS passes the test file unit LUQ_TST instead of LUTEST, so that
 *   the iterations would be written to the test file. This output is not
 *   reproduced. The branch is not reached from Q_MAKEGRID, where k3 >= k1
 *   and therefore q <= 0.
 * - When the root of Z_ROOT2 is not bracketed, the Fortran result is
 *   undefined. The C++ code returns zero.
 * - Z_INTP1 assumes increasing x-values in its interpolation, although it
 *   accepts decreasing data, and its error codes are ambiguous (2 for two
 *   conditions) and partly documented wrongly. Q_MODIFY only passes
 *   increasing data and tests for a non-zero error.
 * - Z_POLYAREA has no IMPLICIT NONE and sets undeclared variables (CRF, XZ,
 *   YZ) for fewer than 2 points; the center of gravity is computed but not
 *   returned.
 * - In the adaptive stepping of Q_POLAR2 (IQ_LOCUS = 2), the new step DKE
 *   is undefined in the Fortran code if the first estimate of the step
 *   along the locus has zero length. The C++ code keeps the step. With
 *   gfortran -O3, the Fortran code uses a value left on the stack, so that
 *   these loci differ between the codes. In the tests, this occurred only
 *   for very narrow loci (k3/k1 near 27) without non-zero contributions
 *   (QUAD_NLOC = 0), so that only unused slots of the BQF files differ. With
 *   DKE set to the step in the Fortran code, the BQF files are identical.
 *
 * Input and output: the spectral grid (wavenumbers Q_K and directions Q_AD
 * of the Xnl library) and the settings are input. The output are the QUAD
 * arrays of the Xnl library in Fortran (column-major) order, with
 * dimensions (mk, ma, nl) (QUAD_NLOC: (mk, ma)), as described in
 * xnl4v5_kernel.h, where they are used.
 *
 * Attribution: original Xnl library (GurboQuad version 5.03), 1999-2003,
 * Gerbrant Ph. van Vledder, ALKYON Hydraulic Consultancy & Research. No
 * separate copyright statement was included in the original source. The
 * author shared the code through WAVEWATCH III (WW3) before WW3 was licensed;
 * the history of the code is documented in the WW3 repository.
 *
 * The C++ code is a straight translation of the Fortran code, without further
 * development or refactoring of the method: the computations and their order
 * are unchanged, and the results are bitwise identical to those of the
 * Fortran code. The code is only organized in C++ functions and structures
 * as required by the C++ coding rules, and variables that were computed but
 * not used are omitted.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from the Xnl library by Gerbrant Ph. van
 * Vledder: mod_xnl4v5.f90 (Q_MAKEGRID, Q_CMPLOCUS, Q_LOCPOS, Q_POLAR2,
 * Q_LOC_W1W3, Q_MODIFY, Q_SYMMETRY, Q_WEIGHT) and serv_xnl4v5.f90 (Z_ROOT2,
 * Z_INTP1, Z_POLYAREA, Y_GAULEG), as included in WAVEWATCH III (WW3) for the
 * NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */

#ifndef XNL4V5_GRID_H
#define XNL4V5_GRID_H

// System
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

// --- XnlGridSettings --------------------------------------------------------
/**
 * @brief Settings of the interaction grid computation (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_GRID_SETTINGS in mod_xnl4v5.f90. The member names are the Xnl Fortran
 * names of the variables.
 */
struct XnlGridSettings {
  int nkq;        ///< Number of wavenumbers (NKQ).
  int naq;        ///< Number of directions (NAQ).
  int iaref;      ///< Reference direction of k1 (IAREF).
  int iag1;       ///< First direction of k3 (IAG1).
  int iag2;       ///< Last direction of k3 (IAG2).
  int iq_geom;    ///< Geometric scaling (IQ_GEOM).
  int iq_disp;    ///< Dispersion relation, 1 deep, 2 finite depth (IQ_DISP).
  int iq_cple;    ///< Coupling coefficient (IQ_CPLE).
  int iq_locus;   ///< Method for the locus, 0 to 3 (IQ_LOCUS).
  int iq_mod;     ///< Redistribution of the locus points (IQ_MOD).
  int iq_lump;    ///< Number of lumped points, 0 off (IQ_LUMP).
  int iq_gauleg;  ///< Number of Gauss-Legendre points, 0 off (IQ_GAULEG).
  int iq_compact; ///< Compaction of the loci (IQ_COMPACT).
  int iq_sym;     ///< Symmetry reduction (IQ_SYM).
  int nlocus0;    ///< Preferred number of points on a locus (NLOCUS0).
  int mlocus;     ///< Size of the locus work arrays (MLOCUS).
  int mkq;        ///< First dimension of the QUAD arrays (MKQ).
  int maq;        ///< Second dimension of the QUAD arrays (MAQ).
  int klocus;     ///< Third dimension of the QUAD arrays (KLOCUS).
  int iq_err;     ///< Number of errors before the computation (IQ_ERR).
  float q_depth;  ///< Water depth (Q_DEPTH).
  float q_grav;   ///< Acceleration of gravity of the Xnl library (Q_GRAV).
  float sqrtg;    ///< sqrt(g) of module m_constants (SQRTG).
  float pi;       ///< pi of module m_constants (PI).
  float dera;     ///< Degrees to radians of module m_constants (DERA).
  float rade;     ///< Radians to degrees of module m_constants (RADE).
  float eps_q;    ///< Threshold for a straight locus, |q| (EPS_Q).
  float wk_max;   ///< Largest wavenumber position (WK_MAX).
  float qk_tail;  ///< Power of the spectral tail of N(k) (QK_TAIL).
  float q_ang1;   ///< First direction of the grid in degrees (Q_ANG1).
  float q_deltad; ///< Directional step in degrees (Q_DELTAD).
  float q_kfac;   ///< Geometric wavenumber factor (Q_KFAC).
  float kqmin;    ///< Lowest wavenumber (KQMIN).
  float q_sk_max; ///< Wavenumber step above the grid, Q_SK(NKQ).
};

// --- XnlGridStatus ----------------------------------------------------------
/**
 * @brief Result of the interaction grid computation (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_GRID_STATUS in mod_xnl4v5.f90.
 */
struct XnlGridStatus {
  int error;               ///< 0 success, otherwise xnl4v5::GridError.
  std::array<int, 7> intp; ///< Errors of the 7 calls of Z_INTP1 (Q_MODIFY).
  int nztot1;              ///< Number of stored points on the loci (NZTOT1).
  int nztot2;              ///< Total number of points on the loci (NZTOT2).
  int nlocus;              ///< Number of points on the last locus (NLOCUS).
};

namespace xnl4v5 {

// --- GridError --------------------------------------------------------------
/**
 * @brief Errors of the interaction grid computation.
 */
enum class GridError : std::uint8_t {
  kSuccess = 0,       ///< Grid computed.
  kStartKb = 1,       ///< Q_LOCPOS: no start interval for kb ('Start kb').
  kStartKa = 2,       ///< Q_LOCPOS: no start interval for ka ('Start ka').
  kPolar2 = 3,        ///< Q_CMPLOCUS: area ratio above 1.5 ('LOCUS').
  kInterpolation = 4, ///< Q_MODIFY: interpolation error ('INTER').
  kPreviousError = 5, ///< IQ_ERR was not zero before the computation.
  kLocusTooLong = 6,  ///< More points on a locus than KLOCUS (C++ only).
};

// --- QuadArrays -------------------------------------------------------------
/**
 * @brief Writable views of the QUAD arrays of the Xnl library.
 * @details Arrays in Fortran order with dimensions (mk, ma, nl), and
 * (mk, ma) for num_points.
 */
struct QuadArrays {
  std::span<int> num_points;     ///< Points per locus (QUAD_NLOC).
  std::span<int> k2_index;       ///< Lower k index of k2 (QUAD_IK2).
  std::span<int> a2_index;       ///< Lower direction of k2 (QUAD_IA2).
  std::span<int> k4_index;       ///< Lower k index of k4 (QUAD_IK4).
  std::span<int> a4_index;       ///< Lower direction of k4 (QUAD_IA4).
  std::span<float> k2_weight1;   ///< Weight 1 of k2 (QUAD_W1K2).
  std::span<float> k2_weight2;   ///< Weight 2 of k2 (QUAD_W2K2).
  std::span<float> k2_weight3;   ///< Weight 3 of k2 (QUAD_W3K2).
  std::span<float> k2_weight4;   ///< Weight 4 of k2 (QUAD_W4K2).
  std::span<float> k4_weight1;   ///< Weight 1 of k4 (QUAD_W1K4).
  std::span<float> k4_weight2;   ///< Weight 2 of k4 (QUAD_W2K4).
  std::span<float> k4_weight3;   ///< Weight 3 of k4 (QUAD_W3K4).
  std::span<float> k4_weight4;   ///< Weight 4 of k4 (QUAD_W4K4).
  std::span<float> locus_factor; ///< Factor Z along the locus (QUAD_ZZ).
};

// --- compute_q_makegrid -----------------------------------------------------
/**
 * @brief Computes the interaction grid (computation part of Q_MAKEGRID).
 * @details See file description.
 * @param[in] settings Settings of the computation.
 * @param[in] wavenumber Wavenumbers of the grid (Q_K, size nkq).
 * @param[in] direction_deg Directions of the grid in degrees (Q_AD, size
 * naq).
 * @param[out] quad The QUAD arrays.
 * @return Error status, interpolation errors and point counts.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] XnlGridStatus compute_q_makegrid(
    const XnlGridSettings &settings, std::span<const float> wavenumber,
    std::span<const float> direction_deg, const QuadArrays &quad) noexcept;

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- q_makegrid_cpp ---------------------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::compute_q_makegrid.
 * @details Bound in mod_xnl4v5.f90 as BIND(C, name="q_makegrid_cpp").
 * @param[in] settings Settings (XNL_GRID_SETTINGS).
 * @param[in] q_k Wavenumbers (size nkq).
 * @param[in] q_ad Directions in degrees (size naq).
 * @param[out] quad_nloc Points per locus (size mkq * maq).
 * @param[out] quad_ik2 k index of k2 (size mkq * maq * klocus).
 * @param[out] quad_ia2 Direction index of k2 (size mkq * maq * klocus).
 * @param[out] quad_ik4 k index of k4 (size mkq * maq * klocus).
 * @param[out] quad_ia4 Direction index of k4 (size mkq * maq * klocus).
 * @param[out] quad_w1k2 Weight 1 of k2 (size mkq * maq * klocus).
 * @param[out] quad_w2k2 Weight 2 of k2 (size mkq * maq * klocus).
 * @param[out] quad_w3k2 Weight 3 of k2 (size mkq * maq * klocus).
 * @param[out] quad_w4k2 Weight 4 of k2 (size mkq * maq * klocus).
 * @param[out] quad_w1k4 Weight 1 of k4 (size mkq * maq * klocus).
 * @param[out] quad_w2k4 Weight 2 of k4 (size mkq * maq * klocus).
 * @param[out] quad_w3k4 Weight 3 of k4 (size mkq * maq * klocus).
 * @param[out] quad_w4k4 Weight 4 of k4 (size mkq * maq * klocus).
 * @param[out] quad_zz Factor along locus (size mkq * maq * klocus).
 * @param[out] status Result (XNL_GRID_STATUS).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_makegrid_cpp(const XnlGridSettings *settings, const float *q_k,
                    const float *q_ad, int *quad_nloc, int *quad_ik2,
                    int *quad_ia2, int *quad_ik4, int *quad_ia4,
                    float *quad_w1k2, float *quad_w2k2, float *quad_w3k2,
                    float *quad_w4k2, float *quad_w1k4, float *quad_w2k4,
                    float *quad_w3k4, float *quad_w4k4, float *quad_zz,
                    XnlGridStatus *status) noexcept;

} // extern "C"

#endif // XNL4V5_GRID_H
