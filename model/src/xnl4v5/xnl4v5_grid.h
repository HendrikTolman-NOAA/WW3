/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_grid.h
 * @brief Declarations of the interaction grid computation of the Xnl library
 * for the WRT (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 translation of the computation of the interaction
 * grid of the Xnl library by G. Ph. van Vledder (mod_xnl4v5.f90 and
 * serv_xnl4v5.f90), used by WAVEWATCH III (WW3) for the NL2 source term, called
 * from Xnl::make_grid (xnl4v5_control.cpp, former Q_MAKEGRID). The Xnl library
 * is kept as a separate library (namespace xnl4v5, CMake target xnl4v5_lib).
 * The xnl4v5 routines use descriptive variable names; the settings keep the Xnl
 * Fortran names for easy cross-referencing with mod_xnl4v5.f90. The method, the
 * input and output, the changes from the Fortran code, the parts of the WW3
 * code that are kept for review and the references are described in
 * xnl4v5_grid.cpp.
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
 * @date Last update: 2026-12-03
 */

#ifndef XNL4V5_GRID_H
#define XNL4V5_GRID_H

// Local
#include "xnl4v5_quad.h"

// System
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

// --- XnlGridSettings --------------------------------------------------------
/**
 * @brief Settings of the interaction grid computation .
 * @details Formerly the C layout of the BIND(C) derived type XNL_GRID_SETTINGS
 * of mod_xnl4v5.f90; used by the class Xnl (xnl4v5.h). The member names are the
 * Xnl Fortran names of the variables.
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
 * @brief Result of the interaction grid computation .
 * @details Formerly the C layout of the BIND(C) derived type XNL_GRID_STATUS of
 * mod_xnl4v5.f90; used by the class Xnl (xnl4v5.h).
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

// --- compute_q_makegrid -----------------------------------------------------
/**
 * @brief Computes the interaction grid (computation part of Q_MAKEGRID).
 * @details See xnl4v5_grid.cpp.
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
 * @date Last update: 2026-12-02
 */
[[nodiscard]] XnlGridStatus compute_q_makegrid(
    const XnlGridSettings &settings, std::span<const float> wavenumber,
    std::span<const float> direction_deg, const QuadArrays &quad) noexcept;

} // namespace xnl4v5

#endif // XNL4V5_GRID_H
