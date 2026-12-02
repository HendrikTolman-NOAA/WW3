/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_main.h
 * @brief Declarations of the computations of the main routine of the Xnl
 * library for the WRT (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 translation of the WAM depth scaling (Q_DSCALE
 * with Z_STEPS) and of the check of the conservation laws (Q_CHKCONS) of the
 * Xnl library by G. Ph. van Vledder (mod_xnl4v5.f90 and serv_xnl4v5.f90),
 * used by WAVEWATCH III (WW3) for the NL2 source term, and their
 * C-compatible interfaces called from the Fortran routines with the same
 * names in mod_xnl4v5.f90. The Xnl library is kept as a separate library
 * (namespace xnl4v5, CMake target xnl4v5_lib). Implementations are in
 * xnl4v5_main.cpp, which is intended to also hold the C++ version of the main
 * routine XNL_MAIN in a later stage. The xnl4v5 routines use descriptive
 * variable names. The extern "C" interface keeps the Xnl Fortran names for
 * easy cross-referencing with mod_xnl4v5.f90.
 *
 * This is the fourth stage of the translation of the Xnl library. Both
 * routines are called by XNL_MAIN at each computation of the nonlinear
 * interactions:
 * - Q_DSCALE computes the depth scale factor of the WAM model (Herterich and
 *   Hasselmann, 1980; Komen et al., 1994) from the mean wavenumber of the
 *   spectrum. It is used for IQUAD = 2 (deep water transfer with WAM depth
 *   scaling), and by Q_SEARCHGRID (IQ_SEARCH = 1) to scale the transfer of
 *   the nearest available grid to the actual depth.
 * - Q_CHKCONS computes the integrals of the transfer for energy, action and
 *   momentum, which should be zero. They are only written to the print output
 *   (status report).
 *
 * Kept as in the WW3 code (please review, see xnl4v5_main.cpp for details):
 * - Z_STEPS (now in xnl4v5_physics.cpp) leaves the steps undefined for two
 *   points (the first and last step are copied from the second step, which
 *   is not computed). The C++ code uses zero. This does not occur for the
 *   spectral grids of WW3.
 * - Q_CHKCONS loops over the module dimensions NKQ and NAQ instead of its
 *   arguments NK and NDIR. These are equal in the Xnl library (Q_INIT and
 *   XNL_INIT), so that this has no effect. Q_CHKCONS also enters and leaves
 *   the subroutine stack as Q_CHKLAW instead of Q_CHKCONS.
 * - Q_DSCALE requires at least two directions (the directional step is the
 *   difference of the first two directions). The directional step cancels in
 *   the mean wavenumber.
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
 * Vledder: mod_xnl4v5.f90 (Q_DSCALE, Q_CHKCONS) and serv_xnl4v5.f90
 * (Z_STEPS), as included in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_MAIN_H
#define XNL4V5_MAIN_H

// System
#include <cstddef>
#include <span>

namespace xnl4v5 {

// --- ConservationGrid -------------------------------------------------------
/**
 * @brief Spectral grid of the Xnl library used in the conservation check.
 * @details Views of the module arrays of the Xnl library (sizes nkq and
 * naq).
 */
struct ConservationGrid {
  int num_wavenumbers;  ///< Number of wavenumbers (NKQ).
  int num_directions;   ///< Number of directions (NAQ).
  float direction_step; ///< Directional step in radians (Q_DELTA).
  std::span<const float> wavenumber_step; ///< Wavenumber bin widths (Q_DK).
  std::span<const float> wavenumber;      ///< Wavenumbers (Q_K).
  std::span<const float> frequency;       ///< Radian frequencies (Q_SIG).
  std::span<const float> direction;       ///< Directions in radians (Q_A).
};

// --- ConservationSums -------------------------------------------------------
/**
 * @brief Integrals of the transfer for the conservation laws (Q_CHKCONS).
 */
struct ConservationSums {
  float energy = 0.0F;     ///< Integral of the energy transfer (SUM_E).
  float action = 0.0F;     ///< Integral of the action transfer (SUM_A).
  float momentum_x = 0.0F; ///< Integral of the x-momentum transfer (SUM_MX).
  float momentum_y = 0.0F; ///< Integral of the y-momentum transfer (SUM_MY).
};

// --- compute_q_dscale -------------------------------------------------------
/**
 * @brief WAM depth scale factor of the nonlinear transfer (Q_DSCALE).
 * @param action Action density N(sigma, theta) in Fortran order (size
 * nsig * nang).
 * @param sigma Radian frequencies (size nsig).
 * @param direction Directions in radians (size nang).
 * @param depth Water depth.
 * @param gravity Acceleration of gravity.
 * @return The scale factor, 1 if the total action is not positive.
 * @pre sigma.size() >= 1, direction.size() >= 2, action.size() ==
 * sigma.size() * direction.size().
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] float compute_q_dscale(std::span<const float> action,
                                     std::span<const float> sigma,
                                     std::span<const float> direction,
                                     float depth, float gravity) noexcept;

// --- compute_q_chkcons ------------------------------------------------------
/**
 * @brief Integrals of the transfer for the conservation laws (Q_CHKCONS).
 * @param transfer Transfer rate in Fortran order with leading dimension
 * leading_dimension.
 * @param leading_dimension Leading dimension of transfer (NK).
 * @param grid The spectral grid of the Xnl library.
 * @return The integrals of energy, action and momentum.
 * @pre leading_dimension >= grid.num_wavenumbers, and transfer holds
 * leading_dimension * grid.num_directions values.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] ConservationSums
compute_q_chkcons(std::span<const float> transfer,
                  std::size_t leading_dimension,
                  const ConservationGrid &grid) noexcept;

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to xnl4v5::compute_q_dscale (Q_DSCALE).
 * @param n Action density (size nsig * nang).
 * @param sigma Radian frequencies (size nsig).
 * @param angle Directions in radians (size nang).
 * @param nsig Number of frequencies.
 * @param nang Number of directions.
 * @param depth Water depth.
 * @param grav Acceleration of gravity.
 * @return The scale factor (Q_DFAC).
 */
float q_dscale_cpp(const float *n, const float *sigma, const float *angle,
                   int nsig, int nang, float depth, float grav) noexcept;

/**
 * @brief Fortran interface to xnl4v5::compute_q_chkcons (Q_CHKCONS).
 * @param xnl Transfer rate (size nk * ndir).
 * @param nk Leading dimension of xnl.
 * @param ndir Second dimension of xnl.
 * @param nkq Number of wavenumbers of the Xnl library.
 * @param naq Number of directions of the Xnl library.
 * @param q_delta Directional step in radians.
 * @param q_dk Wavenumber bin widths (size nkq).
 * @param q_k Wavenumbers (size nkq).
 * @param q_sig Radian frequencies (size nkq).
 * @param q_a Directions in radians (size naq).
 * @param[out] sum_e Integral of the energy transfer.
 * @param[out] sum_a Integral of the action transfer.
 * @param[out] sum_mx Integral of the x-momentum transfer.
 * @param[out] sum_my Integral of the y-momentum transfer.
 */
void q_chkcons_cpp(const float *xnl, int nk, int ndir, int nkq, int naq,
                   float q_delta, const float *q_dk, const float *q_k,
                   const float *q_sig, const float *q_a, float *sum_e,
                   float *sum_a, float *sum_mx, float *sum_my) noexcept;

} // extern "C"

#endif // XNL4V5_MAIN_H
