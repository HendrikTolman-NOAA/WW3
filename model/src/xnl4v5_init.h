/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_init.h
 * @brief Declarations of the setup of the spectral grid of the Xnl library
 * for the WRT (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 translation of Q_INIT of the Xnl library by G.
 * Ph. van Vledder (mod_xnl4v5.f90), used by WAVEWATCH III (WW3) for the NL2
 * source term, and its C-compatible interface called from Q_INIT in
 * mod_xnl4v5.f90. The Xnl library is kept as a separate library (namespace
 * xnl4v5, CMake target xnl4v5_lib). Implementations are in xnl4v5_init.cpp.
 * The structures use the Xnl Fortran names for easy cross-referencing with
 * mod_xnl4v5.f90.
 *
 * This is the sixth stage of the translation of the Xnl library. For a given
 * depth, Q_INIT sets up the spectral grid of the Xnl library from the
 * frequency range and the directions of the host model (WW3) and the
 * settings:
 * - the power of the spectral tail of N(k) from that of E(f), QK_TAIL =
 *   (QF_TAIL - 2) / 2;
 * - geometrically spaced frequencies from FQMIN to FQMAX, with the radian
 *   frequencies, wavenumbers (Z_WNUMB), group velocities (Z_CMPCG), the
 *   filter powers (k1/k)**7.5, and the bandwidths (Z_STEPS);
 * - the steps above each wavenumber (Q_SK, SK_MAX = 50 above the grid), the
 *   largest wavenumber position WK_MAX and the geometric factor Q_KFAC;
 * - the directions in degrees and radians, and the direction indices of the
 *   reference wavenumber, the loops and the interaction grid.
 * The print output of Q_INIT (IQ_PRT >= 1) remains in Fortran.
 *
 * Changes from the Fortran code:
 * - EPS_K, REL_K and the extended wavenumber array Q_XK, which were set but
 *   never used, are removed.
 *
 * Kept as in the WW3 code (please review, see xnl4v5_init.cpp for details):
 * - For the full circle (IQ_GRID = 3), the first direction is 0 degrees. WW3
 *   can shift its directions (RTH0, namelist THOFF), which Q_INIT ignores.
 *   Since the interactions are invariant under a rotation of the spectrum,
 *   this does not change the transfer; it only rotates the momentum
 *   integrals of Q_CHKCONS (print output).
 * - For the full circle, Q_ANG2 is computed as 360 - Q_DELTA, with Q_DELTA in
 *   radians and from the previous call (zero in the first call), instead of
 *   360 - Q_DELTAD. Q_ANG2 is only written to the print output (status
 *   report).
 * - For sector grids, the half width of the sector is taken from the first
 *   and last direction of the host model, which XNL_INIT expects in
 *   degrees. WW3 (INSNL2) passes its directions in radians. This has no
 *   effect in WW3, which always uses the full circle (IQ_GRID = 3). This
 *   also overwrites the key SECTOR of the configuration file.
 * - The wavenumber step above the grid (Q_SK(NKQ)) is the constant SK_MAX =
 *   50, which the Fortran code describes as "maximum wave number".
 * - For IQ_GRID other than 1 to 3 (rejected by XNL_INIT and Q_CHKCONFIG),
 *   the direction indices are undefined in the Fortran code. The C++ code
 *   sets them to zero.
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
 * Vledder: mod_xnl4v5.f90 (Q_INIT), as included in WAVEWATCH III (WW3) for
 * the NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_INIT_H
#define XNL4V5_INIT_H

// System
#include <span>

// --- XnlInitSettings --------------------------------------------------------
/**
 * @brief Input of the setup of the spectral grid (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_INIT_SETTINGS in mod_xnl4v5.f90.
 */
struct XnlInitSettings {
  int nkq;          ///< Number of wavenumbers (NKQ).
  int naq;          ///< Number of directions (NAQ).
  int iq_grid;      ///< Type of spectral grid, 1 to 3 (IQ_GRID).
  float qf_tail;    ///< Power of the spectral tail of E(f) (QF_TAIL).
  float fqmin;      ///< Lowest frequency in Hz (FQMIN).
  float fqmax;      ///< Highest frequency in Hz (FQMAX).
  float q_depth;    ///< Water depth (Q_DEPTH).
  float q_grav;     ///< Acceleration of gravity (Q_GRAV).
  float q_dird1;    ///< First direction of the host model (Q_DIRD1).
  float q_dird2;    ///< Last direction of the host model (Q_DIRD2).
  float pi;         ///< pi of module m_constants (PI).
  float dera;       ///< Degrees to radians of module m_constants (DERA).
  float q_delta_in; ///< Q_DELTA from the previous call (for Q_ANG2).
};

// --- XnlInitResult ----------------------------------------------------------
/**
 * @brief Scalar results of the setup of the spectral grid (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_INIT_RESULT in mod_xnl4v5.f90.
 */
struct XnlInitResult {
  int iaref;      ///< Index of the reference direction (IAREF).
  int iaq1;       ///< First direction of the loops (IAQ1).
  int iaq2;       ///< Last direction of the loops (IAQ2).
  int iag1;       ///< First direction of the interaction grid (IAG1).
  int iag2;       ///< Last direction of the interaction grid (IAG2).
  int iamax;      ///< Number of directions of the interaction grid (IAMAX).
  int ncirc;      ///< Number of directions on a circle (NCIRC).
  float qk_tail;  ///< Power of the spectral tail of N(k) (QK_TAIL).
  float eps_q;    ///< Threshold for a straight locus, |q| (EPS_Q).
  float sk_max;   ///< Wavenumber step above the grid (SK_MAX).
  float wk_max;   ///< Largest wavenumber position (WK_MAX).
  float q_ffac;   ///< Geometric frequency factor (Q_FFAC).
  float kqmin;    ///< Lowest wavenumber (KQMIN).
  float kqmax;    ///< Highest wavenumber (KQMAX).
  float q_kfac;   ///< Geometric wavenumber factor (Q_KFAC).
  float q_sector; ///< Half width of the sector in degrees (Q_SECTOR).
  float q_deltad; ///< Directional step in degrees (Q_DELTAD).
  float q_ang1;   ///< First direction in degrees (Q_ANG1).
  float q_ang2;   ///< Last direction in degrees (Q_ANG2).
  float q_delta;  ///< Directional step in radians (Q_DELTA).
};

namespace xnl4v5 {

// --- InitArrays -------------------------------------------------------------
/**
 * @brief Writable views of the grid arrays of the Xnl library.
 * @details Sizes nkq, except step_above (nkq + 1, Fortran Q_SK(0:NKQ)) and
 * the directions (naq).
 */
struct InitArrays {
  std::span<float> frequency;             ///< Frequencies in Hz (Q_F).
  std::span<float> radian_frequency;      ///< Radian frequencies (Q_SIG).
  std::span<float> wavenumber;            ///< Wavenumbers (Q_K).
  std::span<float> filter_power;          ///< (k1/k)**7.5 (Q_KPOW).
  std::span<float> group_velocity;        ///< Group velocities (Q_CG).
  std::span<float> step_above;            ///< Steps above k (Q_SK(0:NKQ)).
  std::span<float> frequency_step;        ///< Frequency bandwidths (Q_DF).
  std::span<float> radian_frequency_step; ///< Sigma bandwidths (Q_DSIG).
  std::span<float> wavenumber_step;       ///< Wavenumber bandwidths (Q_DK).
  std::span<float> direction_deg;         ///< Directions in degrees (Q_AD).
  std::span<float> direction;             ///< Directions in radians (Q_A).
};

// --- compute_q_init ---------------------------------------------------------
/**
 * @brief Sets up the spectral grid of the Xnl library (Q_INIT).
 * @param settings Input of the setup.
 * @param[out] arrays The grid arrays.
 * @return The scalar results.
 * @pre nkq >= 1, naq >= 1, the array sizes as described in InitArrays.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] XnlInitResult compute_q_init(const XnlInitSettings &settings,
                                           const InitArrays &arrays) noexcept;

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to xnl4v5::compute_q_init (Q_INIT).
 * @param[in] settings Input (XNL_INIT_SETTINGS).
 * @param[out] q_f Frequencies (size nkq).
 * @param[out] q_sig Radian frequencies (size nkq).
 * @param[out] q_k Wavenumbers (size nkq).
 * @param[out] q_kpow Filter powers (size nkq).
 * @param[out] q_cg Group velocities (size nkq).
 * @param[out] q_sk Steps above the wavenumbers (size nkq + 1, from index 0).
 * @param[out] q_df Frequency bandwidths (size nkq).
 * @param[out] q_dsig Radian frequency bandwidths (size nkq).
 * @param[out] q_dk Wavenumber bandwidths (size nkq).
 * @param[out] q_ad Directions in degrees (size naq).
 * @param[out] q_a Directions in radians (size naq).
 * @param[out] result Scalar results (XNL_INIT_RESULT).
 */
void q_init_cpp(const XnlInitSettings *settings, float *q_f, float *q_sig,
                float *q_k, float *q_kpow, float *q_cg, float *q_sk,
                float *q_df, float *q_dsig, float *q_dk, float *q_ad,
                float *q_a, XnlInitResult *result) noexcept;

} // extern "C"

#endif // XNL4V5_INIT_H
