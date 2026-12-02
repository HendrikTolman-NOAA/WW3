/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_kernel.h
 * @brief Declarations of the single-point interaction kernel of the Xnl
 * library for the WRT (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 kernel of the Webb-Resio-Tracy (WRT) method of
 * the Xnl library by G. Ph. van Vledder (mod_xnl4v5.f90), used by WAVEWATCH
 * III (WW3) for the NL2 source term, called from Xnl::compute_transfer
 * (xnl4v5.cpp, the former Q_XNL4V4). The Xnl library is kept as a separate
 * library (namespace xnl4v5, CMake target xnl4v5_lib), independent of the
 * WW3 and WW4 source term code. Implementations are in xnl4v5_kernel.cpp.
 * The xnl4v5 routine uses descriptive variable names; the Xnl Fortran
 * names (aspec, q_k, quad_zz, ...) are given in the documentation for
 * cross-referencing with mod_xnl4v5.f90.
 *
 * This is the first stage of the translation of the Xnl library. The kernel
 * covers the computations of Q_XNL4V4, Q_T13V4 and Q_GETLOCUS (and uses the
 * service routine Z_CMPCG, which is in xnl4v5_physics.cpp since the second
 * stage): the nonlinear transfer and its diagonal term for a given spectrum,
 * using an interaction grid that is computed or read from a grid file.
 * Grid generation, grid selection, depth scaling, file I/O, logging and
 * error handling were translated in later stages (xnl4v5_grid.h,
 * xnl4v5_main.h, xnl4v5_io.h, xnl4v5_report.h, xnl4v5.h).
 *
 * Method: the rate of change of action density N_1 at wavenumber k_1 is
 * written as dN_1/dt = 2 int T(k_1, k_3) dk_3, where the function T13 is a
 * line integral along the locus of wavenumbers k_2 (and k_4 = k_1 + k_2 -
 * k_3) that satisfy the resonance conditions for the given k_1 and k_3:
 * T(k_1, k_3) = sum over the locus of Z [N_1 N_3 (N_4 - N_2) + N_2 N_4 (N_3 -
 * N_1)]. The precomputed factor Z combines the coupling coefficient, the
 * step along the locus, the symmetry factor and the Jacobian. N_2 and N_4 are
 * bilinear interpolations of the spectrum at the locus points. Loci are only
 * stored for a reference k_1 (the first wavenumber and reference direction),
 * and are transformed to other k_1 and k_3 using the geometric scaling of the
 * wavenumber grid (factor lambda^(13/2) on Z for deep water) and rotation and
 * mirroring of the directions. Interactions are filtered on the directional
 * difference and wavenumber ratio of k_1 and k_3 and on the action density,
 * and the symmetry of the integrand can be used to halve the work. The
 * diagonal term for implicit integration is the derivative of the integrand
 * with respect to N_1.
 *
 * Input and output spectrum: the input is the action density spectrum
 * A(sigma,theta) as a function of radian frequency and direction, as passed
 * to XNL_MAIN (Xnl::compute) by W3SNL2, stored in Fortran (column-major) order
 * aspec(ik, ia), so that the 1-D index of wavenumber ik and direction ia
 * (both 0-based) is ik + nk * ia. It is converted to N(k,theta) internally
 * and the transfer is converted back, so that xnl is the rate of change of
 * A(sigma,theta), stored in the same order. Note that this is the transposed
 * order of the WW3 spectra.
 *
 * Depth and scale factor with the grid search (SEARCH = 1): the depth
 * (Q_DEPTH) and the scale factor (Q_SCALE) are set by Q_SEARCHGRID
 * (Xnl::search_grid, xnl4v5_control.cpp). Bug fixed there on 2026-12-02 (in
 * the Fortran code, before its translation): when a grid file existed
 * for the target depth, the depth passed to the kernel was undefined (a
 * value left on the stack) and the scale factor kept the value of the
 * previous call; the transfer was wrong or zero for these depths, depending
 * on the compiler and optimization. The depth is now the target depth and
 * the scale factor 1. Because the original code used an undefined value,
 * the results with SEARCH = 1 at these depths are no longer bitwise
 * identical to those of the original Fortran code (they are with the same
 * fix applied to it). Results without SEARCH (the WW3 default) are not
 * affected.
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
 * Vledder: mod_xnl4v5.f90 (Q_XNL4V4, Q_T13V4, Q_GETLOCUS) and serv_xnl4v5.f90
 * (Z_CMPCG, Z_WNUMB), as included in WAVEWATCH III (WW3) for the NL2 source
 * term (w3snl2md.F90 by Hendrik L. Tolman and G. Ph. van Vledder).
 * @date Initial: 2026-11-25
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_KERNEL_H
#define XNL4V5_KERNEL_H

// System
#include <cstddef>
#include <cstdint>
#include <span>

namespace xnl4v5 {

// --- WavenumberGrid ---------------------------------------------------------
/**
 * @brief Wavenumber and direction grid of the interaction computation.
 * @details Non-owning views of the grid variables set by Q_INIT in the Xnl
 * library.
 */
struct WavenumberGrid {
  std::span<const float> wavenumber;      ///< Wavenumbers k (Q_K, size nk).
  std::span<const float> wavenumber_step; ///< Wavenumber steps (Q_DK, size nk).
  std::span<const float> filter_power;    ///< (k_1 / k)^7.5 (Q_KPOW, size nk).
  std::span<const float> direction_deg;   ///< Directions in degrees (Q_AD).
  float direction_step;     ///< Directional step in radians (Q_DELTA).
  float direction_step_deg; ///< Directional step in degrees (Q_DELTAD).
  float wavenumber_factor;  ///< Geometric wavenumber factor (Q_KFAC).
};

// --- InteractionGrid --------------------------------------------------------
/**
 * @brief Precomputed loci of the reference interactions.
 * @details Non-owning views of the QUAD_* arrays of the Xnl library, with
 * dimensions (mk, ma, nl) in Fortran order: index (km, am, il) (all 0-based)
 * is km + mk * (am + ma * il). quad_nloc has dimensions (mk, ma).
 */
struct InteractionGrid {
  std::size_t num_k_entries;           ///< First dimension mk (MKQ).
  std::size_t num_a_entries;           ///< Second dimension ma (MAQ).
  std::size_t num_locus_points;        ///< Third dimension nl (KLOCUS).
  std::span<const int> num_points;     ///< Points per locus (QUAD_NLOC).
  std::span<const int> k2_index;       ///< Lower k index of k2 (QUAD_IK2).
  std::span<const int> a2_index;       ///< Lower direction of k2 (QUAD_IA2).
  std::span<const int> k4_index;       ///< Lower k index of k4 (QUAD_IK4).
  std::span<const int> a4_index;       ///< Lower direction of k4 (QUAD_IA4).
  std::span<const float> k2_weight1;   ///< Weight 1 of k2 (QUAD_W1K2).
  std::span<const float> k2_weight2;   ///< Weight 2 of k2 (QUAD_W2K2).
  std::span<const float> k2_weight3;   ///< Weight 3 of k2 (QUAD_W3K2).
  std::span<const float> k2_weight4;   ///< Weight 4 of k2 (QUAD_W4K2).
  std::span<const float> k4_weight1;   ///< Weight 1 of k4 (QUAD_W1K4).
  std::span<const float> k4_weight2;   ///< Weight 2 of k4 (QUAD_W2K4).
  std::span<const float> k4_weight3;   ///< Weight 3 of k4 (QUAD_W3K4).
  std::span<const float> k4_weight4;   ///< Weight 4 of k4 (QUAD_W4K4).
  std::span<const float> locus_factor; ///< Factor Z along locus (QUAD_ZZ).
};

// --- KernelSettings ---------------------------------------------------------
/**
 * @brief Settings of the interaction computation.
 * @details Switches, filter values and loop limits of the Xnl library. All
 * direction indices are 1-based, as in the Fortran code.
 */
struct KernelSettings {
  int use_filter;      ///< Filtering on (1) or off (0) (IQ_FILT).
  int use_symmetry;    ///< Symmetry reduction on (1) or off (0) (IQ_SYM).
  int grid_type;       ///< 1 symmetric sector, 2 sector, 3 circle (IQ_GRID).
  int geometric_grid;  ///< Geometric scaling of loci used (1) (IQ_GEOM).
  int first_direction; ///< First direction of the k1 loop (IAQ1).
  int last_direction;  ///< Last direction of the k1 loop (IAQ2).
  int reference_direction;    ///< Reference direction of k1 (IAREF).
  int max_direction_entry;    ///< Largest valid direction entry (IAMAX).
  float filter_fraction;      ///< Fraction of the maximum density (QF_FRAC).
  float filter_max_direction; ///< Largest |theta1 - theta3| (QF_DMAX).
  float filter_max_k_ratio;   ///< Largest k ratio of k1 and k3 (QF_KRAT).
  float grid_scale;           ///< Scale factor of the grid search (Q_SCALE),
                              ///< see the SEARCH note in the file description.
};

// --- KernelStatus -----------------------------------------------------------
/**
 * @brief Result status of the interaction kernel.
 */
enum class KernelStatus : std::uint8_t {
  kSuccess = 0,             ///< Computation completed.
  kInvalidLocusAddress = 1, ///< Locus direction entry above IAMAX (MEMORY).
};

// --- compute_q_xnl4v4 -------------------------------------------------------
/**
 * @brief Computes the WRT nonlinear transfer and its diagonal term
 * (Q_XNL4V4).
 * @details See file description.
 * @param[in] action_density Action density spectrum A(sigma,theta) (size
 * nk * na, aspec), see file description.
 * @param[in] radian_frequency Radian frequencies (size nk, sigma).
 * @param[in] num_directions Number of directions na (NAQ).
 * @param[in] depth Water depth used in the computation (Q_DEPTH; with
 * SEARCH = 1 as set by Q_SEARCHGRID, see file description).
 * @param[in] gravity Acceleration of gravity (Q_GRAV).
 * @param[in] grid Wavenumber and direction grid.
 * @param[in] interactions Precomputed loci.
 * @param[in] settings Settings of the computation.
 * @param[out] transfer Nonlinear transfer of A(sigma,theta) (size nk * na,
 * xnl).
 * @param[out] diagonal Diagonal term (size nk * na, diag).
 * @return KernelStatus::kSuccess, or the error found.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-11-25
 * @date Last update: 2026-12-02
 */
[[nodiscard]] KernelStatus compute_q_xnl4v4(
    std::span<const float> action_density,
    std::span<const float> radian_frequency, std::size_t num_directions,
    float depth, float gravity, const WavenumberGrid &grid,
    const InteractionGrid &interactions, const KernelSettings &settings,
    std::span<float> transfer, std::span<float> diagonal) noexcept;

} // namespace xnl4v5

#endif // XNL4V5_KERNEL_H
