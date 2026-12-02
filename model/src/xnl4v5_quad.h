/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_quad.h
 * @brief Declarations of the storage of the interaction grid (QUAD arrays)
 * of the Xnl library for the WRT (exact) nonlinear four-wave interactions.
 * @details The QUAD arrays hold the precomputed interaction grid: for each
 * combination of the wavenumbers k1 and k3 (entry (k, a) of dimensions (mk,
 * ma)), the number of points on the locus, and for each point the grid
 * indices and bilinear weights of k2 and k4 and the factor Z (dimensions (mk,
 * ma, nl)). They are computed by xnl4v5_grid.cpp, read and written in the
 * grid files quadNNNNN_bqf.nc (xnl4v5_io.cpp, formerly the BQF files), and
 * used by the kernel (xnl4v5_kernel.cpp).
 *
 * The arrays are owned by C++ (QuadStorage). The storage replaces the
 * allocation in Q_ALLOCATE of mod_xnl4v5.f90 (translated from the Xnl library
 * by G. Ph. van Vledder). The Fortran code accesses the arrays through
 * pointers (C_F_POINTER) as long as it still controls the grid files
 * (Q_CTRGRID, Q_SEARCHGRID) and calls the kernel and grid computation. The
 * library has a single storage (quad_storage), as the Xnl library keeps its
 * state in a Fortran module; it becomes part of an Xnl instance with the C++
 * driver.
 *
 * Changes from the Fortran code: the arrays are initialized at allocation
 * (QUAD_NLOC to -1, all other values to zero), instead of being undefined.
 * The grid computation sets the same values before it fills the arrays, and
 * reading a grid file sets all values, so that the results do not change.
 *
 * Attribution: the dimensions follow Q_ALLOCATE of the original Xnl library
 * (GurboQuad version 5.03), 1999-2003, Gerbrant Ph. van Vledder, ALKYON
 * Hydraulic Consultancy & Research. No separate copyright statement was
 * included in the original source. The author shared the code through
 * WAVEWATCH III (WW3) before WW3 was licensed; the history of the code is
 * documented in the WW3 repository.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Dimensions of the QUAD arrays translated from
 * Q_ALLOCATE of mod_xnl4v5.f90 (Xnl library by G. Ph. van Vledder), as included
 * in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_QUAD_H
#define XNL4V5_QUAD_H

// System
#include <cstddef>
#include <span>
#include <vector>

// --- XnlQuadPointers --------------------------------------------------------
/**
 * @brief Dimensions of and pointers to the QUAD arrays (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_QUAD_POINTERS in mod_xnl4v5.f90. The pointers are valid until the next
 * allocation.
 */
struct XnlQuadPointers {
  int mkq;     ///< First dimension (MKQ).
  int maq;     ///< Second dimension (MAQ).
  int klocus;  ///< Third dimension (KLOCUS).
  int *nloc;   ///< QUAD_NLOC (mkq, maq).
  int *ik2;    ///< QUAD_IK2 (mkq, maq, klocus).
  int *ia2;    ///< QUAD_IA2.
  int *ik4;    ///< QUAD_IK4.
  int *ia4;    ///< QUAD_IA4.
  float *w1k2; ///< QUAD_W1K2.
  float *w2k2; ///< QUAD_W2K2.
  float *w3k2; ///< QUAD_W3K2.
  float *w4k2; ///< QUAD_W4K2.
  float *w1k4; ///< QUAD_W1K4.
  float *w2k4; ///< QUAD_W2K4.
  float *w3k4; ///< QUAD_W3K4.
  float *w4k4; ///< QUAD_W4K4.
  float *zz;   ///< QUAD_ZZ.
};

namespace xnl4v5 {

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

// --- QuadDimensions ---------------------------------------------------------
/**
 * @brief Dimensions of the QUAD arrays.
 */
struct QuadDimensions {
  int mkq = 0;    ///< Number of (k1, k3) wavenumber combinations (MKQ).
  int maq = 0;    ///< Number of k3 directions (MAQ).
  int klocus = 0; ///< Points per locus (KLOCUS).
};

// --- compute_quad_dimensions ------------------------------------------------
/**
 * @brief Dimensions of the QUAD arrays (Q_ALLOCATE).
 * @param nkq Number of wavenumbers.
 * @param naq Number of directions.
 * @param iq_geom Geometric scaling (IQ_GEOM).
 * @param klocus Points per locus (KLOCUS).
 * @return MKQ = nkq (nkq + 1) / 2 (nkq with geometric scaling), MAQ = naq / 2
 * + 1, and KLOCUS.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] QuadDimensions
compute_quad_dimensions(int nkq, int naq, int iq_geom, int klocus) noexcept;

// --- QuadStorage ------------------------------------------------------------
/**
 * @brief Owner of the QUAD arrays.
 * @details Follows the Rule of Zero. The views of a storage are valid until
 * its next allocation.
 */
class QuadStorage {
public:
  /**
   * @brief Allocates the arrays, QUAD_NLOC set to -1, other values to zero.
   * @param dimensions The dimensions.
   */
  void allocate(const QuadDimensions &dimensions);

  /**
   * @brief Dimensions of the arrays.
   * @return The dimensions (zero before the first allocation).
   */
  [[nodiscard]] const QuadDimensions &dimensions() const noexcept {
    return dimensions_;
  }

  /**
   * @brief Writable views of the arrays.
   * @return The views.
   */
  [[nodiscard]] QuadArrays views() noexcept;

private:
  QuadDimensions dimensions_;       ///< Dimensions.
  std::vector<int> num_points_;     ///< QUAD_NLOC.
  std::vector<int> k2_index_;       ///< QUAD_IK2.
  std::vector<int> a2_index_;       ///< QUAD_IA2.
  std::vector<int> k4_index_;       ///< QUAD_IK4.
  std::vector<int> a4_index_;       ///< QUAD_IA4.
  std::vector<float> k2_weight1_;   ///< QUAD_W1K2.
  std::vector<float> k2_weight2_;   ///< QUAD_W2K2.
  std::vector<float> k2_weight3_;   ///< QUAD_W3K2.
  std::vector<float> k2_weight4_;   ///< QUAD_W4K2.
  std::vector<float> k4_weight1_;   ///< QUAD_W1K4.
  std::vector<float> k4_weight2_;   ///< QUAD_W2K4.
  std::vector<float> k4_weight3_;   ///< QUAD_W3K4.
  std::vector<float> k4_weight4_;   ///< QUAD_W4K4.
  std::vector<float> locus_factor_; ///< QUAD_ZZ.
};

// --- quad_storage -----------------------------------------------------------
/**
 * @brief The QUAD storage of the library.
 * @return The storage.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] QuadStorage &quad_storage() noexcept;

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Allocates the QUAD arrays of the library (Q_ALLOCATE).
 * @param nkq Number of wavenumbers.
 * @param naq Number of directions.
 * @param iq_geom Geometric scaling (IQ_GEOM).
 * @param klocus Points per locus (KLOCUS).
 * @param[out] pointers Dimensions of and pointers to the arrays.
 * @return 0, or 1 if the allocation failed (pointers are then null).
 */
int xnl_quad_allocate_cpp(int nkq, int naq, int iq_geom, int klocus,
                          XnlQuadPointers *pointers) noexcept;

} // extern "C"

#endif // XNL4V5_QUAD_H
