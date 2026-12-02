/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_quad.cpp
 * @brief Implementation of the storage of the interaction grid (QUAD arrays)
 * of the Xnl library for the WRT (exact) nonlinear four-wave interactions.
 * @details The storage and its use are described in xnl4v5_quad.h.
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

// Local
#include "xnl4v5_quad.h"

// System
#include <cstddef>
#include <span>
#include <vector>

namespace xnl4v5 {

// --- compute_quad_dimensions ------------------------------------------------
/**
 * @brief Dimensions of the QUAD arrays (Q_ALLOCATE).
 * @details Translation of the dimensions in Q_ALLOCATE of mod_xnl4v5.f90.
 * Without geometric scaling, all combinations of k1 and k3 >= k1 are stored
 * (nkq (nkq + 1) / 2), and half of the directions plus one.
 * @param nkq Number of wavenumbers.
 * @param naq Number of directions.
 * @param iq_geom Geometric scaling (IQ_GEOM).
 * @param klocus Points per locus (KLOCUS).
 * @return The dimensions.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_ALLOCATE by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
QuadDimensions compute_quad_dimensions(const int nkq, const int naq,
                                       const int iq_geom,
                                       const int klocus) noexcept {
  return QuadDimensions{
      .mkq = (iq_geom == 0) ? nkq * (nkq + 1) / 2 : nkq,
      .maq = (naq / 2) + 1,
      .klocus = klocus,
  };
}

// --- QuadStorage::allocate --------------------------------------------------
/**
 * @brief Allocates the arrays, QUAD_NLOC set to -1, other values to zero.
 * @param dimensions The dimensions.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void QuadStorage::allocate(const QuadDimensions &dimensions) {
  const auto entries = static_cast<std::size_t>(dimensions.mkq) *
                       static_cast<std::size_t>(dimensions.maq);
  const std::size_t points =
      entries * static_cast<std::size_t>(dimensions.klocus);
  num_points_.assign(entries, -1);
  for (std::vector<int> *values :
       {&k2_index_, &a2_index_, &k4_index_, &a4_index_}) {
    values->assign(points, 0);
  }
  for (std::vector<float> *values : {
           &k2_weight1_,
           &k2_weight2_,
           &k2_weight3_,
           &k2_weight4_,
           &k4_weight1_,
           &k4_weight2_,
           &k4_weight3_,
           &k4_weight4_,
           &locus_factor_,
       }) {
    values->assign(points, 0.0F);
  }
  dimensions_ = dimensions;
}

// --- QuadStorage::views -----------------------------------------------------
/**
 * @brief Writable views of the arrays.
 * @return The views.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
QuadArrays QuadStorage::views() noexcept {
  return QuadArrays{
      .num_points = num_points_,
      .k2_index = k2_index_,
      .a2_index = a2_index_,
      .k4_index = k4_index_,
      .a4_index = a4_index_,
      .k2_weight1 = k2_weight1_,
      .k2_weight2 = k2_weight2_,
      .k2_weight3 = k2_weight3_,
      .k2_weight4 = k2_weight4_,
      .k4_weight1 = k4_weight1_,
      .k4_weight2 = k4_weight2_,
      .k4_weight3 = k4_weight3_,
      .k4_weight4 = k4_weight4_,
      .locus_factor = locus_factor_,
  };
}

} // namespace xnl4v5
