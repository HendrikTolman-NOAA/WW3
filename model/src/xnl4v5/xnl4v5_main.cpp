/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_main.cpp
 * @brief Implementation of the computations of the main routine of the Xnl
 * library for the WRT (exact) nonlinear four-wave interactions.
 * @details Pure C++20 translation of the WAM depth scaling (Q_DSCALE with
 * Z_STEPS) and of the check of the conservation laws (Q_CHKCONS) of the Xnl
 * library by G. Ph. van Vledder, called from the class Xnl (xnl4v5.cpp), with
 * the declarations in xnl4v5_main.h. Fourth stage of the translation of the Xnl
 * library, which is kept as a separate library (namespace xnl4v5, CMake target
 * xnl4v5_lib). The routines, their use, and the parts of the WW3 code that are
 * kept for review are described below. The possible bugs that are kept are also
 * marked with a "Possible bug" comment at the corresponding lines of code
 * below.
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
 * Kept as in the WW3 code (please review, see the code below for details):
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
 * Floating point: all computations are in single precision, as in the
 * Fortran code. The power x**2 is evaluated as x * x, as gfortran does. The
 * order of all operations follows the Fortran expressions.
 *
 * References:
 * - Herterich, K. and K. Hasselmann, 1980: A similarity relation for the
 *   nonlinear energy transfer in a finite-depth gravity-wave spectrum. J.
 *   Fluid Mech., 97, 215-224.
 * - Komen, G. J., L. Cavaleri, M. Donelan, K. Hasselmann, S. Hasselmann and
 *   P. A. E. M. Janssen, 1994: Dynamics and Modelling of Ocean Waves.
 *   Cambridge University Press (WAM depth scaling).
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section NL2.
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
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5_main.h"
#include "xnl4v5_physics.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace xnl4v5 {

namespace {

// --- Constants --------------------------------------------------------------
/// Lower limit of k d in the WAM depth scaling (Q_DSCALE).
constexpr float kMinimumKd = 0.5F;

/// Factor of the mean wavenumber in the WAM depth scaling (Q_DSCALE).
constexpr float kMeanWavenumberFactor = 0.75F;

/// Coefficients of the WAM depth scale factor 1 + a/x (1 - b x) exp(-c x).
constexpr float kScaleA = 5.5F;
constexpr float kScaleB = 5.0F / 6.0F; ///< See kScaleA (5./6. in Fortran).
constexpr float kScaleC = 5.0F / 4.0F; ///< See kScaleA (5./4. in Fortran).

} // namespace

// --- compute_q_dscale -------------------------------------------------------
/**
 * @brief WAM depth scale factor of the nonlinear transfer (Q_DSCALE).
 * @details Translation of Q_DSCALE of mod_xnl4v5.f90. The mean wavenumber is
 * km = (S0 / Sk)**2, with S0 the integral of the action density and Sk the
 * integral of the action density divided by sqrt(k). With x = max(0.5, 0.75
 * km d), the scale factor is 1 + 5.5/x (1 - 5x/6) exp(-5x/4). For a total
 * action that is not positive, the scale factor is 1.
 *
 * Kept as in the WW3 code (please review): the directional step is the
 * difference of the first two directions, so that at least two directions
 * are needed (the Fortran code reads beyond its array for one direction).
 * The step cancels in the mean wavenumber.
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
 * @author Code Heritage: Translated from Xnl Q_DSCALE by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float compute_q_dscale(const std::span<const float> action,
                       const std::span<const float> sigma,
                       const std::span<const float> direction,
                       const float depth, const float gravity) noexcept {
  const std::size_t nsig = sigma.size();
  std::vector<float> dsigma(nsig, 0.0F);
  compute_z_steps(sigma, dsigma);
  const float delta = direction[1] - direction[0];

  float sum0 = 0.0F;
  float sumk = 0.0F;
  for (std::size_t isig = 0; isig < nsig; ++isig) {
    const float kk = compute_z_wnumb(sigma[isig], depth, gravity);
    const float sqkk = std::sqrt(kk);
    for (std::size_t iang = 0; iang < direction.size(); ++iang) {
      const float dnn = action[isig + (nsig * iang)] * dsigma[isig] * delta;
      sum0 = sum0 + dnn;
      sumk = sumk + (1.0F / sqkk * dnn);
    }
  }

  if (sum0 > 0.0F) {
    const float ratio = sum0 / sumk;
    const float kms = ratio * ratio;
    const float kd = std::max(kMinimumKd, kMeanWavenumberFactor * kms * depth);
    return 1.0F +
           (kScaleA / kd * (1.0F - (kScaleB * kd)) * std::exp(-(kScaleC * kd)));
  }
  return 1.0F;
}

// --- compute_q_chkcons ------------------------------------------------------
/**
 * @brief Integrals of the transfer for the conservation laws (Q_CHKCONS).
 * @details Translation of Q_CHKCONS of mod_xnl4v5.f90. The transfer of action
 * is integrated over the wavenumber bins (Q_DK) and directional bins
 * (Q_DELTA), and multiplied by sigma (energy) and by the wavenumber vector
 * (momentum).
 *
 * Kept as in the WW3 code (please review): the loops run over the module
 * dimensions NKQ and NAQ of the Xnl library, not over the dimensions NK and
 * NDIR of the transfer array. These are equal in the Xnl library. The C++
 * code keeps the leading dimension NK for the addressing.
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
 * @author Code Heritage: Translated from Xnl Q_CHKCONS by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
ConservationSums compute_q_chkcons(const std::span<const float> transfer,
                                   const std::size_t leading_dimension,
                                   const ConservationGrid &grid) noexcept {
  ConservationSums sums;
  const auto nkq = static_cast<std::size_t>(grid.num_wavenumbers);
  const auto naq = static_cast<std::size_t>(grid.num_directions);
  // Possible bug: loops over NKQ and NAQ instead of the array dimensions
  for (std::size_t ik = 0; ik < nkq; ++ik) {
    const float qq = grid.direction_step * grid.wavenumber_step[ik];
    const float kk = grid.wavenumber[ik];
    for (std::size_t ia = 0; ia < naq; ++ia) {
      const float aa = transfer[ik + (leading_dimension * ia)];
      const float ee = aa * grid.frequency[ik];
      const float momx = aa * kk * std::cos(grid.direction[ia]);
      const float momy = aa * kk * std::sin(grid.direction[ia]);
      sums.action = sums.action + (aa * qq);
      sums.energy = sums.energy + (ee * qq);
      sums.momentum_x = sums.momentum_x + (momx * qq);
      sums.momentum_y = sums.momentum_y + (momy * qq);
    }
  }
  return sums;
}

} // namespace xnl4v5
