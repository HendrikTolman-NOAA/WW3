/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLD2_ww3.cpp
 * @brief Implementation of the diagnostic wind stress of Donelan et al. (2012)
 * (FLD2) for WAVEWATCH IV (WW4).
 * @details Translation of W3FLD2 and WND2SAT of w3fld2md.F90 (declarations in
 * FLD2_ww3.h). The Fortran routines W3FLD2 and WND2SAT are wrappers of the C
 * interfaces. The routines APPENDTAIL, SIG2WN and WND2Z0M of FLD1
 * (FLD1_ww3.cpp) are called directly. INFLD, which copies the settings of
 * the tail, stays in the Fortran module w3fld1md.F90.
 *
 * Method: the diagnostic wind stress follows Donelan et al. (2012). The
 * spectrum is extended with a tail to wavenumbers of 366 rad/m (APPENDTAIL of
 * FLD1, with the saturation level constant or from the wind with the WND2SAT
 * of FLD2). The wave-induced (form) stress is the integral over the spectrum
 * of the growth rate A1 (U - c) |U - c| (rho_a / rho_w) k / c, with the wind U
 * in the direction of the wave at the height min(pi / k, 20 m) of the
 * logarithmic profile of the guessed u*, and A1 = 0.11 for waves slower than
 * the wind, 0.01 for faster waves and 0.1 for waves against the wind. The
 * viscous stress comes from the drag of the smooth-wall law, reduced with the
 * ratio of the smooth to the form drag. The friction velocity is iterated
 * until the guess and the result differ less than 0.01 percent (at most 19
 * passes). CHARN is the Charnock parameter from the viscous stress. If the
 * drag coefficient is outside 5E-4 to 1E-2, or the iteration ends more than 5
 * percent from convergence, the bulk stress of the HWRF (WND2Z0M) is used.
 *
 * Input and output spectrum: A(k,theta) is the wave action density spectrum
 * used internally by WW3, in Fortran order (1-D index ith + nth * ik, both
 * 0-based). The variance spectrum is E = sigma A.
 *
 * Changes from the Fortran code:
 * - The messages of W3FLD2 ("Stress not converged" and "W3FLD2 failed, using
 *   bulk stress" with the calculated wind, CD and u*) are not written; the
 *   status and the values of the result (Fld2Output) are set for the Fortran
 *   wrapper, which writes the same messages with the same values.
 * - The S switch code (subroutine tracing) is removed. The unused argument
 *   RIB (bulk Richardson number), the code for winds at heights other than
 *   10 m that is switched off (HEIGHTFLG is always false, so that the loops
 *   over the wind iteration and over ITTOT = 1 are done once) and the unused
 *   variables of that code are not kept.
 * - The assignment UST = -999 when the iteration does not converge is not
 *   kept, as UST is always overwritten with the last u* after the iteration.
 * - If the extended spectrum has less than 6 wavenumbers (the transition
 *   indices would be outside the arrays), no result is computed and the
 *   status is kGridTooSmall, as in FLD1.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: the iteration is only set up for winds at 10 m. The wind
 *   at ZWND is used as the 10 m wind and the roughness length of the
 *   iteration is that of 10 m, while the first guess of u* and the bulk stress
 *   use ZWND. In WW3 the wind height is ZWIND of the grid (10 m by default).
 * - Possible bug: for Tail_Choice other than 0 and 1, the saturation level
 *   SAT is not set in the Fortran code (the C++ code uses zero), as in FLD1.
 *   The input of ww3_grid does not check TAILTYPE.
 * - Possible bug (Fortran wrapper): INFLD is only called in the first call,
 *   so that with several grids (ww3_multi) the tail settings of the first
 *   grid are used for all grids, as in FLD1.
 * - Possible bug: the growth rate A1 keeps its previous value (not set at the
 *   first use) if the projected wind is NaN.
 * - Possible bug: the roughness length of a converged result is computed
 *   from the guess of u* of the last pass, not from the final u*.
 * - Possible bug: if the iteration does not converge (more than 5 percent
 *   after 19 passes), and for the bulk stress in general, CHARN and the
 *   viscous stress are those of the rejected solution.
 * - The update of the guess of u* (USTRA = USTRB * 0.5 + USTRB * 0.5) has no
 *   relaxation, although the expression suggests one. A result 0.01 to 5
 *   percent from convergence after 19 passes is accepted without a message.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**3.0) are evaluated with std::pow in single
 * precision (powf), x**2 and x**2.0 as x * x, and constant integer powers
 * with the multiplications of gfortran ((x * x) * x and (x * x) * (x * x)).
 * MAX and MIN with a constant c are std::max(c, x) and std::min(c, x), and
 * the order of the operations follows the Fortran expressions.
 *
 * References:
 * - Donelan, M. A., M. Curcic, S. S. Chen and A. K. Magnusson, 2012: Modeling
 *   waves and wind stress. J. Geophys. Res., 117, C00J23.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section FLD2.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3fld2md.F90
 * (W3FLD2, WND2SAT) by B. G. Reichl, with contributions by J. Meixner and
 * X. Chen.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */

// Local
#include "FLD2_ww3.h"

#include "FLD1_ww3.h"

// System
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_fld2 {

namespace {

/// Kinematic viscosity of air (NU).
constexpr float kViscosity = 0.105F / 10000.0F;
/// Factor of the roughness length of the smooth-wall law (0.132 NU).
constexpr float kSmoothRoughness = 0.132F * kViscosity;
/// Height of the wind of the stress iteration (10 m).
constexpr float kReferenceHeight = 10.0F;
/// Largest height at which the waves feel the wind (m).
constexpr float kMaxWindHeight = 20.0F;
/// Largest wavenumber of the extended spectrum in rad/m.
constexpr float kMaxWavenumber = 366.0F;
/// Relative accuracy of the roughness length of the smooth-wall law,
/// 10.0**(-4).
constexpr float kSmoothLawAccuracy = 1.0E-4F;
/// Iteration limit of the smooth-wall law (COUNT < 10, from 1).
constexpr int kSmoothLawLimit = 10;
/// Iteration limit of the stress (ITS < 20, from 2).
constexpr int kStressLimit = 20;
/// Convergence of u* in percent.
constexpr float kConvergedPercent = 0.01F;
/// Error of u* in percent above which the iteration has failed.
constexpr float kFailedPercent = 5.0F;
/// Smallest number of wavenumbers of the extended spectrum.
constexpr int kMinWavenumbers = 6;

// --- Series -----------------------------------------------------------------
/**
 * @brief One-dimensional array of single precision values with the
 * one-based index of the Fortran code.
 */
class Series {
public:
  /**
   * @brief Series of zeros.
   * @param size Number of values.
   */
  explicit Series(const std::size_t size) : data_(size, 0.0F) {}

  /**
   * @brief Value with a one-based index.
   * @param index The index (1 to size).
   * @return Reference to the value.
   */
  [[nodiscard]] float &operator()(const int index) noexcept {
    return data_[static_cast<std::size_t>(index - 1)];
  }

  /**
   * @brief Value with a one-based index.
   * @param index The index (1 to size).
   * @return The value.
   */
  [[nodiscard]] float operator()(const int index) const noexcept {
    return data_[static_cast<std::size_t>(index - 1)];
  }

  /**
   * @brief All values.
   * @return Non-owning view of the values.
   */
  [[nodiscard]] std::span<const float> values() const noexcept { return data_; }

private:
  std::vector<float> data_; ///< The values.
};

// --- real_cube --------------------------------------------------------------
/**
 * @brief x**3.0 with the real exponent 3.0 (powf), as gfortran.
 * @param x The value.
 * @return x to the power 3.
 */
float real_cube(const float x) noexcept { return std::pow(x, 3.0F); }

// --- Extended ---------------------------------------------------------------
/**
 * @brief Extended spectrum and wavenumber grid of W3FLD2 (part 1).
 */
struct Extended {
  int nkt;                ///< Number of wavenumbers of the extended grid.
  Series wn;              ///< Wavenumbers (WN).
  Series dwn;             ///< Wavenumber steps (DWN).
  Series cp;              ///< Phase speeds (CP).
  Series sig;             ///< Radian frequencies (SIG2).
  std::vector<float> spc; ///< Variance spectrum SPC2(NKT, NTH).

  /**
   * @brief Value of the spectrum at a wavenumber and a direction.
   * @param ik The wavenumber index (1 to nkt).
   * @param ith The direction index (1 to nth).
   * @return Reference to the value.
   */
  [[nodiscard]] float &spectrum(const int ik, const int ith) noexcept {
    return spc[static_cast<std::size_t>(ik - 1) +
               (static_cast<std::size_t>(nkt) *
                static_cast<std::size_t>(ith - 1))];
  }

  /**
   * @brief Value of the spectrum at a wavenumber and a direction.
   * @param ik The wavenumber index (1 to nkt).
   * @param ith The direction index (1 to nth).
   * @return The value.
   */
  [[nodiscard]] float spectrum(const int ik, const int ith) const noexcept {
    return spc[static_cast<std::size_t>(ik - 1) +
               (static_cast<std::size_t>(nkt) *
                static_cast<std::size_t>(ith - 1))];
  }
};

// --- extended_size ----------------------------------------------------------
/**
 * @brief Number of wavenumbers of the extended grid (to 366 rad/m).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param depth Water depth.
 * @param grid Settings and constants.
 * @return NKT.
 */
int extended_size(const std::span<const float> frequency, const float depth,
                  const Fld1Grid &grid) noexcept {
  float kmax = ww4_fld1::compute_sig2wn(
      frequency[static_cast<std::size_t>(grid.nk - 1)], depth, grid.grav);
  int nkt = grid.nk;
  while (kmax < kMaxWavenumber) {
    ++nkt;
    kmax = kmax * (grid.xfr * grid.xfr);
  }
  return nkt;
}

// --- build_extended ---------------------------------------------------------
/**
 * @brief The extended wavenumber grid with the central differences of the
 * wavenumbers, and the variance spectrum with the k^-3 tail (part 1 of
 * W3FLD2).
 * @param action_density Action density A(ith, ik).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param depth Water depth.
 * @param nkt Number of wavenumbers of the extended grid.
 * @param grid Settings and constants.
 * @return The extended grid and spectrum.
 */
Extended build_extended(const std::span<const float> action_density,
                        const std::span<const float> frequency,
                        const float depth, const int nkt,
                        const Fld1Grid &grid) {
  const auto nktz = static_cast<std::size_t>(nkt);
  const auto nth = static_cast<std::size_t>(grid.nth);
  Extended e{
      .nkt = nkt,
      .wn = Series(nktz),
      .dwn = Series(nktz),
      .cp = Series(nktz),
      .sig = Series(nktz),
      .spc = std::vector<float>(nktz * nth, 0.0F),
  };
  const int nk = grid.nk;
  for (int k = 1; k <= nk; ++k) {
    const float sigma = frequency[static_cast<std::size_t>(k - 1)];
    e.wn(k) = ww4_fld1::compute_sig2wn(sigma, depth, grid.grav);
    e.cp(k) = sigma / e.wn(k);
    e.sig(k) = sigma;
  }
  for (int k = nk + 1; k <= nkt; ++k) {
    e.sig(k) = e.sig(k - 1) * grid.xfr;
    e.wn(k) = ww4_fld1::compute_sig2wn(e.sig(k), depth, grid.grav);
    e.cp(k) = e.sig(k) / e.wn(k);
  }
  for (int k = 2; k <= nkt - 1; ++k) {
    e.dwn(k) = (e.wn(k + 1) - e.wn(k - 1)) / 2.0F;
  }
  const float xfr2 = grid.xfr * grid.xfr;
  e.dwn(1) = (e.wn(2) - (e.wn(1) / xfr2)) / 2.0F;
  e.dwn(nkt) = ((e.wn(nkt) * xfr2) - e.wn(nkt - 1)) / 2.0F;
  // Variance spectrum E = sigma A, and the k^-3 tail
  for (int k = 1; k <= nk; ++k) {
    for (int ith = 1; ith <= grid.nth; ++ith) {
      e.spectrum(k, ith) =
          action_density[(static_cast<std::size_t>(k - 1) * nth) +
                         static_cast<std::size_t>(ith - 1)] *
          frequency[static_cast<std::size_t>(k - 1)];
    }
  }
  for (int k = nk + 1; k <= nkt; ++k) {
    for (int ith = 1; ith <= grid.nth; ++ith) {
      e.spectrum(k, ith) =
          (e.spectrum(nk, ith) * real_cube(e.wn(nk))) / real_cube(e.wn(k));
    }
  }
  return e;
}

// --- tail_indices -----------------------------------------------------------
/**
 * @brief Indices of the wavenumbers of the tail transitions (part 1c of
 * W3FLD2).
 * @param e The extended grid.
 * @param input Peak frequency and depth.
 * @param grid Settings and constants.
 * @return KA1, KA2 and KA3.
 */
ww4_fld1::TailIndices tail_indices(const Extended &e, const Fld1Input &input,
                                   const Fld1Grid &grid) noexcept {
  const int nkt = e.nkt;
  const float omega = input.fpi * grid.tpi;
  const float ktaila = ww4_fld1::compute_sig2wn(omega * grid.tail_ratio1,
                                                input.depth, grid.grav);
  const float ktailb = ww4_fld1::compute_sig2wn(omega * grid.tail_ratio2,
                                                input.depth, grid.grav);
  const float ktailc = ktailb * 2.0F;
  int ka1 = 2; // The first wavenumber is not modified
  while (ktaila >= e.wn(ka1) && ka1 < nkt - 6) {
    ++ka1;
  }
  int ka2 = ka1 + 2;
  while (ktailb >= e.wn(ka2) && ka2 < nkt - 4) {
    ++ka2;
  }
  int ka3 = ka2 + 2;
  while (ktailc >= e.wn(ka3) && ka3 < nkt - 2) {
    ++ka3;
  }
  return ww4_fld1::TailIndices{.ka1 = ka1, .ka2 = ka2, .ka3 = ka3};
}

// --- growth_rate ------------------------------------------------------------
/**
 * @brief Growth rate A1 of a wave component.
 * @details 0.11 for waves slower than the projected wind, 0.01 for faster
 * waves, and 0.1 for waves against the wind. The previous value is kept if
 * the projected wind is NaN.
 * @param projected Wind in the direction of the wave.
 * @param phase_speed Phase speed of the wave.
 * @param previous Previous value (A1 is a variable of the loop).
 * @return A1.
 */
float growth_rate(const float projected, const float phase_speed,
                  const float previous) noexcept {
  if (projected > phase_speed) {
    return 0.11F; // waves slower than the wind
  }
  if (projected >= 0.0F && projected <= phase_speed) {
    return 0.01F; // waves faster than the wind
  }
  if (projected < 0.0F) {
    return 0.1F; // waves against the wind
  }
  return previous;
}

// --- FormStress -------------------------------------------------------------
/**
 * @brief Wave-induced (form) stress (TAUXW, TAUYW).
 */
struct FormStress {
  float tauxw; ///< x component.
  float tauyw; ///< y component.
};

// --- form_stress ------------------------------------------------------------
/**
 * @brief Integral of the wave-induced stress over the extended spectrum.
 * @param e The extended grid and spectrum.
 * @param ustra Guess of the friction velocity (USTRA).
 * @param z0 Roughness length of the guess.
 * @param wind_direction Direction of the wind.
 * @param[in,out] a1 Growth rate of the last component (A1).
 * @param input Air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 * @return The form stress.
 */
FormStress form_stress(const Extended &e, const float ustra, const float z0,
                       const float wind_direction, float &a1,
                       const Fld1Input &input, const Fld1Grid &grid,
                       const std::span<const float> direction) noexcept {
  FormStress stress{.tauxw = 0.0F, .tauyw = 0.0F};
  for (int k = 1; k <= e.nkt; ++k) {
    // Waves feel the wind at a height related to the wavelength
    const float wnd_z = std::min(kMaxWindHeight, grid.pi / e.wn(k));
    const float wnd_z_mag = (ustra / grid.kappa) * std::log(wnd_z / z0);
    float tauintx = 0.0F;
    float tauinty = 0.0F;
    for (int ith = 1; ith <= grid.nth; ++ith) {
      const float theta = direction[static_cast<std::size_t>(ith - 1)];
      const float projected = wnd_z_mag * std::cos(wind_direction - theta);
      a1 = growth_rate(projected, e.cp(k), a1);
      const float wnd_effect = projected - e.cp(k);
      const float scin =
          (((((a1 * wnd_effect) * std::abs(wnd_effect)) * input.dair) /
            grid.dwat) *
           e.wn(k)) /
          e.cp(k);
      const float spc = e.spectrum(k, ith);
      tauintx =
          tauintx + ((((spc * scin) * std::cos(theta)) * e.sig(k)) * grid.dth);
      tauinty =
          tauinty + ((((spc * scin) * std::sin(theta)) * e.sig(k)) * grid.dth);
    }
    stress.tauxw = stress.tauxw + ((grid.dwat * e.dwn(k)) * tauintx);
    stress.tauyw = stress.tauyw + ((grid.dwat * e.dwn(k)) * tauinty);
  }
  return stress;
}

// --- smooth_drag ------------------------------------------------------------
/**
 * @brief Drag coefficient of the viscous stress (CDS): the smooth-wall law,
 * reduced with the ratio of the smooth to the form drag.
 * @param magnitude Wind speed (as the 10 m wind).
 * @param uref Wind speed at the reference height (UREF).
 * @param cdf Drag coefficient of the form stress (CDF).
 * @param kappa von Karman constant.
 * @return CDS.
 */
float smooth_drag(const float magnitude, const float uref, const float cdf,
                  const float kappa) noexcept {
  float ustsm = 0.0F;
  float z02 = 0.001F;
  bool iterate = !(uref < 0.01F);
  int count = 1;
  // Roughness length of the smooth-wall law
  while (iterate && count < kSmoothLawLimit) {
    const float z01 = z02;
    ustsm = (kappa * magnitude) / std::log(kReferenceHeight / z01);
    z02 = kSmoothRoughness / ustsm;
    iterate = !(std::abs((z02 / z01) - 1.0F) < kSmoothLawAccuracy);
    ++count;
  }
  float cds = (ustsm * ustsm) / (magnitude * magnitude);
  // Smooth drag adjustment based on the full drag
  cds = (cds / 3.0F) * (1.0F + ((2.0F * cds) / (cds + cdf)));
  return cds;
}

// --- Iteration --------------------------------------------------------------
/**
 * @brief Result of the iteration of the stress (part 2 of W3FLD2).
 */
struct Iteration {
  float ustrb;    ///< Friction velocity of the last pass (USTRB).
  float taux;     ///< Total stress, x component (TAUX).
  float tauy;     ///< Total stress, y component (TAUY).
  float taunux;   ///< Viscous stress, x component (TAUNUX).
  float tauny;    ///< Viscous stress, y component (TAUNUY).
  float z0;       ///< Roughness length of the last pass (Z0).
  bool converged; ///< False if the error is 5 percent or more (NO_ERR).
};

// --- iterate_stress ---------------------------------------------------------
/**
 * @brief Iteration of the friction velocity from the form and viscous
 * stresses.
 * @param e The extended grid and spectrum.
 * @param first_guess First guess of the friction velocity (USTRA).
 * @param uref Wind speed at the reference height (UREF).
 * @param wind_direction Direction of the wind (UREFD).
 * @param input Air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 * @return The stresses, u* and z0 of the last pass, and the convergence.
 */
Iteration iterate_stress(const Extended &e, const float first_guess,
                         const float uref, const float wind_direction,
                         const Fld1Input &input, const Fld1Grid &grid,
                         const std::span<const float> direction) noexcept {
  // The wind at the reference height is used as the 10 m wind
  const float magnitude = uref;
  Iteration it{
      .ustrb = 0.0F,
      .taux = 0.0F,
      .tauy = 0.0F,
      .taunux = 0.0F,
      .tauny = 0.0F,
      .z0 = 0.0F,
      .converged = true,
  };
  float ustra = first_guess;
  float a1 = 0.0F;
  int its = 1;
  bool iterate = true;
  while (iterate) {
    // z0 from the guessed stress and the wind speed
    it.z0 = kReferenceHeight / std::exp((grid.kappa * magnitude) / ustra);
    const FormStress form = form_stress(e, ustra, it.z0, wind_direction, a1,
                                        input, grid, direction);
    const float cdf =
        (std::sqrt((form.tauxw * form.tauxw) + (form.tauyw * form.tauyw)) /
         input.dair) /
        (magnitude * magnitude);
    const float cds = smooth_drag(magnitude, uref, cdf, grid.kappa);
    // Viscous stress from the smooth drag, and the total stress
    it.taunux = ((input.dair * cds) * (magnitude * magnitude)) *
                std::cos(wind_direction);
    it.tauny = ((input.dair * cds) * (magnitude * magnitude)) *
               std::sin(wind_direction);
    it.taux = it.taunux + form.tauxw;
    it.tauy = it.tauny + form.tauyw;
    it.ustrb = std::sqrt(std::sqrt((it.tauy * it.tauy) + (it.taux * it.taux)) /
                         input.dair);
    // Checking u*: ustra is the guess, ustrb the result
    const float b1 = ustra - it.ustrb;
    const float b2 = (ustra + it.ustrb) / 2.0F;
    ++its;
    const float error = std::abs((b1 * 100.0F) / b2);
    iterate = error >= kConvergedPercent && its < kStressLimit;
    if (iterate) {
      ustra = (it.ustrb * 0.5F) + (it.ustrb * 0.5F);
    } else if (error >= kFailedPercent) {
      it.converged = false;
    }
  }
  return it;
}

// --- finish -----------------------------------------------------------------
/**
 * @brief Results of W3FLD2 from the iteration, with the fail-safe to the
 * bulk stress (part 3 of W3FLD2).
 * @param it Result of the iteration.
 * @param uref Wind speed at the reference height (UREF).
 * @param wind_direction Direction of the wind (UREFD).
 * @param input Height of the wind.
 * @param grid Settings and constants.
 * @return The results; the flags kNotConverged and kBulkStress are set.
 */
Fld2Output finish(const Iteration &it, const float uref,
                  const float wind_direction, const Fld1Input &input,
                  const Fld1Grid &grid) noexcept {
  Fld2Output out{
      .status = 0,
      .ust = it.ustrb,
      .ustd = std::atan2(it.tauy, it.taux),
      .z0 = it.z0,
      .taunux = it.taunux,
      .tauny = it.tauny,
      .charn = 0.0F,
      .cd = 0.0F,
      .ust_calc = it.ustrb,
  };
  out.cd = (out.ust * out.ust) / (uref * uref);
  out.charn =
      0.01F /
      std::sqrt(std::sqrt((it.taunux * it.taunux) + (it.tauny * it.tauny)) /
                (out.ust * out.ust));
  if (!it.converged) {
    out.status = kNotConverged;
  }
  // Written so that a NaN is unrealistic, as in the Fortran code
  const bool realistic_drag = (out.cd < 0.01F) && (out.cd > 0.0005F);
  if (!realistic_drag || !it.converged) {
    // Fail-safe to the bulk stress
    out.status = out.status + kBulkStress;
    out.z0 = ww4_fld1::compute_wnd2z0m(uref);
    out.ust = (uref * grid.kappa) / std::log(input.zwnd / out.z0);
    out.ustd = wind_direction;
  }
  return out;
}

/// Powers 2 to 4 of x with the multiplications of gfortran.
struct Powers {
  float p2; ///< (x * x).
  float p3; ///< ((x * x) * x).
  float p4; ///< ((x * x) * (x * x)).
};

/**
 * @brief The integer powers 2 to 4 of x as gfortran computes them.
 * @param x The value.
 * @return The powers.
 */
Powers integer_powers(const float x) noexcept {
  const float p2 = x * x;
  return Powers{.p2 = p2, .p3 = p2 * x, .p4 = p2 * p2};
}

} // namespace

// --- compute_wnd2sat --------------------------------------------------------
/**
 * @brief Saturation level of the tail from the 10 m wind (WND2SAT of FLD2).
 * @details Polynomials of the wind speed for the HWRF 2016 drag curve with ST4
 * physics, tuned for the method of Donelan et al. (2012) (degree 2 below 20
 * m/s, degree 4 up to 45 m/s and linear above), limited to 0.002 to 0.014.
 * The coefficients differ from those of the WND2SAT of FLD1.
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The 1-D saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 WND2SAT (w3fld2md.F90) by B. G.
 * Reichl and J. Meixner.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
float compute_wnd2sat(const float wind_10m) noexcept {
  const Powers w = integer_powers(wind_10m);
  float sat = 0.0F;
  if (wind_10m < 20.0F) {
    sat =
        ((-0.022919753482426E-3F * w.p2) + (0.960758623686446E-3F * wind_10m)) -
        0.084461041915030E-3F;
  } else if (wind_10m < 45.0F) {
    sat = (((((-0.000000006585745F * w.p4) + (0.000001058147954F * w.p3)) -
             (0.000065829151883F * w.p2)) +
            (0.001587028483595F * wind_10m)) -
           0.002857112191889F);
  } else {
    sat = (-0.000178498197241F * wind_10m) + 0.012706067280674F;
  }
  return std::min(0.014F, std::max(0.002F, sat));
}

// --- compute_w3fld2 ---------------------------------------------------------
/**
 * @brief Diagnostic wind stress from the wave spectrum (W3FLD2).
 * @details (1) The spectrum is extended with the tail, (2) the friction
 * velocity is iterated from the form stress of the spectrum and the viscous
 * stress of the smooth-wall law, and (3) the results are checked, with the
 * bulk stress as fail-safe, see the file description.
 * @param action_density Action density A(ith, ik) (size nk * nth).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param direction Directions TH(1:NTH) in rad.
 * @param grid Settings and constants.
 * @param input Peak frequency, wind, height, depth and air density.
 * @return The friction velocity and direction, the roughness length, the
 * viscous stress, the Charnock parameter and the status.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLD2 (w3fld2md.F90) by B. G.
 * Reichl, with contributions by J. Meixner and X. Chen.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
Fld2Output compute_w3fld2(const std::span<const float> action_density,
                          const std::span<const float> frequency,
                          const std::span<const float> direction,
                          const Fld1Grid &grid, const Fld1Input &input) {
  // Wind at the reference height, assumed to be the neutral 10 m wind for
  // the first guess of z0 and the level of the tail
  const float uref =
      std::sqrt((input.wndx * input.wndx) + (input.wndy * input.wndy));
  const float urefd = std::atan2(input.wndy, input.wndx);
  const float z01 = ww4_fld1::compute_wnd2z0m(uref);
  // Possible bug (kept): not set for other values of the method
  float saturation = 0.0F;
  if (grid.tail_choice == 0) {
    saturation = grid.tail_level;
  } else if (grid.tail_choice == 1) {
    saturation = compute_wnd2sat(uref);
  }
  // First guess of u*
  const float ustra = (uref * grid.kappa) / std::log(input.zwnd / z01);
  // 1. Extended spectrum with the tail
  const int nkt = extended_size(frequency, input.depth, grid);
  if (nkt < kMinWavenumbers) {
    return Fld2Output{
        .status = kGridTooSmall,
        .ust = 0.0F,
        .ustd = 0.0F,
        .z0 = 0.0F,
        .taunux = 0.0F,
        .tauny = 0.0F,
        .charn = 0.0F,
        .cd = 0.0F,
        .ust_calc = 0.0F,
    };
  }
  Extended e =
      build_extended(action_density, frequency, input.depth, nkt, grid);
  const ww4_fld1::TailIndices indices = tail_indices(e, input, grid);
  ww4_fld1::compute_appendtail(e.spc, e.wn.values(), nkt, indices, urefd,
                               saturation, grid, direction);
  // 2. Iteration of the stress
  const Iteration it =
      iterate_stress(e, ustra, uref, urefd, input, grid, direction);
  // 3. Results
  return finish(it, uref, urefd, input, grid);
}

} // namespace ww4_fld2

// Layout of the structure shared with the BIND(C) type of w3fld2md.F90
static_assert(std::is_standard_layout_v<Fld2Output>);
static_assert(sizeof(Fld2Output) == sizeof(int) + (8 * sizeof(float)));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3fld2_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld2::compute_w3fld2.
 * @details Bound in w3fld2md.F90 as BIND(C, name="w3fld2_cpp").
 * @param ASPC Action density (NK * NTH).
 * @param SIG Radian frequencies (NK).
 * @param TH Directions (NTH).
 * @param GRID Settings and constants (FLD1_GRID).
 * @param INPUT Peak frequency, wind, height, depth and air density (FLD1_IN).
 * @param[out] OUT Results and status (FLD2_OUT).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
int w3fld2_cpp(const float *const ASPC, const float *const SIG,
               const float *const TH, const Fld1Grid *const GRID,
               const Fld1Input *const INPUT, Fld2Output *const OUT) noexcept {
  const Fld1Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  try {
    *OUT = ww4_fld2::compute_w3fld2(
        std::span<const float>(ASPC, nk * nth), std::span<const float>(SIG, nk),
        std::span<const float>(TH, nth), grid, *INPUT);
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- wnd2sat_fld2_cpp -------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld2::compute_wnd2sat.
 * @details Bound in w3fld2md.F90 as BIND(C, name="wnd2sat_fld2_cpp").
 * @param WND10 Wind speed at 10 m.
 * @return The saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
float wnd2sat_fld2_cpp(const float WND10) noexcept {
  return ww4_fld2::compute_wnd2sat(WND10);
}

} // extern "C"
