/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file FLD1_ww3.cpp
 * @brief Implementation of the diagnostic wind stress of Reichl et al. (2014)
 * (FLD1) and its helper routines for WAVEWATCH IV (WW4).
 * @details Translation of W3FLD1, SIG2WN, WND2Z0M, WND2SAT and APPENDTAIL of
 * w3fld1md.F90 (declarations in FLD1_ww3.h). INFLD, which copies the settings
 * of the grid, stays in the Fortran module. The Fortran routines W3FLD1,
 * SIG2WN, WND2Z0M, WND2SAT and APPENDTAIL are wrappers of the C interfaces
 * (W3FLD1 for W3SRCE, the other routines for W3FLD2, which still is Fortran).
 *
 * Method: the diagnostic wind stress follows Reichl et al. (2014). The spectrum
 * is extended with a tail to wavenumbers of 366 rad/m (APPENDTAIL: a
 * saturation level, constant or from the wind (WND2SAT), with a transition
 * from the resolved spectrum and the direction turned from the peak direction
 * to the direction of the wind). The wave-induced stress is integrated from
 * the short to the long waves in the wave boundary layer, with the growth
 * coefficient CBETA (25 for waves slower than the wind, decreasing to -5 for
 * faster waves, and -25 for waves against the wind) and the local turbulent
 * stress. The viscous stress at the surface TAUNU is found with a Newton
 * iteration (finite differences in the two components) from the condition that
 * the wind profile of the wave boundary layer matches the wind at the height
 * ZWND. The first guess is the smooth-wall law. The friction velocity is the
 * square root of the stress over the air density, the roughness length follows
 * from the wind aligned with the stress, and CHARN is the Charnock parameter
 * from the viscous stress. If the results are unrealistic (CD outside 1E-4 to
 * 1E-2, or the stress more than 26 degrees from the wind), the bulk stress of
 * the HWRF (WND2Z0M) is used.
 *
 * Input and output spectrum: A(k,theta) is the wave action density spectrum
 * used internally by WW3, in Fortran order (1-D index ith + nth * ik, both
 * 0-based). The variance spectrum is E = sigma A.
 *
 * Changes from the Fortran code:
 * - The messages of W3FLD1 ("not converged" and "failed, will output bulk")
 *   are not written; the status of the result (Fld1Output) is set for the
 *   Fortran wrapper, which writes the same messages with the same values.
 * - The variables of the iteration are local. The settings and constants are
 *   passed in Fld1Grid. The module variables Tail_Choice, Tail_Level and
 *   Tail_transition_ratio1/2 and the routine INFLD stay in Fortran (they are
 *   also used by W3FLD2).
 * - The S switch code (subroutine tracing) is removed. The unused argument
 *   RIB (bulk Richardson number), the unused variables TAUT and the arrays
 *   TAUD, UP, VP, UP1, VP1, UPROF, VPROF as arrays (they are scalars or
 *   short-lived values) are not kept.
 * - The search of the top of the wave boundary layer (KB) is not computed, as
 *   KB is not used. In the Fortran code this search has no lower limit on
 *   KB; in the unit test with bounds checking it reached index 0.
 * - If the extended spectrum has less than 6 wavenumbers (the transition
 *   indices would be outside the arrays), no result is computed and the
 *   status is kGridTooSmall.
 * - APPENDTAIL returns an error code instead of stopping if the work arrays
 *   cannot be allocated; the Fortran wrapper writes a message and stops.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug: SIG2WN has no limit on the number of Newton iterations. It
 *   does not end for a depth of zero or less, or for a radian frequency of
 *   zero (not tested).
 * - Possible bug: for Tail_Choice other than 0 and 1, the saturation level
 *   SAT is not set in the Fortran code (the C++ code uses zero). The result
 *   of the Fortran code then depends on the content of memory (in the unit
 *   test it differed between two calls with the same input). The input of
 *   ww3_grid does not check TAILTYPE.
 * - Possible bug (Fortran wrapper): INFLD is only called in the first call,
 *   so that with several grids (ww3_multi) the tail settings of the first
 *   grid are used for all grids.
 * - Possible bug: the test for non-convergence (iteration 30 or more) comes
 *   before the test for convergence, so that a result that converges in the
 *   last pass is reported as not converged. The first branch of the update
 *   of the viscous stress (iteration < 2) cannot be reached, as the counter
 *   is 2 or more at that point.
 * - Possible bug: after non-convergence the viscous stress is set to zero
 *   and the friction velocity (-999) is overwritten, so that the Charnock
 *   parameter is 0.01 / 0 (infinite), unless the reset of the viscous stress
 *   at the end of the iteration is done. That reset depends on the direction
 *   of the wind (cos(direction) < 0 for the angle 0 of atan2(0, 0)).
 * - Possible bug: the bulk stress for unrealistic results replaces UST, USTD
 *   and Z0, but CHARN and the viscous stress are those of the rejected
 *   solution.
 * - Possible bug: the criterion for the direction of the stress in the
 *   iteration of the stress (CRIT2) is |dir - dir_old| 100 / (dir + dir_old)
 *   0.5 > 0.1, for angles in rad. The factor 0.5 multiplies, where the
 *   criterion for u* divides by 0.5, and the relative difference of angles
 *   depends on the coordinate direction. For stress directions in the third
 *   and fourth quadrant (the sum of the angles is negative) the criterion is
 *   never true.
 * - The growth coefficient CBETA keeps its previous value (not set at the
 *   first use) if the wave age is NaN.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**3.0, x**1.5) are evaluated with std::pow in
 * single precision (powf), x**2 and x**2.0 as x * x, and constant integer
 * powers with the multiplications of gfortran ((x * x) * x, (x * x) * (x * x),
 * ((x * x) * x) * (x * x) and ((x * x) * x) * ((x * x) * x)). SUM is a
 * sequential loop, MAX and MIN with a constant c are std::max(c, x) and
 * std::min(c, x), and the order of the operations follows the Fortran
 * expressions.
 *
 * References:
 * - Reichl, B. G., T. Hara and I. Ginis, 2014: Sea state dependence of the
 *   wind stress under hurricane winds. J. Geophys. Res. Oceans, 119,
 *   1706-1719.
 * - Reichl, B. G., D. Wang, T. Hara, I. Ginis and T. Kukulka, 2016: Impact of
 *   sea-state-dependent langmuir turbulence on the ocean response to a
 *   tropical cyclone. Mon. Wea. Rev., 144, 4569-4590.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section FLD1.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3fld1md.F90
 * (W3FLD1, SIG2WN, WND2Z0M, WND2SAT, APPENDTAIL) by B. G. Reichl, with
 * contributions by J. Meixner and X. Chen.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */

// Local
#include "FLD1_ww3.h"

// System
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_fld1 {

namespace {

/// Kinematic viscosity of air (NU).
constexpr float kViscosity = 0.105F / 10000.0F;
/// Ratio of the inner layer height to the wavelength (DELTA).
constexpr float kDelta = 0.03F;
/// Largest wavenumber of the extended spectrum in rad/m.
constexpr float kMaxWavenumber = 366.0F;
/// Limit of tanh(k d) for the use of the deep water relation in SIG2WN.
constexpr float kDeepWaterTanh = 0.99F;
/// Relative accuracy of the wavenumber in SIG2WN.
constexpr float kWavenumberAccuracy = 0.0001F;
/// Perturbation of the viscous stress for the Jacobian (DTX, DTY).
constexpr float kStressStep = 0.00005F;
/// Accuracy of the roughness length of the smooth-wall law, 10.0**(-6).
constexpr float kSmoothLawAccuracy = 1.0E-6F;
/// Number of iterations of the smooth-wall law (ITERATION > 5 stops).
constexpr int kSmoothLawIterations = 5;
/// Largest number of passes of the iteration of the stress (CTR < 10).
constexpr int kMaxStressPasses = 10;
/// Number of passes at which the iteration of the viscous stress stops.
constexpr int kMaxNewtonPasses = 30;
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

private:
  std::vector<float> data_; ///< The values.
};

// --- Spectrum ---------------------------------------------------------------
/**
 * @brief Two-dimensional array INSPC(NKT, NTH) with the one-based indices of
 * the Fortran code (wavenumber index first), in a span or in a vector.
 */
class Spectrum {
public:
  /**
   * @brief Spectrum of zeros.
   * @param nkt Number of wavenumbers.
   * @param nth Number of directions.
   */
  Spectrum(const int nkt, const int nth)
      : nkt_(static_cast<std::size_t>(nkt)),
        data_(static_cast<std::size_t>(nkt) * static_cast<std::size_t>(nth),
              0.0F) {}

  /**
   * @brief Value at a wavenumber and a direction.
   * @param ik The wavenumber index (1 to nkt).
   * @param ith The direction index (1 to nth).
   * @return Reference to the value.
   */
  [[nodiscard]] float &operator()(const int ik, const int ith) noexcept {
    return data_[static_cast<std::size_t>(ik - 1) +
                 (nkt_ * static_cast<std::size_t>(ith - 1))];
  }

  /**
   * @brief Value at a wavenumber and a direction.
   * @param ik The wavenumber index (1 to nkt).
   * @param ith The direction index (1 to nth).
   * @return The value.
   */
  [[nodiscard]] float operator()(const int ik, const int ith) const noexcept {
    return data_[static_cast<std::size_t>(ik - 1) +
                 (nkt_ * static_cast<std::size_t>(ith - 1))];
  }

private:
  std::size_t nkt_;         ///< Number of wavenumbers.
  std::vector<float> data_; ///< The values.
};

// --- real_cube --------------------------------------------------------------
/**
 * @brief x**3.0 with the real exponent 3.0 (powf), as gfortran.
 * @param x The value.
 * @return x to the power 3.
 */
float real_cube(const float x) noexcept { return std::pow(x, 3.0F); }

// --- Powers -----------------------------------------------------------------
/**
 * @brief Constant integer powers x**n of WND2Z0M and WND2SAT with the
 * multiplications of gfortran.
 */
struct Powers {
  float p2; ///< (x * x).
  float p3; ///< ((x * x) * x).
  float p4; ///< ((x * x) * (x * x)).
  float p5; ///< (((x * x) * x) * (x * x)).
  float p6; ///< (((x * x) * x) * ((x * x) * x)).
};

/**
 * @brief The integer powers 2 to 6 of x as gfortran computes them.
 * @param x The value.
 * @return The powers.
 */
Powers integer_powers(const float x) noexcept {
  const float p2 = x * x;
  const float p3 = p2 * x;
  return Powers{
      .p2 = p2,
      .p3 = p3,
      .p4 = p2 * p2,
      .p5 = p3 * p2,
      .p6 = p3 * p3,
  };
}

} // namespace

// --- compute_sig2wn ---------------------------------------------------------
/**
 * @brief Wavenumber of a radian frequency at a depth (SIG2WN).
 * @details Deep water relation k = sigma^2 / g if tanh(k d) >= 0.99, otherwise
 * the Newton iteration of the dispersion relation g k tanh(k d) = sigma^2 from
 * the deep water value, until the relative step is below 1E-4.
 * @param sig Radian frequency (rad/s).
 * @param depth Water depth.
 * @param grav Acceleration of gravity.
 * @return The wavenumber.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 SIG2WN (w3fld1md.F90) by B. G.
 * Reichl and X. Chen.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float compute_sig2wn(const float sig, const float depth,
                     const float grav) noexcept {
  float wn1 = (sig * sig) / grav;
  float wn2 = wn1;
  if (std::tanh(wn1 * depth) < kDeepWaterTanh) {
    bool iterate = true;
    // Possible bug (kept): no limit of the number of iterations
    while (iterate) {
      const float kd = wn1 * depth;
      const float tanh_kd = std::tanh(kd);
      const float cosh_kd = std::cosh(kd);
      const float fk = ((grav * wn1) * tanh_kd) - (sig * sig);
      const float fk_slp =
          (grav * tanh_kd) + (((grav * wn1) * depth) / (cosh_kd * cosh_kd));
      wn2 = wn1 - (fk / fk_slp);
      if (std::abs(wn2 - wn1) / wn1 < kWavenumberAccuracy) {
        iterate = false;
      } else {
        wn1 = wn2;
      }
    }
  }
  return wn2;
}

// --- compute_wnd2z0m --------------------------------------------------------
/**
 * @brief Bulk roughness length of the 10 m wind of the HWRF (WND2Z0M).
 * @details The roughness length of znot_m_v1 (a piece-wise polynomial of the
 * wind speed up to 85 m/s: quadratic up to 5 m/s, linear in U^2 up to 10 m/s,
 * and polynomials of degree 6 up to 60 m/s and above) and the reduction of the
 * drag coefficient of znot_wind10m for icoef_sf = 4 (a factor 0.99 up to 20
 * m/s, decreasing linearly to 0.75 at 45 m/s and 0.75 above).
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The roughness length z0 (m).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 WND2Z0M (w3fld1md.F90) by B. G.
 * Reichl and J. Meixner, from the routines znot_m_v1 (B. Thomas) and
 * znot_wind10m (W. Wang) of the HWRF.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float compute_wnd2z0m(const float wind_10m) noexcept {
  constexpr float kHeight = 10.0F;
  const float u10 = std::min(wind_10m, 85.0F);
  const Powers u = integer_powers(u10);
  float z0 = 0.0F;
  if (u10 <= 5.0F) {
    const float poly = (7.59E-4F * u.p2) + (2.46E-2F * u10);
    z0 = (0.0185F / 9.8F) * (poly * poly);
  } else if (u10 > 5.0F && u10 < 10.0F) {
    z0 = (0.00000235F * (u.p2 - 25.0F)) + 3.805129199617346E-05F;
  } else if (u10 >= 10.0F && u10 < 60.0F) {
    z0 = (((((((-0.0010745704660847233F) + (0.00044745137674732834F * u10)) +
              (-6.508676881906914E-05F * u.p2)) +
             (4.507055294438727E-06F * u.p3)) +
            (-1.331896578363359E-07F * u.p4)) +
           (1.7398510865876079E-09F * u.p5)) +
          (-8.367276172397277E-12F * u.p6));
  } else {
    z0 = ((((((0.0406766967657759F + (-0.0013914681964973246F * u10)) +
              (7.107636825694182E-06F * u.p2)) +
             (1.7648562021709124E-07F * u.p3)) +
            (-3.329705958751961E-10F * u.p4)) +
           (-3.2260663894433345E-11F * u.p5)) +
          (2.1151080765239772E-13F * u.p6));
  }
  // Drag coefficient at the height of the wind, and its reduction
  const float log_ratio = std::log(kHeight / z0);
  const float tmp = (0.4F * 0.4F) / (log_ratio * log_ratio);
  float reduction = 0.75F;
  if (u10 < 20.0F) {
    reduction = 0.99F;
  } else if (u10 < 45.0F) {
    reduction = 0.99F + (((u10 - 20.0F) * (0.75F - 0.99F)) / (45.0F - 20.0F));
  }
  return kHeight / std::exp(std::sqrt((0.4F * 0.4F) / (tmp * reduction)));
}

// --- compute_wnd2sat --------------------------------------------------------
/**
 * @brief Saturation level of the tail from the 10 m wind (WND2SAT of FLD1).
 * @details Polynomials of the wind speed for the HWRF 2016 drag curve with ST4
 * (degree 2 below 20 m/s, degree 4 up to 45 m/s and linear above), limited to
 * 0.002 to 0.014.
 * @param wind_10m Neutral wind speed at 10 m (m/s).
 * @return The 1-D saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 WND2SAT (w3fld1md.F90) by B. G.
 * Reichl and J. Meixner.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float compute_wnd2sat(const float wind_10m) noexcept {
  const Powers w = integer_powers(wind_10m);
  float sat = 0.0F;
  if (wind_10m < 20.0F) {
    sat = ((-0.000018541921682F * w.p2) + (0.000751515452434F * wind_10m)) +
          0.002466529381004F;
  } else if (wind_10m < 45.0F) {
    sat = (((((-0.000000009060349F * w.p4) + (0.000001276678367F * w.p3)) -
             (0.000068274393789F * w.p2)) +
            (0.001418180888868F * wind_10m)) +
           0.000262277682984F);
  } else {
    sat = (-0.000155976275073F * wind_10m) + 0.012027763023184F;
  }
  return std::min(0.014F, std::max(0.002F, sat));
}

namespace {

// --- row_mean ---------------------------------------------------------------
/**
 * @brief SUM(INSPC(K,:)) / MAX(REAL(NTH), 1.) of one wavenumber.
 * @param spectrum The spectrum.
 * @param ik The wavenumber index.
 * @param nth Number of directions.
 * @return The sequential sum over the directions divided by nth.
 */
float row_mean(const Spectrum &spectrum, const int ik, const int nth) noexcept {
  float sum = 0.0F;
  for (int ith = 1; ith <= nth; ++ith) {
    sum = sum + spectrum(ik, ith);
  }
  return sum / std::max(static_cast<float>(nth), 1.0F);
}

// --- wrap_angle -------------------------------------------------------------
/**
 * @brief Angle in the range 0 to 2 pi.
 * @param angle The angle.
 * @param tpi The value of 2 pi.
 * @return The angle plus or minus multiples of 2 pi.
 */
float wrap_angle(float angle, const float tpi) noexcept {
  while (angle < 0.0F) {
    angle = angle + tpi;
  }
  while (angle >= tpi) {
    angle = angle - tpi;
  }
  return angle;
}

// --- mean_angle -------------------------------------------------------------
/**
 * @brief Mean of the directions of equal maxima, across the 0 / 2 pi limit
 * if needed (part 2c of APPENDTAIL).
 * @param angle1 The directions in the range 0 to 2 pi (ANGLE1); modified.
 * @param grid Settings and constants.
 * @return The mean direction (before the final wrap).
 */
float mean_angle(std::vector<float> &angle1, const Fld1Grid &grid) noexcept {
  if (angle1.size() <= 1U) {
    return angle1[0];
  }
  float maxan = angle1[0];
  float minan = angle1[0];
  for (std::size_t i = 1; i < angle1.size(); ++i) {
    maxan = std::max(maxan, angle1[i]);
    minan = std::min(minan, angle1[i]);
  }
  if (maxan - minan > grid.pi) {
    for (float &angle : angle1) {
      if (maxan - angle > grid.pi) {
        angle = angle + grid.tpi;
      }
    }
  }
  float sum = 0.0F;
  for (const float angle : angle1) {
    sum = sum + angle;
  }
  return sum / std::max(static_cast<float>(angle1.size()), 1.0F);
}

// --- peak_direction ---------------------------------------------------------
/**
 * @brief Direction of the peak of the spectrum at one wavenumber, in the
 * range 0 to 2 pi (parts 2a to 2c of APPENDTAIL).
 * @details The directions of all bins that are equal to the maximum are
 * averaged (across the 0 / 2 pi limit if needed).
 * @param spectrum The spectrum.
 * @param ik The wavenumber index (KA2).
 * @param direction Directions TH(1:NTH).
 * @param grid Settings and constants.
 * @return The direction (ANGLE2).
 */
float peak_direction(const Spectrum &spectrum, const int ik,
                     const std::span<const float> direction,
                     const Fld1Grid &grid) {
  float maxang = 0.0F;
  for (int ith = 1; ith <= grid.nth; ++ith) {
    maxang = std::max(maxang, spectrum(ik, ith));
  }
  std::vector<float> angle1;
  for (int ith = 1; ith <= grid.nth; ++ith) {
    if (maxang == spectrum(ik, ith)) {
      angle1.push_back(
          wrap_angle(direction[static_cast<std::size_t>(ith - 1)], grid.tpi));
    }
  }
  if (angle1.empty()) {
    angle1.push_back(0.0F); // MAI = MAX(1, MAI), the value is undefined
  }
  return wrap_angle(mean_angle(angle1, grid), grid.tpi);
}

// --- cos_squared ------------------------------------------------------------
/**
 * @brief Normalized directional distribution cos(theta - direction)**2 for
 * cos > 0 and zero otherwise, for all directions of the grid.
 * @param direction Directions TH(1:NTH).
 * @param center The direction of the maximum.
 * @param nth Number of directions.
 * @return NORMSPC(1:NTH).
 */
std::vector<float> cos_squared(const std::span<const float> direction,
                               const float center, const int nth) {
  std::vector<float> normspc(static_cast<std::size_t>(nth), 0.0F);
  for (std::size_t i = 0; i < normspc.size(); ++i) {
    const float cosine = std::cos(direction[i] - center);
    normspc[i] = cosine > 0.0F ? cosine * cosine : 0.0F;
  }
  return normspc;
}

// --- mean_of ----------------------------------------------------------------
/**
 * @brief SUM(NORMSPC) / MAX(REAL(NTH), 1.).
 * @param values The values.
 * @param nth Number of directions.
 * @return The sequential sum divided by nth.
 */
float mean_of(const std::vector<float> &values, const int nth) noexcept {
  float sum = 0.0F;
  for (const float value : values) {
    sum = sum + value;
  }
  return sum / std::max(static_cast<float>(nth), 1.0F);
}

// --- turn_angles ------------------------------------------------------------
/**
 * @brief Direction of the spectrum in the transition region B, for the
 * wavenumbers KA2 to KA3 (turning from the direction of the peak at KA2 to
 * the direction of the wind).
 * @param wn Wavenumbers WN2.
 * @param indices Indices KA2 and KA3 of the transition.
 * @param angle2 The direction of the peak at KA2.
 * @param wind_direction The direction of the wind.
 * @param[in,out] ang The directions ANG(1:NKT), set for KA2 to KA3.
 */
void turn_angles(const Series &wn, const TailIndices &indices,
                 const float angle2, const float wind_direction,
                 Series &ang) noexcept {
  const float span_wn = wn(indices.ka3) - wn(indices.ka2);
  float slope = 0.0F;
  float sign = 1.0F;
  if (std::cos(angle2 - wind_direction) >= 0.0F) {
    // Less than 90 degrees
    slope = std::asin(std::sin(wind_direction - angle2)) / span_wn;
  } else {
    slope = std::acos(std::cos(wind_direction - angle2)) / span_wn;
    // Clockwise, or counter-clockwise across the opposite direction
    if (!(std::sin(wind_direction - angle2) >= 0.0F)) {
      sign = -1.0F;
    }
  }
  for (int k = indices.ka2; k <= indices.ka3; ++k) {
    const float offset = slope * (wn(k) - wn(indices.ka2));
    ang(k) = sign > 0.0F ? angle2 + offset : angle2 - offset;
  }
}

} // namespace

namespace {

// --- append_tail ------------------------------------------------------------
/**
 * @brief Sets the tail of the spectrum for the stress calculation
 * (APPENDTAIL), on a Spectrum.
 * @details (1) The saturation level B = k^3 E (integrated over the
 * directions) is interpolated linearly in k from the level at KA1 to SAT at
 * KA2 (region A), and the spectrum of region A is scaled to it with the
 * directional shape unchanged. (2) For KA2 to KA3 (region B) the saturation
 * level is SAT and the direction turns from the direction of the peak at KA2
 * to the wind direction, with a distribution cos(theta - direction)**2 for
 * cos > 0. (3) Above KA3 the distribution is that of the wind direction. All
 * spectra are E = B cos^2 / (2 pi k^3 mean(cos^2)).
 * @pre 1 < ka1 < ka2 < ka3 <= nkt.
 * @param[in,out] spectrum The variance spectrum E(k,theta).
 * @param wn Wavenumbers of the extended spectrum (WN2).
 * @param nkt Number of wavenumbers of the extended spectrum.
 * @param indices Indices of the transitions.
 * @param wind_direction Direction of the wind (WNDDIR) in rad.
 * @param saturation Saturation level of the tail (SAT).
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH) in rad.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 APPENDTAIL (w3fld1md.F90) by B. G.
 * Reichl.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
void append_tail(Spectrum &spectrum, const Series &wn, const int nkt,
                 const TailIndices &indices, const float wind_direction,
                 const float saturation, const Fld1Grid &grid,
                 const std::span<const float> direction) {
  const int nth = grid.nth;
  const auto nktz = static_cast<std::size_t>(nkt);
  const int ka1 = indices.ka1;
  const int ka2 = indices.ka2;
  Series bt(nktz);
  Series ang(nktz);

  // 1. Saturation level in region A: at KA1 from the spectrum, SAT at KA2
  bt(ka1) = 0.0F;
  for (int ith = 1; ith <= nth; ++ith) {
    bt(ka1) = bt(ka1) + ((spectrum(ka1, ith) * real_cube(wn(ka1))) * grid.dth);
  }
  bt(ka2) = saturation;
  const float slope = (bt(ka2) - bt(ka1)) / (wn(ka2) - wn(ka1));
  const float intercept = bt(ka1) - (slope * wn(ka1));
  for (int k = ka1; k <= ka2; ++k) {
    bt(k) = (slope * wn(k)) + intercept;
  }

  // 2. Direction of the spectrum in region B
  const float angle2 = peak_direction(spectrum, ka2, direction, grid);
  turn_angles(wn, indices, angle2, wind_direction, ang);

  // Region A: level decreased linearly, with the direction maintained
  for (int k = ka1; k <= ka2 - 1; ++k) {
    const float avg = row_mean(spectrum, k, nth);
    for (int ith = 1; ith <= nth; ++ith) {
      if (avg != 0.0F) {
        spectrum(k, ith) =
            (((bt(k) * spectrum(k, ith)) / grid.tpi) / real_cube(wn(k))) / avg;
      } else {
        spectrum(k, ith) = 0.0F;
      }
    }
  }
  // Region B: level SAT, spectrum turned to the direction of the wind
  for (int k = ka2; k <= indices.ka3; ++k) {
    const std::vector<float> normspc = cos_squared(direction, ang(k), nth);
    const float avg = mean_of(normspc, nth);
    for (int ith = 1; ith <= nth; ++ith) {
      if (avg != 0.0F) {
        spectrum(k, ith) =
            (((saturation * normspc[static_cast<std::size_t>(ith - 1)]) /
              grid.tpi) /
             real_cube(wn(k))) /
            avg;
      } else {
        spectrum(k, ith) = 0.0F;
      }
    }
  }
  // Above KA3: direction of the wind
  const std::vector<float> normspc =
      cos_squared(direction, wind_direction, nth);
  const float avg = mean_of(normspc, nth);
  for (int k = indices.ka3 + 1; k <= nkt; ++k) {
    for (int ith = 1; ith <= nth; ++ith) {
      if (avg != 0.0F) {
        spectrum(k, ith) =
            (((normspc[static_cast<std::size_t>(ith - 1)] * saturation) /
              grid.tpi) /
             real_cube(wn(k))) /
            avg;
      } else {
        spectrum(k, ith) = 0.0F;
      }
    }
  }
}

} // namespace

// --- compute_appendtail -----------------------------------------------------
/**
 * @brief Sets the tail of the spectrum for the stress calculation
 * (APPENDTAIL).
 * @details (1) The saturation level B = k^3 E (integrated over the
 * directions) is interpolated linearly in k from the level at KA1 to SAT at
 * KA2 (region A), and the spectrum of region A is scaled to it with the
 * directional shape unchanged. (2) For KA2 to KA3 (region B) the saturation
 * level is SAT and the direction turns from the direction of the peak at KA2
 * to the wind direction, with a distribution cos(theta - direction)**2 for
 * cos > 0. (3) Above KA3 the distribution is that of the wind direction. All
 * spectra are E = B cos^2 / (2 pi k^3 mean(cos^2)).
 * @pre inspc has nkt * nth values, as INSPC(NKT, NTH) in Fortran order;
 * wavenumber has nkt values; 1 < ka1 < ka2 < ka3 <= nkt.
 * @param[in,out] inspc The variance spectrum E(k,theta).
 * @param wavenumber Wavenumbers of the extended spectrum (WN2).
 * @param nkt Number of wavenumbers of the extended spectrum.
 * @param indices Indices of the transitions.
 * @param wind_direction Direction of the wind (WNDDIR) in rad.
 * @param saturation Saturation level of the tail (SAT).
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH) in rad.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 APPENDTAIL (w3fld1md.F90) by B. G.
 * Reichl.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
void compute_appendtail(const std::span<float> inspc,
                        const std::span<const float> wavenumber, const int nkt,
                        const TailIndices &indices, const float wind_direction,
                        const float saturation, const Fld1Grid &grid,
                        const std::span<const float> direction) {
  const auto nktz = static_cast<std::size_t>(nkt);
  Spectrum spectrum(nkt, grid.nth);
  Series wn(nktz);
  for (int ik = 1; ik <= nkt; ++ik) {
    wn(ik) = wavenumber[static_cast<std::size_t>(ik - 1)];
  }
  for (int ith = 1; ith <= grid.nth; ++ith) {
    for (int ik = 1; ik <= nkt; ++ik) {
      spectrum(ik, ith) = inspc[static_cast<std::size_t>(ik - 1) +
                                (nktz * static_cast<std::size_t>(ith - 1))];
    }
  }
  append_tail(spectrum, wn, nkt, indices, wind_direction, saturation, grid,
              direction);
  for (int ith = 1; ith <= grid.nth; ++ith) {
    for (int ik = 1; ik <= nkt; ++ik) {
      inspc[static_cast<std::size_t>(ik - 1) +
            (nktz * static_cast<std::size_t>(ith - 1))] = spectrum(ik, ith);
    }
  }
}

namespace {

// --- Extended ---------------------------------------------------------------
/**
 * @brief Extended spectrum and wavenumber grid of W3FLD1 (part 1).
 */
struct Extended {
  int nkt;      ///< Number of wavenumbers of the extended grid (NKT).
  Series wn;    ///< Wavenumbers (WN).
  Series dwn;   ///< Wavenumber steps (DWN).
  Series cp;    ///< Phase speeds (CP).
  Series sig;   ///< Radian frequencies (SIG2).
  Spectrum spc; ///< Variance spectrum E(k,theta) (SPC2).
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
  float kmax = compute_sig2wn(frequency[static_cast<std::size_t>(grid.nk - 1)],
                              depth, grid.grav);
  int nkt = grid.nk;
  while (kmax < kMaxWavenumber) {
    ++nkt;
    kmax = kmax * (grid.xfr * grid.xfr);
  }
  return nkt;
}

// --- build_extended ---------------------------------------------------------
/**
 * @brief The extended wavenumber grid and the variance spectrum with the
 * k^-3 tail (parts 1a and 1b of W3FLD1).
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
  Extended e{
      .nkt = nkt,
      .wn = Series(nktz),
      .dwn = Series(nktz),
      .cp = Series(nktz),
      .sig = Series(nktz),
      .spc = Spectrum(nkt, grid.nth),
  };
  const int nk = grid.nk;
  for (int k = 1; k <= nk; ++k) {
    const float sigma = frequency[static_cast<std::size_t>(k - 1)];
    e.wn(k) = compute_sig2wn(sigma, depth, grid.grav);
    e.cp(k) = sigma / e.wn(k);
    e.sig(k) = sigma;
  }
  for (int k = nk + 1; k <= nkt; ++k) {
    e.sig(k) = e.sig(k - 1) * grid.xfr;
    e.wn(k) = compute_sig2wn(e.sig(k), depth, grid.grav);
    e.cp(k) = e.sig(k) / e.wn(k);
  }
  for (int k = 1; k <= nkt - 1; ++k) {
    e.dwn(k) = e.wn(k + 1) - e.wn(k);
  }
  e.dwn(nkt) = (e.wn(nkt) * (grid.xfr * grid.xfr)) - e.wn(nkt);
  // Variance spectrum E = sigma A, and the k^-3 tail
  const auto nth = static_cast<std::size_t>(grid.nth);
  for (int k = 1; k <= nk; ++k) {
    for (int ith = 1; ith <= grid.nth; ++ith) {
      e.spc(k, ith) = action_density[(static_cast<std::size_t>(k - 1) * nth) +
                                     static_cast<std::size_t>(ith - 1)] *
                      frequency[static_cast<std::size_t>(k - 1)];
    }
  }
  for (int k = nk + 1; k <= nkt; ++k) {
    for (int ith = 1; ith <= grid.nth; ++ith) {
      e.spc(k, ith) =
          (e.spc(nk, ith) * real_cube(e.wn(nk))) / real_cube(e.wn(k));
    }
  }
  return e;
}

// --- tail_indices -----------------------------------------------------------
/**
 * @brief Indices of the wavenumbers of the tail transitions (part 1c of
 * W3FLD1).
 * @param e The extended grid.
 * @param input Peak frequency and depth.
 * @param grid Settings and constants.
 * @return KA1, KA2 and KA3.
 */
TailIndices tail_indices(const Extended &e, const Fld1Input &input,
                         const Fld1Grid &grid) noexcept {
  const int nkt = e.nkt;
  const float omega = input.fpi * grid.tpi;
  const float ktaila =
      compute_sig2wn(omega * grid.tail_ratio1, input.depth, grid.grav);
  const float ktailb =
      compute_sig2wn(omega * grid.tail_ratio2, input.depth, grid.grav);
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
  return TailIndices{.ka1 = ka1, .ka2 = ka2, .ka3 = ka3};
}

// --- growth_coefficient -----------------------------------------------------
/**
 * @brief Growth coefficient CBETA of a wave component.
 * @details 25 for waves slower than 10 u* aligned with the stress, a cosine
 * transition to -5 at a wave age of 25, -5 for faster waves, and -25 for waves
 * against the stress. The previous value is kept if the wave age is NaN.
 * @param cosine Cosine of the angle between the stress and the wave.
 * @param phase_speed Phase speed of the wave.
 * @param ustl Local friction velocity.
 * @param previous Previous value (CBETA is a variable of the loop).
 * @param pi The value of pi.
 * @return CBETA.
 */
float growth_coefficient(const float cosine, const float phase_speed,
                         const float ustl, const float previous,
                         const float pi) noexcept {
  if (!(cosine >= 0.0F)) {
    return -25.0F; // waves opposing the stress
  }
  const float wage = phase_speed / ustl;
  if (wage < 10.0F) {
    return 25.0F;
  }
  if (wage >= 10.0F && wage <= 25.0F) {
    return 10.0F + (15.0F * std::cos((pi * (wage - 10.0F)) / 15.0F));
  }
  if (wage > 25.0F) {
    return -5.0F;
  }
  return previous;
}

// --- StressWork -------------------------------------------------------------
/**
 * @brief Work arrays of the stress integration of W3FLD1 (indexed by the
 * level ZI = 1 to NKT, with the wavenumber Z2 = NKT + 1 - ZI).
 */
struct StressWork {
  Series tltn;       ///< Stress, y component (TLTN).
  Series tlte;       ///< Stress, x component (TLTE).
  Series tltnd;      ///< Stress density, y component (TLTND).
  Series tlted;      ///< Stress density, x component (TLTED).
  Series ftilde;     ///< Wave-induced vertical momentum flux (FTILDE).
  float cbeta{0.0F}; ///< Growth coefficient of the last component (CBETA).
};

// --- StressSums -------------------------------------------------------------
/**
 * @brief Sums over the directions of one level of the stress integration.
 */
struct StressSums {
  float north; ///< Sum for the y component (TLTND).
  float east;  ///< Sum for the x component (TLTED).
  float flux;  ///< Sum for FTILDE (only the second integration).
};

// --- level_sums -------------------------------------------------------------
/**
 * @brief Sums over the directions of the stress density of one level.
 * @details The directional integral of the turbulent stress density
 * sin(theta) cos^2 CBETA E |tau| k^2 dtheta (and the cosine for the x
 * component), and for the second integration of FTILDE.
 * @param e The extended grid and spectrum.
 * @param work Work arrays (only the stress of the level is read; CBETA is
 * updated).
 * @param level The level ZI.
 * @param stress_level The level of the stress that is used (ZI - 1 in the
 * first integration, ZI in the second).
 * @param with_flux True to compute the sum of FTILDE (second integration).
 * @param input Wind and air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 * @return The sums.
 */
StressSums level_sums(const Extended &e, StressWork &work, const int level,
                      const int stress_level, const bool with_flux,
                      const Fld1Input &input, const Fld1Grid &grid,
                      const std::span<const float> direction) noexcept {
  const int z2 = e.nkt + 1 - level;
  const float tn = work.tltn(stress_level);
  const float te = work.tlte(stress_level);
  const float taud = std::atan2(tn, te);
  const float ustl = std::sqrt(std::sqrt((tn * tn) + (te * te)) / input.dair);
  StressSums sums{.north = 0.0F, .east = 0.0F, .flux = 0.0F};
  for (int ith = 1; ith <= grid.nth; ++ith) {
    const float theta = direction[static_cast<std::size_t>(ith - 1)];
    const float angdif = taud - theta;
    work.cbeta = growth_coefficient(std::cos(angdif), e.cp(z2), ustl,
                                    work.cbeta, grid.pi);
    const float cos2 = std::cos(angdif) * std::cos(angdif);
    const float magnitude = std::sqrt((te * te) + (tn * tn));
    const float wn2 = e.wn(z2) * e.wn(z2);
    if (with_flux) {
      const float bp =
          std::sqrt(((std::cos(theta) * cos2) * (std::cos(theta) * cos2)) +
                    ((std::sin(theta) * cos2) * (std::sin(theta) * cos2)));
      const float betag =
          ((((bp * work.cbeta) * magnitude) / grid.dwat) * e.sig(z2)) /
          (e.cp(z2) * e.cp(z2));
      work.ftilde(z2) =
          work.ftilde(z2) +
          ((((betag * grid.dwat) * grid.grav) * e.spc(z2, ith)) * grid.dth);
    }
    sums.north = sums.north +
                 ((((((std::sin(theta) * cos2) * work.cbeta) * e.spc(z2, ith)) *
                    magnitude) *
                   wn2) *
                  grid.dth);
    sums.east = sums.east +
                ((((((std::cos(theta) * cos2) * work.cbeta) * e.spc(z2, ith)) *
                   magnitude) *
                  wn2) *
                 grid.dth);
  }
  return sums;
}

// --- first_guess_stress -----------------------------------------------------
/**
 * @brief First integration of the stress from the viscous stress, with the
 * stress of the level below (part 3 of W3FLD1, ITER loop).
 * @param e The extended grid and spectrum.
 * @param work Work arrays; TLTN(1) and TLTE(1) are set to the viscous stress.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param input Wind and air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 */
void first_guess_stress(const Extended &e, StressWork &work, const float taunux,
                        const float tauny, const Fld1Input &input,
                        const Fld1Grid &grid,
                        const std::span<const float> direction) noexcept {
  work.tltn(1) = tauny;
  work.tlte(1) = taunux;
  for (int zi = 2; zi <= e.nkt; ++zi) {
    const int z2 = e.nkt + 1 - zi;
    const StressSums sums =
        level_sums(e, work, zi, zi - 1, false, input, grid, direction);
    work.tltnd(zi) = sums.north;
    work.tlted(zi) = sums.east;
    float tltna = 0.0F;
    float tltea = 0.0F;
    if (zi == 2) {
      tltna = (work.tltnd(zi) * e.dwn(z2)) * 0.5F;
      tltea = (work.tlted(zi) * e.dwn(z2)) * 0.5F;
    } else {
      tltna = ((work.tltnd(zi) + work.tltnd(zi - 1)) * 0.5F) * e.dwn(z2);
      tltea = ((work.tlted(zi) + work.tlted(zi - 1)) * 0.5F) * e.dwn(z2);
    }
    work.tltn(zi) = work.tltn(zi - 1) + tltna;
    work.tlte(zi) = work.tlte(zi - 1) + tltea;
  }
}

// --- refine_pass ------------------------------------------------------------
/**
 * @brief One pass of the iteration of the stress (second integration, with
 * the stress of the level itself, part 3 of W3FLD1, CTR loop).
 * @param e The extended grid and spectrum.
 * @param work Work arrays.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param input Wind and air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 */
void refine_pass(const Extended &e, StressWork &work, const float taunux,
                 const float tauny, const Fld1Input &input,
                 const Fld1Grid &grid,
                 const std::span<const float> direction) noexcept {
  for (int zi = 1; zi <= e.nkt; ++zi) {
    const int z2 = e.nkt + 1 - zi;
    work.ftilde(z2) = 0.0F;
    const StressSums sums =
        level_sums(e, work, zi, zi, true, input, grid, direction);
    work.tltnd(zi) = sums.north;
    work.tlted(zi) = sums.east;
    float tltna = 0.0F;
    float tltea = 0.0F;
    if (zi == 1) {
      tltna = (work.tltnd(zi) * e.dwn(z2)) * 0.5F;
      tltea = (work.tlted(zi) * e.dwn(z2)) * 0.5F;
      work.tltn(zi) = tauny + tltna;
      work.tlte(zi) = taunux + tltea;
    } else {
      tltna = ((work.tltnd(zi) + work.tltnd(zi - 1)) * 0.5F) * e.dwn(z2);
      tltea = ((work.tlted(zi) + work.tlted(zi - 1)) * 0.5F) * e.dwn(z2);
      work.tltn(zi) = work.tltn(zi - 1) + tltna;
      work.tlte(zi) = work.tlte(zi - 1) + tltea;
    }
  }
}

// --- Stress -----------------------------------------------------------------
/**
 * @brief Stress components of a solution.
 */
struct Stress {
  float taux; ///< Total stress, x component (TAUX).
  float tauy; ///< Total stress, y component (TAUY).
};

// --- refine_stress ----------------------------------------------------------
/**
 * @brief Iteration of the stress until the friction velocity and the
 * direction change by less than 0.1 % (at most 9 passes).
 * @param e The extended grid and spectrum.
 * @param work Work arrays, with the first guess of the stress.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param input Wind and air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 * @return The stress.
 */
Stress refine_stress(const Extended &e, StressWork &work, const float taunux,
                     const float tauny, const Fld1Input &input,
                     const Fld1Grid &grid,
                     const std::span<const float> direction) noexcept {
  Stress stress{.taux = work.tlte(e.nkt), .tauy = work.tltn(e.nkt)};
  float ustrb = std::sqrt(
      std::sqrt((stress.tauy * stress.tauy) + (stress.taux * stress.taux)) /
      input.dair);
  float taudirb = std::atan2(stress.tauy, stress.taux);
  bool iterate = true;
  int ctr = 1;
  while (iterate && ctr < kMaxStressPasses) {
    refine_pass(e, work, taunux, tauny, input, grid, direction);
    stress.tauy = work.tltn(e.nkt); // by NKT, the stress is turbulent
    stress.taux = work.tlte(e.nkt);
    const float ustar = std::sqrt(
        std::sqrt((stress.tauy * stress.tauy) + (stress.taux * stress.taux)) /
        input.dair);
    const float taudir = std::atan2(stress.tauy, stress.taux);
    const bool crit1 =
        ((std::abs(ustar - ustrb) * 100.0F) / ((ustar + ustrb) * 0.5F)) > 0.1F;
    // Possible bug (kept): the factor 0.5 multiplies (see the file
    // description)
    bool crit2 = true;
    if ((taudir + taudirb) != 0.0F) {
      crit2 = (((std::abs(taudir - taudirb) * 100.0F) / (taudir + taudirb)) *
               0.5F) > 0.1F;
    }
    if (crit1 || crit2) {
      ustrb = ustar;
      taudirb = taudir;
      ++ctr;
    } else {
      iterate = false;
    }
  }
  return stress;
}

// --- Wind -------------------------------------------------------------------
/**
 * @brief Wind components at the height ZWND.
 */
struct Wind {
  float x; ///< Wind, x component.
  float y; ///< Wind, y component.
};

// --- wind_profile -----------------------------------------------------------
/**
 * @brief Wind of the wave boundary layer at the height ZWND (part 3 of W3FLD1,
 * wind profile).
 * @details The profile is integrated from the viscous layer (z = 0.1 nu / u*)
 * to the inner layer height delta / k of the longest wave from the stress and
 * the wave-induced flux, and extended to ZWND with the logarithmic profile of
 * the total stress.
 * @param e The extended grid.
 * @param work Work arrays with the stress and FTILDE.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param stress Total stress.
 * @param input Wind, height and air density.
 * @param grid Settings and constants.
 * @return The wind at the height ZWND.
 */
Wind wind_profile(const Extended &e, const StressWork &work, const float taunux,
                  const float tauny, const Stress &stress,
                  const Fld1Input &input, const Fld1Grid &grid) noexcept {
  const float dair = input.dair;
  const float kappa = grid.kappa;
  const auto zofk = [&](const int i) { return kDelta / e.wn(i); };
  const float znu =
      (0.1F * 1.45E-5F) /
      std::sqrt(std::sqrt((taunux * taunux) + (tauny * tauny)) / dair);
  const float denominator_scale =
      (stress.taux * taunux) + (stress.tauy * tauny);
  const float common =
      (dair / kappa) *
      std::pow(std::sqrt((taunux * taunux) + (tauny * tauny)) / dair, 1.5F);
  // Level 1 (Z2 = NKT)
  int z2 = e.nkt;
  const auto flux_term = [&](const int level, const int zz) {
    const float tn = work.tltn(level);
    const float te = work.tlte(level);
    return (((e.wn(zz) * e.wn(zz)) / kDelta) * work.ftilde(zz)) +
           ((dair / (zofk(zz) * kappa)) *
            std::pow(std::sqrt((tn * tn) + (te * te)) / dair, 1.5F));
  };
  const auto denominator = [&](const int level) {
    return (work.tlte(level) * stress.taux) + (work.tltn(level) * stress.tauy);
  };
  float up1_prev = (flux_term(1, z2) * work.tlte(1)) / denominator(1);
  float vp1_prev = (flux_term(1, z2) * work.tltn(1)) / denominator(1);
  float uprof =
      (common * (taunux / denominator_scale)) * std::log(zofk(z2) / znu);
  float vprof =
      (common * (tauny / denominator_scale)) * std::log(zofk(z2) / znu);
  for (int zi = 2; zi <= e.nkt; ++zi) {
    --z2;
    const float up1 = (flux_term(zi, z2) * work.tlte(zi)) / denominator(zi);
    const float vp1 = (flux_term(zi, z2) * work.tltn(zi)) / denominator(zi);
    const float up = (up1 * 0.5F) + (up1_prev * 0.5F);
    const float vp = (vp1 * 0.5F) + (vp1_prev * 0.5F);
    uprof = uprof + (up * (zofk(z2) - zofk(z2 + 1)));
    vprof = vprof + (vp * (zofk(z2) - zofk(z2 + 1)));
    up1_prev = up1;
    vp1_prev = vp1;
  }
  // Wind at ZWND (Z2 = 1 here)
  const float magnitude =
      std::sqrt((stress.tauy * stress.tauy) + (stress.taux * stress.taux));
  const float ustar_log = std::sqrt(magnitude / dair);
  const float log_term = std::log(input.zwnd / zofk(z2));
  return Wind{
      .x = uprof +
           ((((ustar_log / kappa) * stress.taux) / magnitude) * log_term),
      .y = vprof +
           ((((ustar_log / kappa) * stress.tauy) / magnitude) * log_term),
  };
}

// --- Solution ---------------------------------------------------------------
/**
 * @brief Stress and wind at ZWND for a viscous stress.
 */
struct Solution {
  Stress stress; ///< Total stress.
  Wind wind;     ///< Wind at the height ZWND.
};

// --- solve_stress -----------------------------------------------------------
/**
 * @brief Stress and wind at ZWND for a viscous stress (one pass of the ITER
 * loop of W3FLD1).
 * @details The tail is set for the direction of the viscous stress, the stress
 * is integrated and iterated, and the wind profile is computed.
 * @param e The extended grid; its spectrum is modified by the tail.
 * @param indices Indices of the tail transitions.
 * @param saturation Saturation level of the tail.
 * @param work Work arrays.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param input Wind, height and air density.
 * @param grid Settings and constants.
 * @param direction Directions TH(1:NTH).
 * @return The stress and the wind.
 */
Solution solve_stress(Extended &e, const TailIndices &indices,
                      const float saturation, StressWork &work,
                      const float taunux, const float tauny,
                      const Fld1Input &input, const Fld1Grid &grid,
                      const std::span<const float> direction) {
  append_tail(e.spc, e.wn, e.nkt, indices, std::atan2(tauny, taunux),
              saturation, grid, direction);
  first_guess_stress(e, work, taunux, tauny, input, grid, direction);
  const Stress stress =
      refine_stress(e, work, taunux, tauny, input, grid, direction);
  const Wind wind = wind_profile(e, work, taunux, tauny, stress, input, grid);
  return Solution{.stress = stress, .wind = wind};
}

// --- SmoothLaw --------------------------------------------------------------
/**
 * @brief Friction velocity of the smooth-wall law and the first guess of the
 * viscous stress (part 2a of W3FLD1).
 */
struct SmoothLaw {
  float ustsm;  ///< Friction velocity of the smooth-wall law (USTSM).
  float taunux; ///< First guess of the viscous stress, x component.
  float tauny;  ///< First guess of the viscous stress, y component.
};

// --- smooth_law -------------------------------------------------------------
/**
 * @brief Smooth-wall law u* = kappa U / ln(z / z0) with z0 = 0.132 nu / u*,
 * iterated at most 6 times from z0 = 1E-3 m.
 * @param magnitude Wind speed.
 * @param input Wind, height and air density.
 * @param grid Settings and constants.
 * @return The friction velocity and the viscous stress of the first guess.
 */
SmoothLaw smooth_law(const float magnitude, const Fld1Input &input,
                     const Fld1Grid &grid) noexcept {
  float z0sm = 0.001F;
  float ustsm = 0.0F;
  bool iterate = true;
  int iteration = 0;
  while (iterate) {
    ++iteration;
    const float z1 = z0sm;
    ustsm = (grid.kappa * magnitude) / std::log(input.zwnd / z1);
    z0sm = (0.132F * kViscosity) / ustsm;
    if (std::abs(z0sm - z1) < kSmoothLawAccuracy ||
        iteration > kSmoothLawIterations) {
      iterate = false;
    }
  }
  return SmoothLaw{
      .ustsm = ustsm,
      .taunux = ((((ustsm * ustsm) * input.dair) * input.wndx) / magnitude),
      .tauny = ((((ustsm * ustsm) * input.dair) * input.wndy) / magnitude),
  };
}

// --- Newton -----------------------------------------------------------------
/**
 * @brief State of the iteration of the viscous stress.
 */
struct Newton {
  float taunux;      ///< Viscous stress, x component.
  float tauny;       ///< Viscous stress, y component.
  float iter_thresh; ///< Threshold of the relative wind difference.
  int iteration;     ///< Number of the pass (ITERATION).
};

// --- Step -------------------------------------------------------------------
/**
 * @brief Result of an update of the viscous stress.
 */
enum class Step : std::uint8_t { kContinue, kConverged, kNotConverged };

// --- newton_update ----------------------------------------------------------
/**
 * @brief Update of the viscous stress from the winds of the three solutions
 * (the end of the pass of the iteration of W3FLD1).
 * @details The finite-difference Jacobian of the wind at ZWND with respect to
 * the viscous stress gives a Newton step (halved if the wind difference is
 * more than 15 m/s) for the wind of the unperturbed solution (WND_1) to
 * approach the given wind. The threshold of the relative wind difference is
 * 0.001, and 0.01 and 0.05 from the passes 24 and 26. The iteration stops with
 * "not converged" at the pass 30.
 * @param input Wind, height and air density.
 * @param wnd1 Wind of the unperturbed viscous stress (ITER = 3).
 * @param wnd2 Wind for the perturbed y component (ITER = 2).
 * @param wnd3 Wind for the perturbed x component (ITER = 1).
 * @param[in,out] state The viscous stress, threshold and pass number.
 * @return Whether to continue, or the iteration converged or failed.
 */
Step newton_update(const Fld1Input &input, const Wind &wnd1, const Wind &wnd2,
                   const Wind &wnd3, Newton &state) noexcept {
  state.iteration = state.iteration + 1;
  const float fd_a = (wnd3.x - wnd1.x) / kStressStep;
  const float fd_b = (wnd2.x - wnd1.x) / kStressStep;
  const float fd_c = (wnd3.y - wnd1.y) / kStressStep;
  const float fd_d = (wnd2.y - wnd1.y) / kStressStep;
  const float dwndx = -input.wndx + wnd1.x;
  const float dwndy = -input.wndy + wnd1.y;
  const float uitv = std::abs(dwndx);
  const float vitv = std::abs(dwndy);
  const float ch = std::sqrt((uitv * uitv) + (vitv * vitv));
  const float determinant = (fd_a * fd_d) - (fd_b * fd_c);
  const float apar = ch > 15.0F ? 0.5F / determinant : 1.0F / determinant;
  constexpr float kCk = 4.0F;
  const float ratio_y = vitv / std::max(kCk, std::abs(input.wndy));
  const float ratio_x = uitv / std::max(kCk, std::abs(input.wndx));
  const bool not_small =
      (ratio_y > state.iter_thresh) || (ratio_x > state.iter_thresh);
  const auto newton_step = [&] {
    state.taunux = state.taunux - (apar * ((fd_d * dwndx) - (fd_b * dwndy)));
    state.tauny = state.tauny - (apar * ((-fd_c * dwndx) + (fd_a * dwndy)));
  };
  // Possible bug (kept): the first branch (iteration < 2) is never reached
  if (not_small && state.iteration < 2) {
    newton_step();
  } else if (not_small && state.iteration < 24) {
    state.iter_thresh = 0.001F;
    newton_step();
  } else if (not_small && state.iteration < 26) {
    state.iter_thresh = 0.01F;
    newton_step();
  } else if (not_small && state.iteration < kMaxNewtonPasses) {
    state.iter_thresh = 0.05F;
    newton_step();
  } else if (state.iteration >= kMaxNewtonPasses) {
    return Step::kNotConverged;
  } else if (ratio_y < state.iter_thresh && ratio_x < state.iter_thresh &&
             state.iteration >= 2) {
    return Step::kConverged;
  }
  return Step::kContinue;
}

// --- finish -----------------------------------------------------------------
/**
 * @brief Friction velocity, direction, roughness length and Charnock
 * parameter of the solution, with the bulk stress for unrealistic results
 * (the end of W3FLD1).
 * @param stress Total stress.
 * @param taunux Viscous stress, x component.
 * @param tauny Viscous stress, y component.
 * @param magnitude Wind speed.
 * @param direction Wind direction.
 * @param input Wind, height and air density.
 * @param grid Settings and constants.
 * @return The results; the status flag kBulkStress is set for the bulk stress.
 */
Fld1Output finish(const Stress &stress, const float taunux, const float tauny,
                  const float magnitude, const float direction,
                  const Fld1Input &input, const Fld1Grid &grid) noexcept {
  Fld1Output out{
      .status = 0,
      .ust = 0.0F,
      .ustd = 0.0F,
      .z0 = 0.0F,
      .taunux = taunux,
      .tauny = tauny,
      .charn = 0.0F,
  };
  out.ustd = std::atan2(stress.tauy, stress.taux);
  out.ust = std::sqrt(
      std::sqrt((stress.taux * stress.taux) + (stress.tauy * stress.tauy)) /
      input.dair);
  // Z0 from the wind aligned with the stress
  const float wnd_pa = magnitude * std::cos(direction - out.ustd);
  out.z0 = input.zwnd / std::exp((wnd_pa * grid.kappa) / out.ust);
  const float cd = (out.ust * out.ust) / (magnitude * magnitude);
  out.charn = 0.01F / std::sqrt(std::sqrt((taunux * taunux) + (tauny * tauny)) /
                                (out.ust * out.ust));
  // Written so that a NaN is unrealistic, as in the Fortran code
  const bool realistic_drag = (cd < 0.01F) && (cd > 0.0001F);
  const bool realistic_direction = std::cos(direction - out.ustd) > 0.9F;
  if (!realistic_drag || !realistic_direction) {
    // Fail-safe to the bulk stress
    out.status = kBulkStress;
    out.z0 = compute_wnd2z0m(magnitude);
    out.ust = (magnitude * grid.kappa) / std::log(input.zwnd / out.z0);
    out.ustd = direction;
  }
  return out;
}

} // namespace

// --- compute_w3fld1 ---------------------------------------------------------
/**
 * @brief Diagnostic wind stress from the wave spectrum (W3FLD1).
 * @details (1) The spectrum is extended with the tail, (2) the first guess of
 * the viscous stress comes from the smooth-wall law, (3) the viscous stress is
 * iterated with the finite-difference Newton method until the wind of the wave
 * boundary layer at ZWND matches the wind, and (4) the friction velocity,
 * direction, roughness length and Charnock parameter are derived, see the
 * file description.
 * @param action_density Action density A(ith, ik) (size nk * nth).
 * @param frequency Radian frequencies SIG(1:NK).
 * @param direction Directions TH(1:NTH) in rad.
 * @param grid Settings and constants.
 * @param input Peak frequency, wind, height, depth and air density.
 * @return The friction velocity and direction, the roughness length, the
 * viscous stress, the Charnock parameter and the status.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3FLD1 (w3fld1md.F90) by B. G.
 * Reichl.
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
Fld1Output compute_w3fld1(const std::span<const float> action_density,
                          const std::span<const float> frequency,
                          const std::span<const float> direction,
                          const Fld1Grid &grid, const Fld1Input &input) {
  const float magnitude =
      std::sqrt((input.wndx * input.wndx) + (input.wndy * input.wndy));
  const float wind_direction = std::atan2(input.wndy, input.wndx);
  // Level of the saturation spectrum in the tail; the neutral 10 m wind is
  // assumed. Possible bug (kept): not set for other values of the method
  float saturation = 0.0F;
  if (grid.tail_choice == 0) {
    saturation = grid.tail_level;
  } else if (grid.tail_choice == 1) {
    saturation = compute_wnd2sat(magnitude);
  }
  // 1. Extended spectrum with the tail
  const int nkt = extended_size(frequency, input.depth, grid);
  if (nkt < kMinWavenumbers) {
    return Fld1Output{
        .status = kGridTooSmall,
        .ust = 0.0F,
        .ustd = 0.0F,
        .z0 = 0.0F,
        .taunux = 0.0F,
        .tauny = 0.0F,
        .charn = 0.0F,
    };
  }
  Extended e =
      build_extended(action_density, frequency, input.depth, nkt, grid);
  const TailIndices indices = tail_indices(e, input, grid);
  append_tail(e.spc, e.wn, nkt, indices, wind_direction, saturation, grid,
              direction);
  // 2. First guess of the viscous stress from the smooth-wall law
  const SmoothLaw smooth = smooth_law(magnitude, input, grid);
  Newton state{
      .taunux = smooth.taunux,
      .tauny = smooth.tauny,
      .iter_thresh = 0.001F,
      .iteration = 1,
  };
  // 3. Iteration of the viscous stress
  const auto nktz = static_cast<std::size_t>(nkt);
  StressWork work{
      .tltn = Series(nktz),
      .tlte = Series(nktz),
      .tltnd = Series(nktz),
      .tlted = Series(nktz),
      .ftilde = Series(nktz),
      .cbeta = 0.0F,
  };
  Stress stress{.taux = 0.0F, .tauy = 0.0F};
  int status = 0;
  bool iterate = true;
  const auto solve = [&] {
    return solve_stress(e, indices, saturation, work, state.taunux, state.tauny,
                        input, grid, direction);
  };
  while (iterate) {
    // Viscous stress with the x component perturbed (ITER = 1), the y
    // component perturbed (ITER = 2) and unmodified (ITER = 3)
    state.taunux = state.taunux + kStressStep;
    const Wind wnd3 = solve().wind;
    state.taunux = state.taunux - kStressStep;
    state.tauny = state.tauny + kStressStep;
    const Wind wnd2 = solve().wind;
    state.tauny = state.tauny - kStressStep;
    const Solution solution = solve();
    stress = solution.stress;
    const Step step = newton_update(input, solution.wind, wnd2, wnd3, state);
    if (step == Step::kNotConverged) {
      status = kNotConverged;
      iterate = false;
      state.taunux = 0.0F;
      state.tauny = 0.0F;
    } else if (step == Step::kConverged) {
      iterate = false;
    }
    // If the iteration of the viscous stress is unstable, try a new guess
    if (!(std::cos(wind_direction - std::atan2(state.tauny, state.taunux)) >=
          0.0F)) {
      state.taunux =
          ((((smooth.ustsm * smooth.ustsm) * input.dair) * input.wndx) /
           magnitude) *
          0.95F;
      state.tauny =
          ((((smooth.ustsm * smooth.ustsm) * input.dair) * input.wndy) /
           magnitude) *
          0.95F;
    }
  }
  // 4. Results
  Fld1Output out = finish(stress, state.taunux, state.tauny, magnitude,
                          wind_direction, input, grid);
  out.status = out.status + status;
  return out;
}

} // namespace ww4_fld1

// Layout of the structures shared with the BIND(C) types of w3fld1md.F90
static_assert(std::is_standard_layout_v<Fld1Grid>);
static_assert(std::is_standard_layout_v<Fld1Input>);
static_assert(std::is_standard_layout_v<Fld1Output>);
static_assert(sizeof(Fld1Grid) == (3 * sizeof(int)) + (10 * sizeof(float)));
static_assert(sizeof(Fld1Input) == 6 * sizeof(float));
static_assert(sizeof(Fld1Output) == sizeof(int) + (6 * sizeof(float)));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3fld1_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld1::compute_w3fld1.
 * @details Bound in w3fld1md.F90 as BIND(C, name="w3fld1_cpp").
 * @param ASPC Action density (NK * NTH).
 * @param SIG Radian frequencies (NK).
 * @param TH Directions (NTH).
 * @param GRID Settings and constants (FLD1_GRID).
 * @param INPUT Peak frequency, wind, height, depth and air density (FLD1_IN).
 * @param[out] OUT Results and status (FLD1_OUT).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
int w3fld1_cpp(const float *const ASPC, const float *const SIG,
               const float *const TH, const Fld1Grid *const GRID,
               const Fld1Input *const INPUT, Fld1Output *const OUT) noexcept {
  const Fld1Grid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  try {
    *OUT = ww4_fld1::compute_w3fld1(
        std::span<const float>(ASPC, nk * nth), std::span<const float>(SIG, nk),
        std::span<const float>(TH, nth), grid, *INPUT);
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- sig2wn_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld1::compute_sig2wn.
 * @details Bound in w3fld1md.F90 as BIND(C, name="sig2wn_cpp").
 * @param SIG Radian frequency.
 * @param DEPTH Water depth.
 * @param GRAV Acceleration of gravity.
 * @return The wavenumber.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float sig2wn_cpp(const float SIG, const float DEPTH,
                 const float GRAV) noexcept {
  return ww4_fld1::compute_sig2wn(SIG, DEPTH, GRAV);
}

// --- wnd2z0m_cpp ------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld1::compute_wnd2z0m.
 * @details Bound in w3fld1md.F90 as BIND(C, name="wnd2z0m_cpp").
 * @param W10M Wind speed at 10 m.
 * @return The roughness length.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float wnd2z0m_cpp(const float W10M) noexcept {
  return ww4_fld1::compute_wnd2z0m(W10M);
}

// --- wnd2sat_cpp ------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld1::compute_wnd2sat.
 * @details Bound in w3fld1md.F90 as BIND(C, name="wnd2sat_cpp").
 * @param WND10 Wind speed at 10 m.
 * @return The saturation level.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
float wnd2sat_cpp(const float WND10) noexcept {
  return ww4_fld1::compute_wnd2sat(WND10);
}

// --- appendtail_cpp ---------------------------------------------------------
/**
 * @brief Fortran interface to ww4_fld1::compute_appendtail.
 * @details Bound in w3fld1md.F90 as BIND(C, name="appendtail_cpp").
 * @param[in,out] INSPC Variance spectrum INSPC(NKT, NTH).
 * @param WN2 Wavenumbers (NKT).
 * @param NKT Number of wavenumbers.
 * @param KA1 First index of the transitions.
 * @param KA2 Second index of the transitions.
 * @param KA3 Third index of the transitions.
 * @param WNDDIR Wind direction.
 * @param SAT Saturation level.
 * @param GRID Settings and constants (FLD1_GRID; only NTH, DTH, TPI and PI).
 * @param TH Directions (NTH).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-09
 * @date Last update: 2026-12-09
 */
int appendtail_cpp(float *const INSPC, const float *const WN2, const int NKT,
                   const int KA1, const int KA2, const int KA3,
                   const float WNDDIR, const float SAT,
                   const Fld1Grid *const GRID, const float *const TH) noexcept {
  const Fld1Grid &grid = *GRID;
  const auto nkt = static_cast<std::size_t>(NKT);
  const auto nth = static_cast<std::size_t>(grid.nth);
  try {
    ww4_fld1::compute_appendtail(
        std::span<float>(INSPC, nkt * nth), std::span<const float>(WN2, nkt),
        NKT, ww4_fld1::TailIndices{.ka1 = KA1, .ka2 = KA2, .ka3 = KA3}, WNDDIR,
        SAT, grid, std::span<const float>(TH, nth));
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
