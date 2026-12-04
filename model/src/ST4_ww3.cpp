/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_ww3.cpp
 * @brief Implementation of the single-point Ardhuin et al. (ST4) source term
 * routines for WAVEWATCH IV (WW4).
 * @details Translation of W3SDS4 (first stage of the conversion of ST4), of
 * W3SPR4, W3SIN4 and CALC_USTAR (second stage), and of INSIN4, TABU_STRESS,
 * TABU_TAUHF and TABU_TAUHF2 with the dispersion relation WAVNU2 of
 * w3dispmd.F90 (third stage) of w3src4md.F90 (declarations in ST4_ww3.h). The
 * possible bugs that are kept are also marked with a "Possible bug" comment at
 * the corresponding lines below and in w3src4md.F90.
 *
 * Method of the wind input (W3SIN4): the input of Janssen (1991) as in WAM
 * (ECWAM), with the growth parameter beta of the critical height of the
 * wind profile, the inverse wave age shifted by ZZALP and the power SSINTHP
 * of the cosine of the angle with the stress. The stress of the wind on the
 * resolved waves reduces the stress seen by shorter waves (sheltering,
 * TTAUWSHELTER, Ardhuin et al., 2010). The negative input of swell (swell
 * dissipation, SSWELLF) combines a viscous and a turbulent part, weighted
 * with the Reynolds number of the orbital motion, with the friction factor
 * of FWTABLE. The stress supported by the unresolved tail is integrated over
 * the tail wavenumbers (with an optional capillary peak, SINTAILPAR(3)) or
 * interpolated in the tables TAUHFT (TAUHFT2 with sheltering). The
 * wave-supported stress is limited to the total stress (as ECWAM). With the
 * STAB3 switch, the input is averaged over two friction velocities for the
 * gustiness of an unstable atmosphere (Abdalla and Cavaleri, 2002).
 *
 * Method of the mean parameters and the friction velocity (W3SPR4 and
 * CALC_USTAR): mean energy, frequencies and wavenumber with the parametric
 * tail, the mean direction of the long waves, and the friction velocity of
 * the quasi-linear theory of Janssen (1991) for the wind speed and the
 * wave-supported stress, interpolated in the table TAUT or solved with
 * Newton iterations (with the optional Charnock coefficient of CAPCHNK). With
 * the FLX5 switch the stress of the atmosphere is used (W3FLX5, Fortran).
 *
 * Method of the initialization (INSIN4 and the TABU routines): the tables
 * of the friction velocity TAUT(TAUW, U10) (TABU_STRESS, Newton iterations
 * as in WAM) and of the stress supported by the tail TAUHFT(u*, alpha)
 * (TABU_TAUHF) and TAUHFT2(u*, alpha, tail level) (TABU_TAUHF2, with the
 * sheltering along the tail), integrated with the trapezoidal rule (Bidlot
 * and Janssen, 2003). For the dissipation: the indices and weights for the
 * integration of the saturation over the directions, for breaking option 2
 * the frequency windows IKTAB for the depths 1 to NDTAB m and the tabulated
 * dissipation DCKI and breaking probability QBI of Filipot and Ardhuin
 * (2012) as functions of the relative depth kd and kHs (with the breaking
 * of Chawla and Kirby (2002) integrated over a Rayleigh distribution), and
 * for SSDSC(3) < 0 the weights CUMULW of the cumulative effect.
 *
 * Method of the dissipation (W3SDS4): the dissipation of ST4 consists of a
 * spontaneous breaking term, a cumulative breaking term and a wave-turbulence
 * interaction term. The spontaneous breaking is selected with SSDSC(1)
 * (SDSBCHOICE):
 * - 1: saturation-based breaking of Ardhuin et al. (2010), with an isotropic
 *   and a direction-dependent part of the saturation B(k,theta), integrated
 *   over SATINDICES with the weights SATWEIGHTS, and the threshold SSDSBR
 *   corrected for shallow water (SSDSBM). The breaking probability and the
 *   breaking crest length Lambda follow from the saturation.
 * - 2: the breaking of Filipot and Ardhuin (2012, test T500), for scales
 *   defined by frequency windows (IKTAB) with the tabulated dissipation DCKI
 *   and breaking probability QBI of the window wave height and wavenumber.
 * - 3: the breaking of Romero (2019, test T700), with the breaking crest
 *   length Lambda from the directional saturation, optionally modulated by
 *   the mean square slope (MSS) of longer waves, and the breaking strength.
 * The cumulative effect (SSDSC(3)) is the dissipation of short waves by the
 * breaking of longer waves, computed from Lambda with an isotropic estimate
 * (SSDSC(3) > 0) or with the weights CUMULW (SSDSC(3) < 0). The
 * wave-turbulence interaction (SSDSC(5)) and a viscous term (SSDSC(21)) are
 * added. If requested, the whitecap coverage, the foam thickness and the air
 * entrainment are computed from Lambda (WHITECAP).
 *
 * Input and output spectrum: the routines take the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). The source term, the diagonal
 * term and Lambda are returned on the same grid, the source terms in action
 * density form.
 *
 * Changes from the Fortran code of W3SPR4, W3SIN4 and CALC_USTAR:
 * - The tables TAUT, TAUHFT and TAUHFT2 of w3src4md.F90 and FWTABLE of
 *   CONSTANTS are passed in (TAUT, TAUHFT and TAUHFT2 as null pointers if
 *   not allocated); they move to the C++ code in a later stage.
 * - The STAB3 switch is passed in as a setting. With FLX5, section 5 of
 *   W3SPR4 (W3FLX5) is done by the Fortran code.
 * - The logical array LLWS is passed as an integer array (0 or 1).
 * - The S and T switch code is removed. The variables that are computed but
 *   not used are not computed: FACLN1 and FACLN2 of W3SIN4, and OMEGA,
 *   OMEGACC and YC of its tail integration.
 * - With STAB3, the realization of the friction velocity is a function
 *   called twice (with the loop over ISTAB of the Fortran code); the results
 *   are the same.
 * - If the work arrays cannot be allocated, W3SIN4 writes a message and
 *   stops the program.
 *
 * Changes from the Fortran code of INSIN4 and the TABU routines:
 * - The tables are still allocated, stored and written to the model
 *   definition file by the Fortran code; the check, read and write of the
 *   file ST4TABUHF2.bin of TABU_TAUHF2 also stay in the Fortran code. They
 *   move to the C++ code, with a separate table file, in a later stage.
 * - WAVNU2 of W3DISPMD is translated as a local function (only the
 *   arguments of INSIN4: EPS = 1e-7, NMAX = 15); the group velocity and the
 *   convergence flag are not computed, as INSIN4 does not use them. The work
 *   arrays K1, K2 and SIGTAB of INSIN4 are local values.
 * - TAUHFT is computed once in TABU_TAUHF2 instead of for each tail level
 *   (same result).
 * - The S and T switch code is removed. If the work arrays cannot be
 *   allocated, INSIN4 writes a message and stops the program.
 *
 * Changes from the Fortran code of W3SDS4:
 * - The lookup tables of INSIN4 (SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI,
 *   CUMULW) are passed in from the Fortran data structure of the grid; they
 *   move to the C++ code in a later stage.
 * - The settings of the IG1 switch (first frequency IK1) and the output
 *   flags FLOGRD(5,7) and FLOGRD(5,8) are passed in; the S and T switch code
 *   is removed, as for the other converted source terms.
 * - The variable GAM of breaking option 2, which is computed but not used,
 *   is not computed.
 * - DIKCUMUL is returned to the Fortran code, which stores it in the module
 *   variable as before (see the possible bugs).
 * - Arrays that are not set by the Fortran code are left unchanged:
 *   BRLAMBDA for a breaking option other than 1 to 3, and WHITECAP if no
 *   whitecap output is requested (INTENT(OUT) arrays that the Fortran code
 *   does not define).
 * - If the work arrays cannot be allocated, the C interface returns 1 and
 *   the Fortran code writes a message and stops the program.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - Possible bug (tested): in breaking option 2, PB = (1 - SSDSC(1)) PB2 A
 *   + SSDSC(1) PB with SSDSC(1) = 2 and PB = 0 gives a negative breaking
 *   probability, so that Lambda (BRLAMBDA) is never positive (in a test
 *   with the T500 settings of ww3_ts1 and random spectra, Lambda was
 *   negative somewhere in 761 of 1000 spectra). This changes the sign of the
 *   cumulative effect and of the whitecap parameters with this option. It
 *   looks like a weighting between options that remained.
 * - Possible bug (tested): the air entrainment WHITECAP(4) divides the
 *   breaking strength BRM12 by SSDSC(2); with SSDSC(2) = 0 (as in the T500
 *   settings of ww3_ts1) it is 0 / 0 = NaN. BRM12 is only set by breaking
 *   option 3 and is zero otherwise.
 * - Possible bug: in breaking option 2, the energy of a window EFDF and its
 *   mean wavenumber are integrated over the bands IKL to IKSUP - 1, while the
 *   dissipation is distributed over the bands IKL to IKSUP.
 * - Possible bug: in breaking option 2, the windows 1 to NKL are used, with
 *   NKL the number of windows with IKSUP <= NK; this assumes that IKSUP
 *   increases with IKL. If not, the Fortran code addresses S1, S2 and NTIMES
 *   beyond NK; the C++ code limits these updates to NK.
 * - Possible bug: W3SDS4 sets the module variable DIKCUMUL (also set by
 *   INSIN4 and stored in the model definition file) at each call. The value
 *   is the same, but this is a write to shared data in the per-point
 *   computation (also in OpenMP loops).
 * - Breaking option 3 uses all frequencies, also with the IG1 switch (IK1 >
 *   1), as the whitecap coverage of option 1 and 2 from frequency 1.
 * - W3SIN4 limits the sheltered friction velocity of the resolved spectrum
 *   with MIN(USTP, MAX(UST, 0.3)); the Fortran code comments "With MIN and
 *   MAX the bug should disappear.... but where did it come from?". This
 *   limit is not applied to the friction velocity of the tail.
 * - Possible bug: the direction used for the level of the tail in W3SIN4
 *   (COSU and SINU) is the direction of the sheltered stress of the last
 *   frequency band in the loop, not the direction USDIRP of the final
 *   sheltered stress, which is used for the stress of the tail.
 * - Possible bug: with STAB3, the stress TAUX, TAUY and the direction of the
 *   second realization of the friction velocity are used for the tail of
 *   W3SIN4, while the stresses of the resolved spectrum are averaged over the
 *   two realizations. The flag LLWS also follows the second realization, and
 *   its test 28 C_m u_* cos > 1 uses USTAR instead of the realization.
 * - Possible bug: the Fortran code comments that the factor
 *   ABS(TTAUWSHELTER) was forgotten in the table TAUHFT2 (TABU_TAUHF2), while
 *   the integration of the tail uses SINTAILPAR(2) as this factor. This
 *   concerns the table, which is converted in a later stage.
 * - CALC_USTAR limits the stress to TAUWMAX only with the table (the limit
 *   of the iterations is commented "This max is for comparison ... to be
 *   removed later"), and uses a fixed number of 10 Newton iterations without
 *   a convergence check.
 * - W3SIN4 does not use its arguments CD, IX, IY and BRLAMBDA, and W3SPR4
 *   changes its argument USTAR to MAX(0.0001, USTAR) also with FLX5.
 * - Possible bug: TABU_TAUHF2 computes the increment of the tail level as
 *   DELTAIL = ALPHAM / ILEVTAIL with ALPHAM = 20 AALPHA, the range of the
 *   Charnock coefficient, while LEVTAILM = 0.05 is set but not used.
 * - Possible bug: in TABU_TAUHF2, the friction velocity UST is not reset
 *   for each tail level, so that the first integration step of tail level
 *   I >= 2 uses the friction velocity at the end of the integration of level
 *   I - 1 (the stress TAUW is reset).
 * - Possible bug: with sheltering (TTAUWSHELTER > 0), TABU_TAUHF2 overwrites
 *   TAUHFT of TABU_TAUHF with a table computed with the Charnock coefficient
 *   AALPHA + alpha instead of AALPHA (1 + alpha / AALPHA) (the same value up
 *   to rounding) and without the limit ZZ0MAX of the roughness.
 * - Possible bug: TABU_TAUHF2 (Fortran) accepts a truncated file
 *   ST4TABUHF2.bin (end of file, IOSTAT < 0, is not tested), and does not
 *   close unit 993 if the version, SIGMAX, AALPHA or BBETA of the file differ.
 * - Possible bug: INSIN4 (Fortran) allocates DCKI and QBI again for SSDSBCK
 *   > 0; these are pointer aliases of MPARS(IGRID)%SRCPS, which the
 *   allocation detaches from the data structure of the grid (the memory of
 *   the grid holds the values read from the model definition file, which
 *   are used after the next W3SETG).
 * - Possible bug: the weights CUMULW use ECOS(1 + ABS(ITH2 - ITH)), which is
 *   the cosine of the angle between the directions only if TH(1) = 0.
 * - Possible bug: the weights SATWEIGHTS are COS(Delta theta)**SSDSCOS; for
 *   SSDSDTH above 90 degrees the cosine is negative and a non-integer power
 *   gives NaN.
 * - The convergence of WAVNU2 is not checked by INSIN4 (ICON is not used).
 * - The table TAUT (used by CALC_USTAR for SINTAILPAR(1) > 0.5) does not
 *   include the Charnock coefficient of CAPCHNK, the viscous roughness
 *   SINTAILPAR(5) and the limit XMIN of the iterations of CALC_USTAR.
 * - When the model definition file is read, W3IOGR reads the tables of
 *   INSIN4 and then calls INSIN4, which computes SATINDICES, SATWEIGHTS,
 *   IKTAB, DCKI, QBI and CUMULW again (for SINTAILPAR(1) > 0.5).
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code. Real powers (x**y) are evaluated with std::pow in single
 * precision (powf), constant integer powers with the multiplications of
 * gfortran (x**2 = x * x, x**3 = (x * x) * x, x**5 = ((x * x) * x) * (x *
 * x)), NINT with std::lround, ANINT with std::round, SIGN with std::copysign,
 * and SUM, MAXVAL and DOT_PRODUCT as sequential loops. MAX(x, c) and MIN(x,
 * c) with a constant c are evaluated as std::max(c, x) and std::min(c, x),
 * which give c for a NaN x and for x = -0. if c = 0., as the code of gfortran
 * with optimization. The order of all operations follows the Fortran
 * expressions. The scalar powf and expf are used for all frequencies, as the
 * Fortran code without vectorization: gfortran vectorizes some array
 * expressions of w3src4md.F90 with the vector functions of glibc (libmvec,
 * _ZGVbN4vv_powf and _ZGVbN4v_expf), which differ from the scalar functions
 * in the last bit (as for NL3, see NL3_ww3.cpp).
 * Possible bug (reproducibility, tested): in the loop over the relative
 * depths of DCKI and QBI in INSIN4, gfortran with -O2 or -O3 evaluates
 * KD = FAC_KD1**(IKD-FAC_KD2) of the first depth (IKD = 1) at compile time
 * (partial redundancy elimination, -ftree-pre), with a higher accuracy than
 * the repeated squaring of __powisf2 used for the other depths and at -O0
 * and -O1. DCKI(:,1) and QBI(:,1) (kd = 4.8e-5) then differ up to 4e-5
 * relative. The C++ code uses the repeated squaring for all depths; it is
 * bitwise identical to the Fortran code compiled with -fno-tree-pre.
 *
 * References:
 * - Ardhuin, F., E. Rogers, A. V. Babanin, J.-F. Filipot, R. Magne, A. Roland,
 *   A. van der Westhuysen, P. Queffeulou, J.-M. Lefevre, L. Aouf and F.
 *   Collard, 2010: Semiempirical dissipation source functions for ocean
 *   waves. Part I: Definition, calibration, and validation. J. Phys.
 *   Oceanogr., 40, 1917-1941.
 * - Banner, M. L., A. V. Babanin and I. R. Young, 2000: Breaking probability
 *   for dominant waves on the sea surface. J. Phys. Oceanogr., 30, 3145-3160.
 * - Filipot, J.-F. and F. Ardhuin, 2012: A unified spectral parameterization
 *   for wave breaking: From the deep ocean to the surf zone. J. Geophys.
 *   Res., 117, C00J08.
 * - Reul, N. and B. Chapron, 2003: A model of sea-foam thickness distribution
 *   for passive microwave remote sensing applications. J. Geophys. Res., 108,
 *   3321.
 * - Deike, L., N. Lenain and W. K. Melville, 2017: Air entrainment by
 *   breaking waves. Geophys. Res. Lett., 44, 3779-3787.
 * - Romero, L., 2019: Distribution of surface wave breaking fronts. Geophys.
 *   Res. Lett., 46, 10463-10474.
 * - Janssen, P. A. E. M., 1991: Quasi-linear theory of wind-wave generation
 *   applied to wave forecasting. J. Phys. Oceanogr., 21, 1631-1642.
 * - Abdalla, S. and L. Cavaleri, 2002: Effect of wind variability and
 *   variable air density on wave modeling. J. Geophys. Res., 107, 3080.
 * - Ardhuin, F., B. Chapron and F. Collard, 2009: Observation of swell
 *   dissipation across oceans. Geophys. Res. Lett., 36, L06607.
 * - Elfouhaily, T., B. Chapron, K. Katsaros and D. Vandemark, 1997: A unified
 *   directional spectrum for long and short wind-driven waves. J. Geophys.
 *   Res., 102, 15781-15796.
 * - Donelan, M. A., 2018: On the decrease of the oceanic drag coefficient in
 *   high winds. J. Geophys. Res. Oceans, 123, 1485-1501.
 * - Bidlot, J. and P. Janssen, 2003: Unresolved bias in the wave stress
 *   computation. ECMWF Technical Memorandum, 3 December 2003.
 * - Chawla, A. and J. T. Kirby, 2002: Monochromatic and random wave
 *   breaking at blocking points. J. Geophys. Res., 107, 3067.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section ST4.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src4md.F90
 * (W3SPR4, W3SIN4, CALC_USTAR, W3SDS4, INSIN4, TABU_STRESS, TABU_TAUHF,
 * TABU_TAUHF2) by F. Ardhuin, H. L. Tolman, F. Leckler and L. Romero, and
 * w3dispmd.F90 (WAVNU2) by H. L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-04
 */

// Local
#include "ST4_ww3.h"

// System
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <type_traits>
#include <vector>

namespace ww4_st4 {

namespace {

/// Factor of the breaking probability of option 1 (22.0 * 1.6^2 / 2).
constexpr float kBreakingFactor = 28.16F;
/// Lower limit of the directional energy for the isotropic distribution.
constexpr float kMinEnergy = 1.E-8F;
/// Breaking probability above which the scale is breaking (option 2).
constexpr float kMinBreaking = 0.001F;
/// Lower limit of the saturation of option 3.
constexpr float kMinSaturation = .00000000000001F;
/// Lower limit of the denominators of the diagonal of option 3.
constexpr float kTiny = 1.E-20F;
/// Largest kd of the shallow-water correction of the threshold.
constexpr float kMaxKd = 10.0F;
/// Number of time steps of the foam persistence.
constexpr int kFoamSteps = 50;

// --- cube -------------------------------------------------------------------
/**
 * @brief x**3 with the multiplications of gfortran.
 * @param x The value.
 * @return (x * x) * x.
 */
constexpr float cube(const float x) noexcept { return x * x * x; }

// --- fifth_power ------------------------------------------------------------
/**
 * @brief x**5 with the multiplications of gfortran (x**3 * x**2).
 * @param x The value.
 * @return ((x * x) * x) * (x * x).
 */
constexpr float fifth_power(const float x) noexcept {
  const float x2 = x * x;
  return (x2 * x) * x2;
}

// --- maxval -----------------------------------------------------------------
/**
 * @brief Fortran MAXVAL of a non-empty array (NaN values are skipped).
 * @param values The values.
 * @return The largest value (NaN if all values are NaN).
 */
float maxval(const std::span<const float> values) noexcept {
  std::size_t i = 0;
  while (i < values.size() && std::isnan(values[i])) {
    ++i;
  }
  if (i == values.size()) {
    return std::numeric_limits<float>::quiet_NaN();
  }
  float result = values[i];
  for (++i; i < values.size(); ++i) {
    result = std::max(result, values[i]);
  }
  return result;
}

// --- sum_range --------------------------------------------------------------
/**
 * @brief Sequential sum of a range of values (Fortran SUM).
 * @param values The values.
 * @param first First index (0-based).
 * @param count Number of values.
 * @return The sum.
 */
float sum_range(const std::span<const float> values, const std::size_t first,
                const std::size_t count) noexcept {
  float sum = 0.0F;
  for (std::size_t i = first; i < first + count; ++i) {
    sum = sum + values[i];
  }
  return sum;
}

// --- Context ----------------------------------------------------------------
/**
 * @brief Inputs of W3SDS4 and the work arrays shared between its sections.
 */
struct Context {
  std::span<const float> a;  ///< Action density (size nspec).
  std::span<const float> k;  ///< Wavenumbers (size nk).
  std::span<const float> cg; ///< Group velocities (size nk).
  St4SdsInput in;            ///< Local conditions.
  St4SdsGrid g;              ///< Settings.
  St4Bins b;                 ///< Frequencies and directions.
  St4SdsTables t;            ///< Lookup tables.
  St4SdsOutput out;          ///< Outputs.
  std::size_t nk;            ///< NK.
  std::size_t nth;           ///< NTH.
  std::size_t nspec;         ///< NSPEC.
  std::size_t ik1;           ///< IK1 (0-based).
  std::vector<float> bth0;   ///< Saturation per frequency BTH0 (nk).
  std::vector<float> brm12;  ///< Breaking strength BRM12 (nk).
  std::vector<float> pb;     ///< Breaking probability PB (nspec).
  /// Mean square slope sums MSSSUM(:,1:4) (four arrays of size nk).
  std::array<std::vector<float>, 4> msssum{};
};

// --- mss_parameters ---------------------------------------------------------
/**
 * @brief Mean square slope of the longer waves (section 1.b).
 * @param c The context.
 */
void mss_parameters(Context &c) {
  const St4SdsGrid &g = c.g;
  for (auto &column : c.msssum) {
    column.assign(c.nk, 0.0F);
  }
  for (std::size_t ik = 0; ik < c.nk; ++ik) {
    float mssp = 0.0F;
    float msspc2 = 0.0F;
    float mssps2 = 0.0F;
    const float kpow = std::pow(c.k[ik], g.ssdsc[19]);
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      const std::size_t is = ith + (ik * c.nth);
      const float msslong = kpow * c.a[is] * c.b.dden[ik] / c.cg[ik];
      msspc2 = msspc2 + (msslong * c.b.ecos[ith]);
      mssps2 = mssps2 + (msslong * c.b.esin[ith]);
      mssp = mssp + msslong;
    }
    for (std::size_t i = ik; i < c.nk; ++i) {
      c.msssum[0][i] = c.msssum[0][i] + mssp;
      c.msssum[2][i] = c.msssum[2][i] + msspc2;
      c.msssum[3][i] = c.msssum[3][i] + mssps2;
    }
    float mssd = std::atan2(c.msssum[3][ik], c.msssum[2][ik]);
    if (mssd < 0) {
      mssd = mssd + g.pi;
    }
    c.msssum[1][ik] = mssd;
  }
}

// --- breaking_saturation ----------------------------------------------------
/**
 * @brief Spontaneous breaking from the local saturation, Ardhuin et al.
 * (2010) (section 2.a, SSDSC(1) = 1).
 * @param c The context.
 */
void breaking_saturation(Context &c) {
  const St4SdsGrid &g = c.g;
  const auto nsat = static_cast<std::size_t>(g.nsat);
  const float epsr = std::sqrt(g.ssdsbr);
  // 2.a.1 Computes saturation
  std::vector<float> bth(c.nspec, 0.0F);
  for (std::size_t ik = c.ik1; ik < c.nk; ++ik) {
    const float facsat = c.b.sig[ik] * cube(c.k[ik]) * g.dth;
    const std::size_t is0 = ik * c.nth;
    bth[is0] = 0.;
    const float asum = sum_range(c.a, is0, c.nth);
    c.bth0[ik] = asum * facsat;
    if (g.ssdsdth >= 180) { // integrates around full circle
      std::fill_n(bth.begin() + static_cast<std::ptrdiff_t>(is0), c.nth,
                  c.bth0[ik]);
    } else { // partial integration
      for (std::size_t ith = 0; ith < c.nth; ++ith) {
        float dot = 0.0F;
        for (std::size_t j = 0; j < nsat; ++j) {
          const std::size_t ij = j + (nsat * ith);
          const auto ia = static_cast<std::size_t>(c.t.satindices[ij] - 1);
          dot = dot + (c.t.satweights[ij] * c.a[is0 + ia]);
        }
        bth[is0 + ith] = dot * facsat;
      }
      c.bth0[ik] = maxval(std::span<const float>(bth).subspan(is0, c.nth));
    }
  }
  // 2.a.2 Computes spontaneous breaking dissipation rate
  for (std::size_t ik = c.ik1; ik < c.nk; ++ik) {
    float miche = 1.0F;
    if (g.ssdsbm[0] != 1) {
      const float x = std::tanh(std::min(kMaxKd, c.k[ik] * c.in.depth));
      // Correction of saturation threshold for shallow-water kinematics
      const float m =
          x * (g.ssdsbm[1] +
               (x * (g.ssdsbm[2] + (x * (g.ssdsbm[3] + (x * g.ssdsbm[4]))))));
      miche = m * m;
    }
    const float coef1 = g.ssdsbr * miche;
    // Computes isotropic part
    const float excess = std::max(0.F, (c.bth0[ik] / coef1) - 1.F);
    const float sdiagiso =
        g.ssdsc[1] * c.b.sig[ik] * g.ssdsc[5] * (excess * excess);
    // Computes anisotropic part and sums isotropic part
    const float coef2 =
        g.ssdsc[1] * c.b.sig[ik] * (1 - g.ssdsc[5]) / (coef1 * coef1);
    for (std::size_t is = ik * c.nth; is < (ik + 1) * c.nth; ++is) {
      c.out.ddiag[is] =
          sdiagiso +
          (coef2 * std::pow(std::max(0.F, bth[is] - coef1), g.ssdsp));
    }
  }
  // Computes breaking probability and Lambda = PB * l(k,th), with the
  // breaking crest density l(k,th) = 1 / (2 pi^2)
  const float two_pi_squared = 2.F * (g.pi * g.pi);
  for (std::size_t is = 0; is < c.nspec; ++is) {
    const float p = std::max(0.F, std::sqrt(bth[is]) - epsr);
    c.pb[is] = p * p;
    c.pb[is] = c.pb[is] * kBreakingFactor;
    c.out.brlambda[is] = c.pb[is] / two_pi_squared;
    c.out.srhs[is] = c.out.ddiag[is] * c.a[is];
  }
}

// --- Windows ----------------------------------------------------------------
/**
 * @brief Frequency windows of the scales of breaking option 2.
 */
struct Windows {
  std::vector<float> e1;   ///< Wavenumber spectrum E1 (nk).
  std::vector<float> dk;   ///< Wavenumber bandwidths DK (nk).
  std::vector<int> iksup;  ///< Upper indices IKSUP (1-based, nk).
  std::vector<float> efdf; ///< Energy of the windows EFDF (nk).
  std::vector<float> kbar; ///< Mean wavenumber of the windows KBAR (nk).
  std::vector<float> hs;   ///< Wave height of the windows HS (nk).
  std::size_t nkl = 0;     ///< Number of windows NKL.
};

// --- scale_windows ----------------------------------------------------------
/**
 * @brief Wavenumber spectrum and the energy, mean wavenumber and wave height
 * of the windows (first part of section 2.b).
 * @param c The context.
 * @return The windows.
 */
Windows scale_windows(const Context &c) {
  const St4SdsGrid &g = c.g;
  Windows w{
      .e1 = std::vector<float>(c.nk, 0.0F),
      .dk = std::vector<float>(c.nk, 0.0F),
      .iksup = std::vector<int>(c.nk, 0),
      .efdf = std::vector<float>(c.nk, 0.0F),
      .kbar = std::vector<float>(c.nk, 0.0F),
      .hs = std::vector<float>(c.nk, 0.0F),
  };
  // Wavenumber spectrum E1 integrated over direction and dk
  for (std::size_t ik = c.ik1; ik < c.nk; ++ik) {
    w.e1[ik] = 0.;
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      w.e1[ik] = w.e1[ik] + (c.a[ith + (ik * c.nth)] * c.b.sig[ik] * g.dth);
    }
    w.dk[ik] = c.b.dden[ik] / (g.dth * c.b.sig[ik] * c.cg[ik]);
  }
  // Gets windows indices of IKTAB
  int id = std::min(static_cast<int>(std::lround(c.in.depth)), g.ndtab);
  id = std::clamp(id, 1, g.ndtab);
  const auto ldiktab = static_cast<std::size_t>(g.ldiktab);
  // loop over wave scales
  for (std::size_t ikl = 0; ikl < c.nk; ++ikl) {
    w.iksup[ikl] =
        c.t.iktab[ikl + (ldiktab * static_cast<std::size_t>(id - 1))];
    if (w.iksup[ikl] <= g.nk) {
      // bands IKL to IKSUP - 1 (1-based), see the file description
      const auto last = static_cast<std::size_t>(std::max(w.iksup[ikl] - 1, 0));
      float efdf = 0.0F;
      for (std::size_t i = ikl; i < last; ++i) {
        efdf = efdf + (w.e1[i] * w.dk[i]);
      }
      w.efdf[ikl] = efdf;
      if (efdf != 0) {
        float kmom = 0.0F;
        for (std::size_t i = ikl; i < last; ++i) {
          kmom = kmom + (c.k[i] * w.e1[i] * w.dk[i]);
        }
        w.kbar[ikl] = kmom / efdf;
      } else {
        w.kbar[ikl] = 0.;
      }
      // estimation of significant wave height of a given scale
      w.hs[ikl] = 4 * std::sqrt(efdf);
      ++w.nkl;
    }
  }
  return w;
}

// --- breaking_scales --------------------------------------------------------
/**
 * @brief Spontaneous breaking of Filipot and Ardhuin (2012, T500) (section
 * 2.b, SSDSC(1) = 2).
 * @param c The context.
 */
void breaking_scales(Context &c) {
  const St4SdsGrid &g = c.g;
  const Windows w = scale_windows(c);
  // Computes dissipation and breaking probability in each scale
  std::vector<float> dck(c.nk, 0.0F);
  std::vector<float> qb(c.nk, 0.0F);
  const float dkhs = g.khsmax / static_cast<float>(g.nkhs);
  const auto nkhs = static_cast<std::size_t>(g.nkhs);
  const float lnfac = std::log(g.fac_kd1);
  for (std::size_t ikl = 0; ikl < w.nkl; ++ikl) {
    if (w.hs[ikl] != 0. && w.kbar[ikl] != 0.) {
      // gets indices for tabulated dissipation DCKI and breaking
      // probability QBI
      int ikd = static_cast<int>(
          static_cast<float>(g.fac_kd2) +
          std::round(std::log(w.kbar[ikl] * c.in.depth) / lnfac));
      int ikhs =
          static_cast<int>(1.F + std::round(w.kbar[ikl] * w.hs[ikl] / dkhs));
      ikd = std::clamp(ikd, 1, g.nkd);
      ikhs = std::clamp(ikhs, 1, g.nkhs);
      const std::size_t it = static_cast<std::size_t>(ikhs - 1) +
                             (nkhs * static_cast<std::size_t>(ikd - 1));
      // energy dissipated for the scale IKL, with DCKI of INSIN4
      dck[ikl] = std::pow(w.kbar[ikl], -2.5F) * (w.kbar[ikl] / (2 * g.pi)) *
                 c.t.dcki[it];
      // breaking probability for the scale IKL, QBI of INSIN4
      qb[ikl] = c.t.qbi[it];
    }
  }
  // Distributes scale dissipation over the frequency spectrum
  std::vector<float> s1(c.nk, 0.0F);
  std::vector<float> s2(c.nk, 0.0F);
  std::vector<int> ntimes(c.nk, 0);
  for (std::size_t ikl = 0; ikl < w.nkl; ++ikl) {
    if (w.efdf[ikl] > 0.) {
      // bands IKL to IKSUP (1-based), limited to NK (see the file
      // description)
      const auto last = std::min(static_cast<std::size_t>(w.iksup[ikl]), c.nk);
      for (std::size_t i = ikl; i < last; ++i) {
        s1[i] = s1[i] + (dck[ikl] * w.e1[i] / w.efdf[ikl]);
        s2[i] = s2[i] + (qb[ikl] * w.e1[i] / w.efdf[ikl]);
        ntimes[i] = ntimes[i] + 1;
      }
    }
  }
  // Finish the average, goes back to action for dissipation source term
  for (std::size_t ik = 0; ik < c.nk; ++ik) {
    if (ntimes[ik] > 0) {
      s1[ik] = s1[ik] / static_cast<float>(ntimes[ik]);
      s2[ik] = s2[ik] / static_cast<float>(ntimes[ik]);
    } else {
      s1[ik] = 0.;
      s2[ik] = 0.;
    }
    s1[ik] = s1[ik] / c.b.sig[ik];
  }
  // Makes isotropic distribution
  std::vector<float> pb2(c.nspec, 0.0F);
  for (std::size_t ik = 0; ik < c.nk; ++ik) {
    const std::size_t is0 = ik * c.nth;
    const float asum = sum_range(c.a, is0, c.nth) * g.dth;
    for (std::size_t is = is0; is < is0 + c.nth; ++is) {
      if (asum > kMinEnergy) {
        c.out.ddiag[is] = s1[ik] / asum;
        pb2[is] = s2[ik] / asum;
      } else {
        c.out.ddiag[is] = 0.;
        pb2[is] = 0.;
      }
    }
    if (pb2[is0] > kMinBreaking) {
      c.bth0[ik] = 2.F * g.ssdsbr;
    } else {
      c.bth0[ik] = 0.;
    }
  }
  // Possible bug (kept): with SSDSC(1) = 2 and PB = 0, PB is -PB2 A (see
  // the file description)
  const float two_pi_squared = 2.F * (g.pi * g.pi);
  for (std::size_t is = 0; is < c.nspec; ++is) {
    c.pb[is] = ((1 - g.ssdsc[0]) * pb2[is] * c.a[is]) + (g.ssdsc[0] * c.pb[is]);
    c.out.brlambda[is] = c.pb[is] / two_pi_squared;
    c.out.srhs[is] = c.out.ddiag[is] * c.a[is];
  }
}

// --- breaking_romero --------------------------------------------------------
/**
 * @brief Spontaneous breaking of Romero (2019) (section 2.c, SSDSC(1) = 3).
 * @param c The context.
 */
void breaking_romero(Context &c) {
  const St4SdsGrid &g = c.g;
  const auto &ssdsc = g.ssdsc;
  const float kfac = 28.F / ssdsc[15];
  const float ko = (g.grav / (c.in.ustar * c.in.ustar)) / (kfac * kfac);
  std::vector<float> bth(c.nth, 0.0F);
  std::vector<float> lmodulation(c.nth, 1.0F);
  for (std::size_t ik = 0; ik < c.nk; ++ik) {
    const std::size_t is0 = ik * c.nth;
    const float k = c.k[ik];
    const float sig = c.b.sig[ik];
    const float kloc = std::pow(k, 2 - ssdsc[19]); // local wavenumber factor
    const float k3 = cube(k);
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      bth[ith] = std::max(kMinSaturation, c.a[is0 + ith] * sig * k3);
    }
    float dirforcum = c.in.dlwmean;
    if (ssdsc[10] > 0) {
      dirforcum = c.msssum[1][ik];
    }
    const float cph = sig / k;
    float bsum = 0.0F;
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      bsum = bsum + (bth[ith] * g.dth);
    }
    c.bth0[ik] = bsum;
    if (ssdsc[17] > 0) { // Applies modulation factor on Lambda
      for (std::size_t ith = 0; ith < c.nth; ++ith) {
        const float cosdir = (c.b.ecos[ith] * std::cos(dirforcum)) +
                             (c.b.esin[ith] * std::sin(dirforcum));
        const float facstrainl =
            1.F + (ssdsc[17] * (std::pow(c.msssum[0][ik] * kloc, ssdsc[13]) *
                                (cosdir * cosdir)));
        lmodulation[ith] = std::pow(facstrainl, ssdsc[18]);
      }
    } else {
      std::ranges::fill(lmodulation, 1.0F);
    }
    // Lambda
    const float kfactor =
        1.0F + (ssdsc[12] * std::pow(std::max(1.F, (k / ko)), ssdsc[14]));
    // Breaking strength: generalisation of Duncan's b parameter
    const float btover = std::sqrt(c.bth0[ik]) - std::sqrt(g.ssdsbt);
    c.brm12[ik] = ssdsc[1] * std::pow(std::max(0.F, btover), 2.5F);
    const float c5 = fifth_power(cph);
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      const std::size_t is = is0 + ith;
      float lambda = ssdsc[8] * std::exp(-g.ssdsbr / bth[ith]) * kfactor /
                     (ssdsc[12] + 1) * lmodulation[ith];
      // For consistency set BRLAMBDA set to zero if b is zero
      lambda = std::max(0.F, std::copysign(std::abs(lambda), btover));
      c.out.brlambda[is] = lambda;
      // Source term / sig2 (action dissipation)
      c.out.srhs[is] = c.brm12[ik] / (g.grav * g.grav) * lambda * c5 / sig;
      // diagonal
      c.out.ddiag[is] = c.out.srhs[is] * g.ssdsbr / std::max(kTiny, bth[ith]) /
                        std::max(kTiny, c.a[is]);
    }
  }
}

// --- cumulative_weighted ----------------------------------------------------
/**
 * @brief Cumulative effect with the weights CUMULW (SSDSC(3) < 0, the
 * expensive and largely useless version of the Fortran code).
 * @param c The context.
 * @param is Spectral bin (0-based).
 * @param ik2end End (0-based, exclusive) of the frequencies of the breaking
 * waves (IK - DIKCUMUL).
 * @return The renewal frequency RENEWALFREQ.
 */
float cumulative_weighted(const Context &c, const std::size_t is,
                          const int ik2end) noexcept {
  const auto ldcumulw = static_cast<std::size_t>(c.g.ldcumulw);
  float renewalfreq = 0.;
  for (int ik2 = static_cast<int>(c.ik1); ik2 < ik2end; ++ik2) {
    const auto k2 = static_cast<std::size_t>(ik2);
    if (c.bth0[k2] > c.g.ssdsbr) {
      const std::size_t is2 = k2 * c.nth;
      float dot = 0.0F;
      for (std::size_t j = 0; j < c.nth; ++j) {
        dot = dot +
              (c.t.cumulw[is2 + j + (ldcumulw * is)] * c.out.brlambda[is2 + j]);
      }
      renewalfreq = renewalfreq + dot;
    }
  }
  return renewalfreq;
}

// --- cumulative_and_turbulence ----------------------------------------------
/**
 * @brief Wave-turbulence interaction and cumulative effect (section 3).
 * @param c The context.
 * @param dikcumul Difference in frequency bands of the cumulative effect.
 */
void cumulative_and_turbulence(const Context &c, const int dikcumul) {
  const St4SdsGrid &g = c.g;
  const auto &ssdsc = g.ssdsc;
  const float facturb =
      ssdsc[4] * (c.in.ustar * c.in.ustar) / g.grav * c.in.dair / g.dwat;
  const float cosu = std::cos(c.in.usdir);
  const float sinu = std::sin(c.in.usdir);
  for (std::size_t ik = c.ik1; ik < c.nk; ++ik) {
    const int ikf = static_cast<int>(ik) + 1; // 1-based IK
    float renewalfreq = 0.;
    const float facturb2 = -2.F * c.b.sig[ik] * c.k[ik] * facturb;
    const float dvisc = -4.F * ssdsc[20] * c.k[ik] * c.k[ik];
    const float cph = c.b.sig[ik] / c.k[ik]; // phase speed
    // IK2 = IK1 to IK - DIKCUMUL (1-based), 0-based end ik2end
    const int ik2end = ikf - dikcumul;
    if (ssdsc[2] > 0 && ikf > dikcumul) {
      // this is the cheap isotropic version
      for (int ik2 = static_cast<int>(c.ik1); ik2 < ik2end; ++ik2) {
        const auto k2 = static_cast<std::size_t>(ik2);
        const float c2 = c.b.sig[k2] / c.k[k2];
        const float cumulwiso =
            std::abs(c2 - cph) * c.b.dsip[k2] / (0.5F * c2) * g.dth;
        renewalfreq = renewalfreq - (cumulwiso * sum_range(c.out.brlambda,
                                                           k2 * c.nth, c.nth));
      }
    }
    for (std::size_t ith = 0; ith < c.nth; ++ith) {
      const std::size_t is = ith + (ik * c.nth);
      // Computes cumulative effect from breaking probability
      if (ssdsc[2] < 0 && ikf > dikcumul) {
        renewalfreq = cumulative_weighted(c, is, ik2end);
      }
      // Computes wave turbulence interaction
      const float coswind = (c.b.ecos[ith] * cosu) + (c.b.esin[ith] * sinu);
      const float dturb = facturb2 * std::max(0.F, coswind);
      // Add effects
      const float diag2 = (ssdsc[2] * renewalfreq) + dturb + dvisc;
      c.out.ddiag[is] = c.out.ddiag[is] + diag2;
      c.out.srhs[is] = c.out.srhs[is] + (c.a[is] * diag2);
    }
  }
}

// --- whitecap_parameters ----------------------------------------------------
/**
 * @brief Whitecap coverage, foam thickness and air entrainment (section 4).
 * @param c The context.
 */
void whitecap_parameters(const Context &c) {
  const St4SdsGrid &g = c.g;
  const auto &ssdsc = g.ssdsc;
  const std::span<float> whitecap = c.out.whitecap;
  std::ranges::fill(whitecap, 0.0F);
  // Integration of Lambda over direction times wavelength times a (a = 5 in
  // Reul and Chapron, 2003) times dk; Romero (2019) whitecap coverage (COEF4)
  // and air entrainment rate (COEF5)
  const int nwc = std::min(static_cast<int>(std::floor(g.aaircmin)), g.nk);
  const std::size_t nwcu = nwc > 0 ? static_cast<std::size_t>(nwc) : 0;
  std::vector<float> coef4(c.nk, 0.0F);
  std::vector<float> coef5(c.nk, 0.0F);
  for (std::size_t ik = 0; ik < nwcu; ++ik) {
    const float cph = c.b.sig[ik] / c.k[ik];
    const std::size_t is0 = ik * c.nth;
    const float band = c.b.sig[ik] * c.cg[ik];
    coef4[ik] = cph * cph * sum_range(c.out.brlambda, is0, c.nth) * 2.F * g.pi /
                g.grav * ssdsc[6] * c.b.dden[ik] / band;
    // BRM12 to the power 3/5 (Deike et al., 2017)
    const float strength = std::pow(c.brm12[ik] / ssdsc[1], 3.F / 5.F);
    float sum = 0.0F;
    for (std::size_t is = is0; is < is0 + c.nth; ++is) {
      sum = sum + (c.out.brlambda[is] * (-1.F * ssdsc[1]) * strength);
    }
    coef5[ik] = cube(cph) * sum * g.aairgb / g.grav * c.b.dden[ik] / band;
  }
  if (g.flogrd57 != 0) {
    // Total whitecap coverage (a = 5., Reul and Chapron, 2003)
    for (std::size_t ik = c.ik1; ik < nwcu; ++ik) {
      whitecap[0] = whitecap[0] + (coef4[ik] * (1 - whitecap[0]));
      whitecap[3] = whitecap[3] + coef5[ik];
    }
  }
  if (g.flogrd58 != 0) {
    // Mean foam thickness for component K(IK), Fig. 3 of Reul and Chapron
    // (2003)
    for (std::size_t ik = c.ik1; ik < c.nk; ++ik) {
      const float sig = c.b.sig[ik];
      const float k = c.k[ik];
      // Duration of active breaking (TAU*)
      const float tstr = 0.8F * 2 * g.pi / sig;
      // Time persistence of foam (a = 5.)
      const float tmax = 5.F * 2 * g.pi / sig;
      const float dt = tmax / kFoamSteps;
      float mft = 0.;
      for (int it = 1; it <= kFoamSteps; ++it) {
        // integration over time of foam persistence
        const float t = static_cast<float>(it) * dt;
        // Eq. 5 and 6 of Reul and Chapron, 2003
        if (t < tstr) {
          mft = mft + (0.4F / (k * tstr) * t * dt);
        } else {
          mft = mft + (0.4F / k * std::exp(-1 * (t - tstr) / 3.8F) * dt);
        }
      }
      mft = mft / tmax;
      // Foam-layer thickness (Reul and Chapron, 2003)
      whitecap[1] = whitecap[1] + (coef4[ik] * mft);
    }
  }
}

} // namespace

// --- compute_w3sds4 ---------------------------------------------------------
/**
 * @brief ST4 dissipation for one spatial point (W3SDS4).
 * @details Translation of W3SDS4: (1) initialization and the mean square
 * slope of the longer waves, (2) the spontaneous breaking of the option
 * SSDSC(1), (3) the wave-turbulence interaction and the cumulative effect,
 * and (4) the whitecap parameters if requested.
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param wavenumber Wavenumbers (size nk).
 * @param group_velocity Group velocities (size nk).
 * @param input Local conditions.
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies and directions.
 * @param tables Lookup tables of INSIN4.
 * @param[out] output Source term, diagonal term, breaking crest length and
 * whitecap parameters.
 * @return DIKCUMUL, the difference in frequency bands of the cumulative
 * effect.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SDS4 (w3src4md.F90) by F.
 * Ardhuin, F. Leckler and L. Romero.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int compute_w3sds4(const std::span<const float> action_density,
                   const std::span<const float> wavenumber,
                   const std::span<const float> group_velocity,
                   const St4SdsInput &input, const St4SdsGrid &grid,
                   const St4Bins &bins, const St4SdsTables &tables,
                   const St4SdsOutput &output) {
  Context c{
      .a = action_density,
      .k = wavenumber,
      .cg = group_velocity,
      .in = input,
      .g = grid,
      .b = bins,
      .t = tables,
      .out = output,
      .nk = static_cast<std::size_t>(grid.nk),
      .nth = static_cast<std::size_t>(grid.nth),
      .nspec = static_cast<std::size_t>(grid.nspec),
      .ik1 = static_cast<std::size_t>(grid.ik1 - 1),
      .bth0 = std::vector<float>(static_cast<std::size_t>(grid.nk), 0.0F),
      .brm12 = std::vector<float>(static_cast<std::size_t>(grid.nk), 0.0F),
      .pb = std::vector<float>(static_cast<std::size_t>(grid.nspec), 0.0F),
  };
  // 0. Pre-initialization to zero
  std::ranges::fill(output.ddiag, 0.0F);
  std::ranges::fill(output.srhs, 0.0F);
  // 1. Initialization and numerical factors. Possible bug (kept): DIKCUMUL
  // is stored in the module variable by the Fortran code
  const int dikcumul =
      static_cast<int>(std::lround(grid.ssdsbrf1 / (grid.xfr - 1.F)));
  // 1.b MSS parameters used for modulation factors for lambda (Romero)
  for (auto &column : c.msssum) {
    column.assign(c.nk, 0.0F);
  }
  if (grid.ssdsc[7] > 0 || grid.ssdsc[10] > 0 || grid.ssdsc[17] > 0) {
    mss_parameters(c);
  }
  // 2. Estimation of spontaneous breaking
  switch (static_cast<int>(std::lround(grid.ssdsc[0]))) {
  case 1:
    breaking_saturation(c);
    break;
  case 2:
    breaking_scales(c);
    break;
  case 3:
    breaking_romero(c);
    break;
  default:
    break;
  }
  // 3. Wave-turbulence interaction and cumulative effect
  if ((grid.ssdsc[2] != 0.) || (grid.ssdsc[4] != 0.) ||
      (grid.ssdsc[20] != 0.)) {
    cumulative_and_turbulence(c, dikcumul);
  }
  // 4. Computes whitecap parameters
  if (grid.flogrd57 != 0 || grid.flogrd58 != 0) {
    whitecap_parameters(c);
  }
  return dikcumul;
}

// --- CALC_USTAR, W3SPR4 and W3SIN4 ------------------------------------------

namespace {

/// Number of Newton iterations of CALC_USTAR (NITER).
constexpr int kUstarIterations = 10;
/// Power of TAUW / TAU in the roughness length (XM).
constexpr float kXm = 0.50F;
/// Small number for a solution with TAU > TAUW (EPS1 of CALC_USTAR, W3SIN4).
constexpr float kEps1 = 0.00001F;
/// Small number for the limit of the stress of W3SIN4 (EPS2).
constexpr float kEps2 = 0.000001F;
/// First guess of the drag coefficient of CALC_USTAR (CDRAG).
constexpr float kCdrag = 0.0012875F;
/// Number of integration steps of the tail of W3SIN4 (JTOT).
constexpr int kTailSteps = 50;
/// Wavenumber at the phase speed minimum in rad/m (KM).
constexpr float kKm = 363.F;
/// Phase speed minimum in m/s (CMM).
constexpr float kCmm = 0.2325F;

// --- fourth_power -----------------------------------------------------------
/**
 * @brief x**4 with the multiplications of gfortran ((x * x) * (x * x)).
 * @param x The value.
 * @return x**4.
 */
constexpr float fourth_power(const float x) noexcept {
  const float x2 = x * x;
  return x2 * x2;
}

// --- tail_stress_integral ---------------------------------------------------
/**
 * @brief Stress supported by the tail, integrated over the tail wavenumbers
 * (W3SIN4, SINTAILPAR(1) < 0.5).
 * @param ust Friction velocity with the sheltering (UST).
 * @param z0 Roughness length (Z0).
 * @param levtail0 Level of the tail (LEVTAIL0).
 * @param grid Settings and constants.
 * @param sig_nk Radian frequency of the last band (SIG(NK)).
 * @return The stress of the tail TAUHF.
 */
float tail_stress_integral(const float ust, const float z0,
                           const float levtail0, const St4SinGrid &grid,
                           const float sig_nk) noexcept {
  const float const1 = grid.bbeta / (grid.kappa * grid.kappa);
  float ustr = ust;
  const float zz0 = z0;
  // Changed integration variable from Y to LOG(Y) and to log(K)
  const float zinf = std::log(sig_nk * sig_nk / grid.grav);
  const float dely =
      (std::log(grid.tpi / 0.005F) - zinf) / static_cast<float>(kTailSteps);
  float taur = ust * ust;
  float tau1 = 0.;
  // Integration loop over the tail wavenumbers
  for (int j = 1; j <= kTailSteps; ++j) {
    const float w = (j == 1 || j == kTailSteps) ? 0.5F : 1.F;
    // With this form, Y is the wavenumber in the tail
    const float y = std::exp(zinf + (static_cast<float>(j - 1) * dely));
    const float ykm = y / kKm;
    const float tensk = 1 + (ykm * ykm);
    const float cm = std::sqrt(grid.grav * tensk / y);
    const float cgtail =
        0.5F * ((3 * (ykm * ykm)) + 1) * std::sqrt(grid.grav / (y * tensk));
    // inverse wave age, shifted by ZZALP (tuning)
    const float zx = (ustr / cm) + grid.zzalp;
    const float zarg = std::min(20.F, grid.kappa / zx);
    // ZMU corresponds to EXP(ZCN)
    const float zmu =
        std::min(1.F, grid.grav * zz0 / (cm * cm) * std::exp(zarg));
    const float zlog = std::min(0.F, std::log(zmu));
    const float zbeta = const1 * zmu * fourth_power(zlog);
    // Optional addition of capillary wave peak if SINTAILPAR(3) > 0
    float levtail = levtail0;
    if (grid.sintailpar[2] > 0) {
      float alpham = 0.0F;
      if (ustr < cm) {
        alpham = std::max(0.F, 0.01F * (1.F + std::log(ustr / cm)));
      } else {
        alpham = 0.01F * (1 + (3.F * std::log(ustr / cm)));
      }
      const float ykm1 = ykm - 1;
      const float fm = std::exp(-0.25F * (ykm1 * ykm1));
      // equivalent to 2*Bh in Elfouhaily et al.
      const float alphat = alpham * (kCmm / cm) * fm;
      const float tanhy = std::tanh((y - 20) / 5);
      levtail = (levtail0 * 0.5F * (1 - tanhy)) +
                (grid.sintailpar[2] * 0.5F * (1 + tanhy) * alphat);
    }
    // integration over LOG(K)
    tau1 = tau1 + (w * zbeta * (ustr * ustr) * levtail * dely * cgtail / cm);
    // DK/K*CG/C = D OMEGA / OMEGA
    taur = taur - (w * grid.sintailpar[1] * (ustr * ustr) * zbeta * levtail *
                   dely * cgtail / cm);
    ustr = std::sqrt(std::max(0.F, taur));
  }
  return tau1;
}

// --- tail_stress_table ------------------------------------------------------
/**
 * @brief Stress supported by the tail from the tables TAUHFT or TAUHFT2
 * (W3SIN4, SINTAILPAR(1) >= 0.5).
 * @param ust Friction velocity with the sheltering (UST).
 * @param z0 Roughness length (Z0).
 * @param levtail0 Level of the tail (LEVTAIL0).
 * @param grid Settings and constants.
 * @param tables Lookup tables.
 * @return The stress of the tail TAUHF.
 */
float tail_stress_table(const float ust, const float z0, const float levtail0,
                        const St4SinGrid &grid,
                        const St4SinTables &tables) noexcept {
  const auto nu = static_cast<std::size_t>(grid.iustar) + 1;
  const auto na = static_cast<std::size_t>(grid.ialpha) + 1;
  // finds the values in the tabulated stress TAUHFT
  const float xi = ust / grid.delust;
  const int ind = std::max(1, std::min(grid.iustar - 1, static_cast<int>(xi)));
  const float deli1 =
      std::max(0.F, std::min(1.F, xi - static_cast<float>(ind)));
  const float deli2 = 1.F - deli1;
  const float ustm = std::max(0.00001F, ust);
  const float xj = std::max(
      0.F, ((grid.grav * z0 / (ustm * ustm)) - grid.aalpha) / grid.delalp);
  const int j = std::max(1, std::min(grid.ialpha - 1, static_cast<int>(xj)));
  const float delj1 = std::max(0.F, std::min(1.F, xj - static_cast<float>(j)));
  const float delj2 = 1.F - delj1;
  const auto ku = static_cast<std::size_t>(ind);
  const auto la = static_cast<std::size_t>(j);
  float tau1 = 0.0F;
  if (grid.ttauwshelter > 0) {
    const float xk = levtail0 / grid.deltail;
    const int i = std::min(grid.ilevtail - 1, static_cast<int>(xk));
    const float delk1 = std::min(1.F, xk - static_cast<float>(i));
    const float delk2 = 1.F - delk1;
    const auto t = [&](const std::size_t k, const std::size_t l, const int m) {
      return tables
          .tauhft2[k + (nu * (l + (na * static_cast<std::size_t>(m))))];
    };
    const float lower =
        (((t(ku, la, i) * deli2) + (t(ku + 1, la, i) * deli1)) * delj2) +
        (((t(ku, la + 1, i) * deli2) + (t(ku + 1, la + 1, i) * deli1)) * delj1);
    const float upper =
        (((t(ku, la, i + 1) * deli2) + (t(ku + 1, la, i + 1) * deli1)) *
         delj2) +
        (((t(ku, la + 1, i + 1) * deli2) + (t(ku + 1, la + 1, i + 1) * deli1)) *
         delj1);
    tau1 = (lower * delk2) + (upper * delk1);
  } else {
    const auto t = [&](const std::size_t k, const std::size_t l) {
      return tables.tauhft[k + (nu * l)];
    };
    tau1 = (((t(ku, la) * deli2) + (t(ku + 1, la) * deli1)) * delj2) +
           (((t(ku, la + 1) * deli2) + (t(ku + 1, la + 1) * deli1)) * delj1);
  }
  return levtail0 * (ust * ust) * tau1;
}

// --- SwellFactors -----------------------------------------------------------
/**
 * @brief Factors of the swell dissipation of W3SIN4 (section 1.b).
 */
struct SwellFactors {
  float uorb;  ///< Significant orbital velocity (UORB).
  float pturb; ///< Weight of the turbulent part (PTURB).
  float pvisc; ///< Weight of the viscous part (PVISC).
  float fw;    ///< Friction factor (FW).
  float fu;    ///< Coefficient of the friction velocity (FU).
  float fud;   ///< Directional coefficient (FUD).
};

// --- swell_factors ----------------------------------------------------------
/**
 * @brief Orbital velocity, Reynolds number and friction factor for the swell
 * dissipation (section 1.b of W3SIN4).
 * @param a Action density (size nspec).
 * @param cg Group velocities (size nk).
 * @param z0noz Roughness length for the swell (Z0NOZ).
 * @param grid Settings and constants.
 * @param bins Frequencies.
 * @param fwtable Friction factor table FWTABLE.
 * @return The factors.
 */
SwellFactors swell_factors(const std::span<const float> a,
                           const std::span<const float> cg, const float z0noz,
                           const St4SinGrid &grid, const St4SinBins &bins,
                           const std::span<const float> fwtable) noexcept {
  const auto &sw = grid.sswellf;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  float uorb = 0.;
  float aorb = 0.;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    float eb = 0.;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      eb = eb + a[ith + (ik * nth)];
    }
    // variances of the orbital velocity and surface elevation
    const float sig = bins.sig[ik];
    uorb = uorb + (eb * (sig * sig) * bins.dden[ik] / cg[ik]);
    aorb = aorb + (eb * bins.dden[ik] / cg[ik]); // correct for deep water only
  }
  SwellFactors f{};
  f.uorb = 2 * std::sqrt(uorb); // significant orbital amplitude
  const float aorb1 = 2 * std::pow(aorb, 1 - (0.5F * sw[5]));
  const float re = 4 * f.uorb * aorb1 / grid.nu_air; // Reynolds number
  // swell dissipation based on the Reynolds number
  if (sw[3] > 0) {
    if (sw[6] > 0.) {
      const float smooth = 0.5F * std::tanh((re - sw[3]) / sw[6]);
      f.pturb = (0.5F + smooth);
      f.pvisc = (0.5F - smooth);
    } else if (re <= sw[3]) {
      f.pturb = 0.;
      f.pvisc = 1.;
    } else {
      f.pturb = 1.;
      f.pvisc = 0.;
    }
  } else {
    f.pturb = 1.;
    f.pvisc = 1.;
  }
  if (sw[1] == 0) {
    f.fw = std::max(0.F, std::abs(sw[2]));
    f.fu = 0.;
    f.fud = 0.;
  } else {
    f.fu = std::abs(sw[2]);
    f.fud = sw[1];
    aorb = 2 * std::sqrt(aorb);
    const float xi =
        (std::log10(std::max(3.F, aorb / z0noz)) - grid.abmin) / grid.delab;
    const int ind = std::min(grid.sizefwtable - 1, static_cast<int>(xi));
    const float deli1 = std::min(1.F, xi - static_cast<float>(ind));
    const float deli2 = 1.F - deli1;
    const auto k = static_cast<std::size_t>(ind);
    f.fw = (fwtable[k] * deli2) + (fwtable[k + 1] * deli1);
  }
  return f;
}

// --- StressSums -------------------------------------------------------------
/**
 * @brief Positive and negative wave-supported stress of one realization of
 * the friction velocity (STRESSSTAB and STRESSSTABN of W3SIN4).
 */
struct StressSums {
  float x = 0.0F;    ///< Positive stress, x component.
  float y = 0.0F;    ///< Positive stress, y component.
  float nx = 0.0F;   ///< Negative stress, x component.
  float ny = 0.0F;   ///< Negative stress, y component.
  float taux = 0.0F; ///< Total stress TAUX of the realization.
  float tauy = 0.0F; ///< Total stress TAUY of the realization.
  float cosu = 0.0F; ///< COSU of the last frequency.
  float sinu = 0.0F; ///< SINU of the last frequency.
};

// --- SinContext -------------------------------------------------------------
/**
 * @brief Inputs of the resolved part of W3SIN4.
 */
struct SinContext {
  std::span<const float> a;  ///< Action density (size nspec).
  std::span<const float> cg; ///< Group velocities (size nk).
  std::span<const float> k;  ///< Wavenumber of each bin (size nspec).
  St4SinInput in;            ///< Local conditions.
  St4SinGrid g;              ///< Settings.
  St4SinBins b;              ///< Frequencies and directions.
  SwellFactors sw;           ///< Swell factors.
};

// --- resolved_input ---------------------------------------------------------
/**
 * @brief Diagonal term and wave-supported stress of the resolved spectrum for
 * one friction velocity (section 2 of W3SIN4, loop over IK).
 * @param c The context.
 * @param ust Friction velocity of the realization (UST).
 * @param[out] dstab Diagonal term of the realization (size nspec).
 * @param[out] llws Wind sea flags (size nspec).
 * @return The stresses.
 */
StressSums resolved_input(const SinContext &c, const float ust,
                          const std::span<float> dstab,
                          const std::span<int> llws) noexcept {
  const St4SinGrid &g = c.g;
  const auto &swf = g.sswellf;
  const auto nk = static_cast<std::size_t>(g.nk);
  const auto nth = static_cast<std::size_t>(g.nth);
  const float const0 = g.bbeta / (g.kappa * g.kappa) * c.in.drat;
  const float shelter = std::abs(g.ttauwshelter);
  StressSums st;
  st.taux = (ust * ust) * std::cos(c.in.usdir);
  st.tauy = (ust * ust) * std::sin(c.in.usdir);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    const float taupx = st.taux - (shelter * st.x);
    const float taupy = st.tauy - (shelter * st.y);
    // With MIN and MAX the bug should disappear.... but where did it come
    // from? (comment of the Fortran code)
    const float ustp =
        std::min(std::pow((taupx * taupx) + (taupy * taupy), 0.25F),
                 std::max(0.3F, ust));
    const float usdirp = std::atan2(taupy, taupx);
    st.cosu = std::cos(usdirp);
    st.sinu = std::sin(usdirp);
    const std::size_t is0 = ik * nth;
    const float k = c.k[is0];
    const float sig2 = c.b.sig2[is0];
    const float cm = k / sig2;               // inverse of phase speed
    const float ucn = (ustp * cm) + g.zzalp; // inverse wave age
    const float const2 =
        c.b.dden2[is0] / c.cg[ik] * g.grav / (c.b.sig[ik] / k * c.in.drat);
    const float cnst = sig2 * const0;
    const float zcn = std::log(k * c.in.z0);
    // swell factors
    const float swellcoefv =
        -swf[4] * c.in.drat * 2 * k * std::sqrt(2 * g.nu_air * sig2);
    const float swellcoeft = -c.in.drat * swf[0] * 16 * (sig2 * sig2) / g.grav;
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + is0;
      const float coswind = (c.b.ecos[is] * st.cosu) + (c.b.esin[is] * st.sinu);
      float d = 0.0F;
      int lw = 0;
      if (coswind > 0.01F) {
        const float x = coswind * ucn;
        const float zarg = g.kappa / x;
        const float zlog = zcn + zarg;
        if (zlog < 0.) {
          d = cnst * std::exp(zlog) * fourth_power(zlog) * ucn * ucn *
              std::pow(coswind, g.ssinthp);
          lw = 1;
        }
        // Added for consistency with ECWAM implsch.F
        if (28.F * cm * c.in.ustar * coswind >= 1) {
          lw = 1;
        }
      }
      if ((swf[0] != 0. && d < 1E-7F * c.b.sig2[is]) || swf[2] > 0) {
        const float dvisc = swellcoefv;
        const float dturb =
            swellcoeft *
            ((c.sw.fw * c.sw.uorb) + ((c.sw.fu + (c.sw.fud * coswind)) * ustp));
        d = d + (c.sw.pturb * dturb) + (c.sw.pvisc * dvisc);
      }
      dstab[is] = d;
      llws[is] = lw;
      // Sums up the wave-supported stress
      const float temp2 = const2 * d * c.a[is];
      if (d < 0) {
        st.nx = st.nx + (temp2 * c.b.ecos[is]);
        st.ny = st.ny + (temp2 * c.b.esin[is]);
      } else {
        st.x = st.x + (temp2 * c.b.ecos[is]);
        st.y = st.y + (temp2 * c.b.esin[is]);
      }
    }
  }
  return st;
}

} // namespace

// --- compute_calc_ustar -----------------------------------------------------
/**
 * @brief Friction velocity, roughness length and Charnock coefficient for a
 * wind speed and wave-supported stress (CALC_USTAR).
 * @details Translation of CALC_USTAR: with SINTAILPAR(1) > 0.5 bilinear
 * interpolation in the table TAUT, otherwise Newton iterations for u* in the
 * logarithmic profile with the Charnock relation and the roughness modified
 * by the wave-supported stress, Z1 = Z0 / SQRT(1 - TAUW / TAU) (quasi-linear
 * theory), optionally with the Charnock coefficient of CAPCHNK. The roughness
 * length and Charnock coefficient follow from u*.
 * @param windspeed Wind speed at ZZWND (WINDSPEED).
 * @param tauw Wave-supported stress (TAUW).
 * @param grid Settings and constants.
 * @param taut Table TAUT (used if SINTAILPAR(1) > 0.5).
 * @return The friction velocity, roughness length and Charnock coefficient.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 CALC_USTAR (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4Ustar compute_calc_ustar(const float windspeed, const float tauw,
                            const St4SinGrid &grid,
                            const std::span<const float> taut) noexcept {
  const auto &cap = grid.capchnk;
  float chath = grid.aalpha;
  St4Ustar r{.ustar = 0.0F, .z0 = 0.0F, .charn = 0.0F};
  if (grid.sintailpar[0] > 0.5) {
    const float tauw_local = std::max(0.F, std::min(grid.tauwmax, tauw));
    const float xi = std::sqrt(tauw_local) / grid.deltauw;
    const int ind = std::min(grid.itaumax - 1, static_cast<int>(xi));
    const float deli1 = std::min(1.F, xi - static_cast<float>(ind));
    const float deli2 = 1.F - deli1;
    const float xj = windspeed / grid.delu;
    const int j = std::min(grid.jumax - 1, static_cast<int>(xj));
    const float delj1 = std::min(1.F, xj - static_cast<float>(j));
    const float delj2 = 1.F - delj1;
    const auto ni = static_cast<std::size_t>(grid.itaumax) + 1;
    const auto t = [&](const int i, const int jj) {
      return taut[static_cast<std::size_t>(i) +
                  (ni * static_cast<std::size_t>(jj))];
    };
    r.ustar = (((t(ind, j) * deli2) + (t(ind + 1, j) * deli1)) * delj2) +
              (((t(ind, j + 1) * deli2) + (t(ind + 1, j + 1) * deli1)) * delj1);
  } else {
    float xmin = 0.0F;
    if (cap[0] == 1.) {
      // Charnock coefficient of Donelan (2018): minimum and reduction for
      // winds above a threshold
      chath = cap[1] + (0.5F * (cap[2] - cap[1]) *
                        (1 - std::tanh((windspeed - cap[3]) / cap[4])));
      xmin = 0.15F * (cap[2] - chath);
    } else {
      xmin = 0.;
    }
    const float tauw_local = tauw;
    const float wcd = std::sqrt(kCdrag);
    const float ustold = windspeed * wcd;
    float tauold = std::max(ustold * ustold, tauw_local + kEps1);
    float ust = 0.0F;
    // Newton method to solve for ustar in U=ustar*log(Z/Z0)
    for (int iter = 1; iter <= kUstarIterations; ++iter) {
      const float x = std::max(tauw_local / tauold, xmin);
      ust = std::sqrt(tauold);
      float zz00 = chath * tauold / grid.grav;
      if (grid.zz0max != 0) {
        zz00 = std::min(zz00, grid.zz0max);
      }
      // Corrects roughness ZZ00 for quasi-linear effect
      float zz0 = zz00 / std::pow(1.F - x, kXm);
      const float znu = 0.11F * grid.nu_air / std::max(1E-6F, ust);
      zz0 = (grid.sintailpar[4] * znu) + zz0;
      const float lnz = std::log(grid.zzwnd / zz0);
      const float f = ust - (grid.kappa * windspeed / lnz);
      const float delf = 1.F - (grid.kappa * windspeed / (lnz * lnz) * 2.F /
                                ust * (1.F - ((kXm + 1) * x)) / (1.F - x));
      ust = ust - (f / delf);
      tauold = std::max(ust * ust, tauw_local + kEps1);
    }
    r.ustar = ust;
  }
  // Determines roughness length
  if (r.ustar > 0.001) {
    const float sqrtcdm1 = std::min(100.0F, windspeed / r.ustar);
    r.z0 = grid.zzwnd * std::exp(-grid.kappa * sqrtcdm1);
    r.charn = grid.grav * r.z0 / (r.ustar * r.ustar);
  } else {
    if (r.ustar > 0) {
      const float sqrtcdm1 = std::min(100.0F, windspeed / r.ustar);
      r.z0 = grid.zzwnd * std::exp(-grid.kappa * sqrtcdm1);
    } else {
      r.z0 = chath * 0.001F * 0.001F / grid.grav;
    }
    r.charn = chath;
  }
  if (cap[0] == 1) {
    // Problem with large values of CHARN for low winds
    r.charn = std::min(0.09F, r.charn);
    r.charn = std::max(r.charn, chath); // IF (CHARN < CHATH) CHARN = CHATH
  }
  return r;
}

// --- compute_w3spr4 ---------------------------------------------------------
/**
 * @brief Mean wave parameters and friction velocity for ST4 (W3SPR4).
 * @details Translation of W3SPR4: (1) integrals over directions, the maximum
 * and the mean direction of the long waves, (2) integrals over frequencies,
 * (3) the parametric tail, (4) the mean parameters, and (5) without FLX5 the
 * friction velocity, roughness length and Charnock coefficient of
 * compute_calc_ustar, the drag coefficient and the stress direction. With
 * FLX5 section 5 is done by the Fortran code (W3FLX5).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param llws Wind sea flags LLWS, 0 or 1 (size nspec).
 * @param wind Wind, wave-supported stress and friction velocity.
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param taut Table TAUT (used if SINTAILPAR(1) > 0.5).
 * @param[in,out] mean Results; cd, z0 and charn are not changed with FLX5.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SPR4 (w3src4md.F90) by F.
 * Ardhuin and H. L. Tolman.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_w3spr4(const std::span<const float> action_density,
                    const std::span<const float> group_velocity,
                    const std::span<const float> wavenumber,
                    const std::span<const int> llws, const St4Wind &wind,
                    const St4SinGrid &grid, const St4SinBins &bins,
                    const std::span<const float> taut,
                    St4MeanParameters &mean) noexcept {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  mean.ustar = std::max(0.0001F, wind.ustar);
  mean.usdir = wind.usdir;
  float emean = 0.;
  float emeanws = 0.;
  float fmeanws = 0.;
  float fmean = 0.;
  float fmean1 = 0.;
  float wnmean = 0.;
  float amax = 0.;
  float elcs = 0.;
  float elsn = 0.;
  float eb_last = 0.;
  float eb2_last = 0.;
  const float fpow = 2.F * grid.wwnmeanptail;
  for (std::size_t ik = 0; ik < nk; ++ik) {
    // 1. Integral over directions and maximum
    float eb = 0.;
    float eb2 = 0.;
    const float sig = bins.sig[ik];
    const float sigfac =
        std::pow(sig, grid.ssdsc12) * bins.dden[ik] / group_velocity[ik];
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (ik * nth);
      const float a = action_density[is];
      eb = eb + a;
      elcs = elcs + (a * bins.ecos[is] * sigfac);
      elsn = elsn + (a * bins.esin[is] * sigfac);
      if (llws[is] != 0) {
        eb2 = eb2 + a;
      }
      amax = std::max(amax, a);
    }
    // 2. Integrate over directions (fused with section 1 per frequency,
    // the order of the sums is unchanged)
    eb = eb * bins.dden[ik] / group_velocity[ik];
    eb2 = eb2 * bins.dden[ik] / group_velocity[ik];
    const float sigp = std::pow(sig, fpow);
    emean = emean + eb;
    fmean = fmean + (eb / sig);
    fmean1 = fmean1 + (eb * sigp);
    wnmean = wnmean + (eb * std::pow(wavenumber[ik], grid.wwnmeanp));
    emeanws = emeanws + eb2;
    fmeanws = fmeanws + (eb2 * sigp);
    eb_last = eb;
    eb2_last = eb2;
  }
  mean.dlwmean = std::atan2(elsn, elcs);
  // 3. Add tail beyond discrete spectrum and get mean pars
  float eband = eb_last / bins.dden[nk - 1];
  emean = emean + (eband * grid.fte);
  fmean = fmean + (eband * grid.ftf);
  fmean1 = fmean1 + (eband * grid.sstxftftail);
  wnmean = wnmean + (eband * grid.sstxftwn);
  eband = eb2_last / bins.dden[nk - 1];
  emeanws = emeanws + (eband * grid.fte);
  fmeanws = fmeanws + (eband * grid.sstxftftail);
  // 4. Final processing
  const float sig_nk = bins.sig[nk - 1];
  fmean = grid.tpiinv * emean / std::max(1.E-7F, fmean);
  if (fmean1 < 1.E-7) {
    fmean1 = grid.tpiinv * sig_nk;
  } else {
    fmean1 =
        grid.tpiinv *
        std::pow(std::max(1.E-7F, fmean1) / std::max(1.E-7F, emean), 1 / fpow);
  }
  wnmean = std::pow(std::max(1.E-7F, wnmean) / std::max(1.E-7F, emean),
                    1 / grid.wwnmeanp);
  if (fmeanws < 1.E-7 || emeanws < 1.E-7) {
    fmeanws = grid.tpiinv * sig_nk;
  } else {
    fmeanws = grid.tpiinv *
              std::pow(std::max(1.E-7F, fmeanws) / std::max(1.E-7F, emeanws),
                       1 / fpow);
  }
  mean.emean = emean;
  mean.fmean = fmean;
  mean.fmean1 = fmean1;
  mean.wnmean = wnmean;
  mean.amax = amax;
  mean.fmeanws = fmeanws;
  // 5. Cd and z0 (with FLX5 in the Fortran code)
  if (grid.flx5 == 0) {
    const float tauw =
        std::sqrt((wind.tauwx * wind.tauwx) + (wind.tauwy * wind.tauwy));
    const St4Ustar u = compute_calc_ustar(wind.u, tauw, grid, taut);
    mean.ustar = u.ustar;
    mean.z0 = u.z0;
    mean.charn = u.charn;
    const float unz = std::max(0.01F, wind.u);
    const float ratio = mean.ustar / unz;
    mean.cd = ratio * ratio;
    mean.usdir = wind.udir;
  }
}

// --- compute_w3sin4 ---------------------------------------------------------
/**
 * @brief ST4 wind input for one spatial point (W3SIN4).
 * @details Translation of W3SIN4: (1) roughness lengths, orbital velocity
 * and swell factors, (2) the input of Janssen (1991) with the sheltering of
 * the stress, the swell dissipation and the wave-supported stress of the
 * resolved spectrum (with STAB3 averaged over two friction velocities for
 * the gustiness), and (3) the stress of the tail, integrated or from the
 * tables, and the limit of the wave-supported stress (ECWAM).
 * @param action_density Action density (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumber of each spectral bin (size nspec).
 * @param input Local conditions.
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param tables Lookup tables.
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @param[out] llws Wind sea flags LLWS, 0 or 1 (size nspec).
 * @return The wave-supported stresses.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 W3SIN4 (w3src4md.F90) by F.
 * Ardhuin and H. L. Tolman.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4Stress compute_w3sin4(const std::span<const float> action_density,
                         const std::span<const float> group_velocity,
                         const std::span<const float> wavenumber,
                         const St4SinInput &input, const St4SinGrid &grid,
                         const St4SinBins &bins, const St4SinTables &tables,
                         const std::span<float> source_term,
                         const std::span<float> diagonal_term,
                         const std::span<int> llws) {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  // 1.a estimation of surface roughness parameters
  const float z0visc = 0.1F * grid.nu_air / std::max(0.0001F, input.ustar);
  const float z0noz = std::max(z0visc, grid.zz0rat * input.z0);
  // 1.b estimation of surface orbital velocity and displacement
  const SinContext c{
      .a = action_density,
      .cg = group_velocity,
      .k = wavenumber,
      .in = input,
      .g = grid,
      .b = bins,
      .sw = swell_factors(action_density, group_velocity, z0noz, grid, bins,
                          tables.fwtable),
  };
  // 2. Diagonal
  StressSums st;
  if (grid.stab3 != 0) {
    // Gustiness (STAB3): AS is the air-sea temperature difference (Abdalla
    // and Cavaleri, JGR 2002); AS is typically NaN on land
    const float usigma =
        std::isnan(input.as) ? 0.F : std::max(0.F, -0.025F * input.as);
    const float ustarsigma = (1.0F + (input.u / (10.F + input.u))) * usigma;
    std::vector<float> d1(nspec, 0.0F);
    std::vector<float> d2(nspec, 0.0F);
    const StressSums s1 =
        resolved_input(c, input.ustar * (1.F - ustarsigma), d1, llws);
    const StressSums s2 =
        resolved_input(c, input.ustar * (1.F + ustarsigma), d2, llws);
    for (std::size_t is = 0; is < nspec; ++is) {
      diagonal_term[is] = 0.5F * (d1[is] + d2[is]);
    }
    // Possible bug (kept): TAUX, TAUY, COSU and SINU of the second
    // realization are used for the tail (see the file description)
    st = s2;
    st.x = 0.5F * (s1.x + s2.x);
    st.y = 0.5F * (s1.y + s2.y);
    st.nx = 0.5F * (s1.nx + s2.nx);
    st.ny = 0.5F * (s1.ny + s2.ny);
  } else {
    st = resolved_input(c, input.ustar, diagonal_term, llws);
  }
  for (std::size_t is = 0; is < nspec; ++is) {
    source_term[is] = diagonal_term[is] * action_density[is];
  }
  St4Stress out{.tauwx = 0.0F, .tauwy = 0.0F, .tauwnx = st.nx, .tauwny = st.ny};
  // 3. Stress of the tail
  const float shelter = std::abs(grid.ttauwshelter);
  const float taupx = st.taux - (shelter * st.x);
  const float taupy = st.tauy - (shelter * st.y);
  const float ustp = std::pow((taupx * taupx) + (taupy * taupy), 0.25F);
  const float usdirp = std::atan2(taupy, taupx);
  const float ust = ustp;
  // high-frequency contribution: conversion of E(f,theta) of WAM to
  // A(k,theta) of WW3 in CONST0
  const float sig_nk = bins.sig[nk - 1];
  const float tconst0 = grid.dth * fifth_power(sig_nk) /
                        ((grid.grav * grid.grav) * grid.tpi) * grid.tpi *
                        sig_nk / group_velocity[nk - 1];
  // Possible bug (kept): COSU and SINU of the last band of the loop, not of
  // USDIRP (see the file description)
  float temp = 0.;
  for (std::size_t ith = 0; ith < nth; ++ith) {
    const std::size_t is = ith + ((nk - 1) * nth);
    const float coswind = (bins.ecos[is] * st.cosu) + (bins.esin[is] * st.sinu);
    temp = temp + (action_density[is] * cube(std::max(0.F, coswind)));
  }
  const float levtail0 = tconst0 * temp;
  float tauhf = 0.0F;
  if (grid.sintailpar[0] < 0.5) {
    tauhf = tail_stress_integral(ust, input.z0, levtail0, grid, sig_nk);
  } else {
    tauhf = tail_stress_table(ust, input.z0, levtail0, grid, tables);
  }
  out.tauwx = st.x + (tauhf * std::cos(usdirp));
  out.tauwy = st.y + (tauhf * std::sin(usdirp));
  // Reduces tail effect to make sure that wave-supported stress is less than
  // total stress, this is borrowed from ECWAM Stresso.F
  const float tauw =
      std::sqrt((out.tauwx * out.tauwx) + (out.tauwy * out.tauwy));
  const float ustm = std::max(kEps2, input.ustar);
  const float ust2 = ustm * ustm;
  const float tauwb = std::min(tauw, std::max(kEps2 * kEps2, ust2 - kEps1));
  if (tauwb < tauw) {
    out.tauwx = out.tauwx * tauwb / tauw;
    out.tauwy = out.tauwy * tauwb / tauw;
  }
  return out;
}

// --- INSIN4 and the TABU routines -------------------------------------------

namespace {

/// Number of integration steps of TABU_TAUHF and TABU_TAUHF2 (JTOT).
constexpr int kTabSteps = 250;
/// Lowest nondimensional frequency of the tail integration (X0).
constexpr float kTabX0 = 0.05F;
/// Largest friction velocity of TAUHFT and TAUHFT2 (USTARM).
constexpr float kUstarMax = 5.F;
/// Factor of the largest Charnock coefficient of TAUHFT (ALPHAM / AALPHA).
constexpr float kAlphaFactor = 20.F;
/// Relative accuracy of the dispersion relation in INSIN4 (WAVNU2 EPS).
constexpr float kWavnuAccuracy = 1E-7F;
/// Largest number of iterations of the dispersion relation (WAVNU2 NMAX).
constexpr int kWavnuIterations = 15;
/// Limit on k h (and 2 k h) above which WAVNU2 uses deep water expressions.
constexpr float kDeepLimit = 25.0F;

// --- integer_power ----------------------------------------------------------
/**
 * @brief Real value to an integer power, as gfortran (x**n with a variable
 * integer n, __powisf2 of libgcc, as in NL3_ww3.cpp).
 * @param value The value x.
 * @param exponent The power n.
 * @return x**n.
 */
float integer_power(float value, const int exponent) noexcept {
  unsigned int n = exponent < 0 ? 0U - static_cast<unsigned int>(exponent)
                                : static_cast<unsigned int>(exponent);
  float result = (n % 2U) != 0U ? value : 1.0F;
  while ((n >>= 1U) != 0U) {
    value = value * value;
    if ((n % 2U) != 0U) {
      result = result * value;
    }
  }
  return exponent < 0 ? 1.0F / result : result;
}

// --- wavnu2 -----------------------------------------------------------------
/**
 * @brief Wavenumber of the dispersion relation with Newton iterations
 * (WAVNU2 of w3dispmd.F90, as in NL3_ww3.cpp but with the accuracy and the
 * number of iterations of INSIN4).
 * @param w Radian frequency.
 * @param h Water depth.
 * @param grav Acceleration of gravity.
 * @return The wavenumber (the group velocity is not used by INSIN4).
 */
float wavnu2(const float w, const float h, const float grav) noexcept {
  float kold = 0.0F;
  const float w0 = std::abs(w);
  float k = 0.0F;
  if (w0 < std::sqrt(grav / h)) {
    k = w0 / std::sqrt(grav * h);
  } else {
    k = w0 * w0 / grav;
  }
  for (int i = 1; i <= kWavnuIterations; ++i) {
    const float dif = std::abs(k - kold);
    const float rdif = (k != 0.0F) ? dif / k : 0.0F;
    if (dif < kWavnuAccuracy && rdif < kWavnuAccuracy) {
      break;
    }
    kold = k;
    const float f = (grav * kold * std::tanh(kold * h)) - (w0 * w0);
    float fd = 0.0F;
    if (kold * h > kDeepLimit) {
      fd = grav * std::tanh(kold * h);
    } else {
      const float c = std::cosh(kold * h);
      fd = (grav * std::tanh(kold * h)) + (grav * kold * h / (c * c));
    }
    k = kold - (f / fd);
  }
  return w < 0.0F ? -k : k;
}

// --- tail_integrand ---------------------------------------------------------
/**
 * @brief Growth parameter of the tail of TABU_TAUHF and TABU_TAUHF2 (ZBETA)
 * at the phase speed cm.
 * @param ust Friction velocity.
 * @param cm Phase speed.
 * @param zz0 Roughness length.
 * @param const1 BBETA / KAPPA**2.
 * @param grid Settings and constants.
 * @return ZBETA.
 */
float tail_integrand(const float ust, const float cm, const float zz0,
                     const float const1, const St4TabGrid &grid) noexcept {
  // inverse wave age, shifted by ZZALP (tuning)
  const float zx = (ust / cm) + grid.zzalp;
  const float zarg = std::min(20.F, grid.kappa / zx);
  const float zmu = std::min(1.F, grid.grav * zz0 / (cm * cm) * std::exp(zarg));
  const float zlog = std::min(0.F, std::log(zmu));
  return const1 * zmu * fourth_power(zlog);
}

// --- trapezoid_weight -------------------------------------------------------
/**
 * @brief Weight of the trapezoidal rule W(J) of the TABU routines.
 * @param j Step (1 to JTOT).
 * @return 0.5 for the first and last steps, otherwise 1.
 */
constexpr float trapezoid_weight(const int j) noexcept {
  return (j == 1 || j == kTabSteps) ? 0.5F : 1.F;
}

// --- saturation_indices -----------------------------------------------------
/**
 * @brief Indices and weights for the integration of the saturation (section
 * 2.a of INSIN4).
 * @param grid Settings and constants.
 * @param bins Directions.
 * @param tables Tables to fill (SATINDICES, SATWEIGHTS).
 */
void saturation_indices(const St4TabGrid &grid, const St4InitBins &bins,
                        const St4InitTables &tables) noexcept {
  std::ranges::fill(tables.satindices, 1);
  if (grid.ssdsdth < 180) {
    std::ranges::fill(tables.satweights, 0.0F);
    const int sdsnth = std::min(
        static_cast<int>(std::lround(grid.ssdsdth / (grid.dth * grid.rade))),
        (grid.nth / 2) - 1);
    const auto nsat = static_cast<std::size_t>(grid.nsat);
    for (int ith = 1; ith <= grid.nth; ++ith) {
      for (int i_int = ith - sdsnth; i_int <= ith + sdsnth; ++i_int) {
        int j_int = i_int;
        if (i_int < 1) {
          j_int = i_int + grid.nth;
        }
        if (i_int > grid.nth) {
          j_int = i_int - grid.nth;
        }
        const std::size_t ij =
            static_cast<std::size_t>(i_int - (ith - sdsnth)) +
            (nsat * static_cast<std::size_t>(ith - 1));
        tables.satindices[ij] = j_int;
        // Possible bug (kept): NaN for a negative cosine with a non-integer
        // power (see the file description)
        tables.satweights[ij] =
            std::pow(std::cos(bins.th[static_cast<std::size_t>(ith - 1)] -
                              bins.th[static_cast<std::size_t>(j_int - 1)]),
                     grid.ssdscos);
      }
    }
  } else {
    std::ranges::fill(tables.satweights, 1.0F);
  }
}

// --- window_indices ---------------------------------------------------------
/**
 * @brief Upper indices of the frequency windows of breaking option 2 for
 * each depth (IKTAB, first part of the precomputations of INSIN4 for
 * SSDSBCK > 0).
 * @param grid Settings and constants.
 * @param bins Frequencies.
 * @param iktab IKTAB to fill (set to 0 by the caller).
 */
void window_indices(const St4TabGrid &grid, const St4InitBins &bins,
                    const std::span<int> iktab) noexcept {
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto ldiktab = static_cast<std::size_t>(grid.ldiktab);
  // Banner et al. 2002: Hp=4*sqrt(int_0.7^1.3fp E df), SSDSBINT=0.3
  const float binf = (1 - grid.ssdsbint);
  const float bsup = (1 + grid.ssdsbint);
  const float ratio = bsup / binf;
  const float ratio2 = ratio * ratio;
  for (int id = 1; id <= grid.ndtab; ++id) {
    int toto = 0;
    const auto prof = static_cast<float>(id);
    for (std::size_t ikl = 0; ikl < nk; ++ikl) {
      const float k1 = wavnu2(bins.sig[ikl], prof, grid.grav);
      const float k2 = ratio2 * k1; // wavenumber upper boundary
      // corresponding frequency upper boundary
      const float sigtab =
          std::sqrt(grid.grav * k2 * std::tanh(k2 * static_cast<float>(id)));
      int &it = iktab[ikl + (ldiktab * static_cast<std::size_t>(id - 1))];
      if (sigtab <= bins.sig[0]) {
        it = 1;
      }
      if (sigtab > bins.sig[nk - 1]) {
        it = grid.nk + toto; // in W3SDS4 only windows with IKSUP <= NK
        toto = 1;
      }
      for (std::size_t ik = 0; ik + 1 < nk; ++ik) {
        if (bins.sig[ik] < sigtab && bins.sig[ik + 1] >= sigtab) {
          // seeks the indices of the upper boundary
          const float diff1 = sigtab - bins.sig[ik];
          const float diff2 = bins.sig[ik + 1] - sigtab;
          it = static_cast<int>(ik) + (diff1 < diff2 ? 1 : 2);
        }
      }
    }
  }
}

// --- breaking_tables --------------------------------------------------------
/**
 * @brief Tabulated dissipation DCKI and breaking probability QBI of breaking
 * option 2 (second part of the precomputations of INSIN4 for SSDSBCK > 0).
 * @param grid Settings and constants.
 * @param dcki DCKI to fill.
 * @param qbi QBI to fill.
 */
void breaking_tables(const St4TabGrid &grid, const std::span<float> dcki,
                     const std::span<float> qbi) noexcept {
  const float dhs = grid.khsmax / static_cast<float>(grid.nkhs);
  const float dkh = grid.khmax / static_cast<float>(grid.nkhi);
  const auto nkhs = static_cast<std::size_t>(grid.nkhs);
  // SQRT(2.) of the Fortran code (correctly rounded, as std::sqrt(2.F))
  constexpr float sqrt2 = std::numbers::sqrt2_v<float>;
  std::ranges::fill(dcki, 0.0F);
  std::ranges::fill(qbi, 0.0F);
  for (int ikd = 1; ikd <= grid.nkd; ++ikd) {
    float khs = 0.;
    const float kd = integer_power(grid.fac_kd1, ikd - grid.fac_kd2);
    const float xt = std::tanh(kd);
    float gam =
        (1.0314F * cube(xt)) - (1.9958F * (xt * xt)) + (1.5522F * xt) + 0.1885F;
    gam = gam / 2.15F;
    const float gxt = gam * xt;
    const float sxt = sqrt2 * gam * xt;
    const float eps_fac = grid.ssdsbck / std::pow(xt, grid.ssdshck);
    const float sq = std::sqrt(grid.grav / xt);
    for (std::size_t ikhs = 0; ikhs < nkhs; ++ikhs) {
      float kh = 0.;
      khs = khs + dhs;
      const std::size_t it = ikhs + (nkhs * static_cast<std::size_t>(ikd - 1));
      float dsum = dcki[it];
      float qsum = qbi[it];
      for (int ikh = 1; ikh <= grid.nkhi; ++ikh) {
        kh = kh + dkh;
        const float r = kh / khs;
        const float pr = (4.F * kh / (khs * khs)) * std::exp(-(2 * (r * r)));
        const float q = khs / sxt;
        const float w = grid.ssdsabk * (q * q) *
                        (1 - std::exp(-std::pow(kh / gxt, grid.ssdspbk)));
        const float eps = -(std::pow(eps_fac * kh, 3.F) / 4) * sq;
        dsum = dsum + (pr * w * eps * dkh);
        qsum = qsum + (pr * w * dkh);
      }
      dcki[it] = dsum;
      qbi[it] = qsum;
    }
  }
  for (float &q : qbi) {
    q = std::min(q, 1.F); // WHERE (QBI > 1.) QBI = 1.
  }
}

// --- cumulative_weights -----------------------------------------------------
/**
 * @brief Weights of the cumulative effect CUMULW (section 3 of INSIN4, for
 * SSDSC(3) < 0).
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param dikcumul Difference in frequency bands of the cumulative effect.
 * @param cumulw CUMULW to fill (set to 0 by the caller).
 */
void cumulative_weights(const St4TabGrid &grid, const St4InitBins &bins,
                        const int dikcumul,
                        const std::span<float> cumulw) noexcept {
  const auto nth = static_cast<std::size_t>(grid.nth);
  const auto ldcumulw = static_cast<std::size_t>(grid.ldcumulw);
  for (int ik = 1; ik <= grid.nk; ++ik) {
    const auto k = static_cast<std::size_t>(ik - 1);
    const float c = grid.grav / bins.sig[k]; // Valid in deep water only
    for (std::size_t ith = 0; ith < nth; ++ith) {
      const std::size_t is = ith + (k * nth);
      for (int ik2 = 1; ik2 <= ik - dikcumul; ++ik2) {
        const auto k2 = static_cast<std::size_t>(ik2 - 1);
        const float c2 = grid.grav / bins.sig[k2]; // Valid in deep water only
        for (std::size_t ith2 = 0; ith2 < nth; ++ith2) {
          const std::size_t is2 = ith2 + (k2 * nth);
          // Possible bug (kept): ECOS(1+ABS(ITH2-ITH)) is cos(dtheta) only
          // if TH(1) = 0 (see the file description)
          const std::size_t ie = ith2 > ith ? ith2 - ith : ith - ith2;
          cumulw[is2 + (ldcumulw * is)] =
              std::sqrt((c * c) + (c2 * c2) - (2 * c * c2 * bins.ecos[ie])) *
              bins.dsip[k2] / (0.5F * c2) * grid.dth;
        }
      }
    }
  }
}

} // namespace

// --- compute_tabu_stress ----------------------------------------------------
/**
 * @brief Table of the friction velocity TAUT(TAUW, U10) (TABU_STRESS).
 * @details Translation of TABU_STRESS (adapted from WAM, P. A. E. M.
 * Janssen, and J. Bidlot): for each wave-supported stress and wind speed,
 * 10 Newton iterations for the total stress of the steady-state wind profile
 * with the Charnock roughness modified by the wave-supported stress, Z1 =
 * Z0 / SQRT(1 - TAUW / TAU). TAUT is the square root of the total stress;
 * zero wind gives zero stress (Bidlot 1996).
 * @param grid Settings and constants.
 * @param[out] taut TAUT(0:ITAUMAX, 0:JUMAX) in Fortran order.
 * @param[in,out] inc Increments; delu and deltauw are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 TABU_STRESS (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_stress(const St4TabGrid &grid, const std::span<float> taut,
                         St4TabIncrements &inc) noexcept {
  inc.delu = grid.umax / static_cast<float>(grid.jumax);
  inc.deltauw = grid.tauwmax / static_cast<float>(grid.itaumax);
  const auto ni = static_cast<std::size_t>(grid.itaumax) + 1;
  for (int i = 0; i <= grid.itaumax; ++i) {
    const float t = static_cast<float>(i) * inc.deltauw;
    const float ztauw = t * t;
    for (int j = 0; j <= grid.jumax; ++j) {
      const float utop = static_cast<float>(j) * inc.delu;
      const float wcd = std::sqrt(kCdrag);
      const float ustold = utop * wcd;
      float tauold = std::max(ustold * ustold, ztauw + kEps1);
      for (int iter = 1; iter <= kUstarIterations; ++iter) {
        const float x = ztauw / tauold;
        float ust = std::sqrt(tauold);
        float zz00 = grid.aalpha * tauold / grid.grav;
        if (grid.zz0max != 0) {
          zz00 = std::min(zz00, grid.zz0max);
        }
        // Corrects roughness ZZ00 for quasi-linear effect
        const float zz0 = zz00 / std::pow(1.F - x, kXm);
        const float lnz = std::log(grid.zzwnd / zz0);
        const float f = ust - (grid.kappa * utop / lnz);
        const float delf = 1.F - (grid.kappa * utop / (lnz * lnz) * 2.F / ust *
                                  (1.F - ((kXm + 1) * x)) / (1.F - x));
        ust = ust - (f / delf);
        tauold = std::max(ust * ust, ztauw + kEps1);
      }
      taut[static_cast<std::size_t>(i) + (ni * static_cast<std::size_t>(j))] =
          std::sqrt(tauold);
    }
  }
  // Force zero wind to have zero stress (Bidlot 1996)
  for (std::size_t i = 0; i < ni; ++i) {
    taut[i] = 0.0F;
  }
}

// --- compute_tabu_tauhf -----------------------------------------------------
/**
 * @brief Table of the high-frequency wave-supported stress TAUHFT(u*,
 * alpha) (TABU_TAUHF).
 * @details Translation of TABU_TAUHF (Bidlot and Janssen, 2003): for each
 * friction velocity and Charnock coefficient, the stress of the tail is
 * integrated with the trapezoidal rule over the nondimensional frequency
 * from MAX(SIGMAX, 0.05 g / u*) to 1, with the deep water phase speed.
 * @param sigmax Highest radian frequency of the model (SIGMAX).
 * @param grid Settings and constants.
 * @param[out] tauhft TAUHFT(0:IUSTAR, 0:IALPHA) in Fortran order.
 * @param[in,out] inc Increments; delust and delalp are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 TABU_TAUHF (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_tauhf(const float sigmax, const St4TabGrid &grid,
                        const std::span<float> tauhft,
                        St4TabIncrements &inc) noexcept {
  const float alpham = kAlphaFactor * grid.aalpha;
  inc.delust = kUstarMax / static_cast<float>(grid.iustar);
  inc.delalp = alpham / static_cast<float>(grid.ialpha);
  const float const1 = grid.bbeta / (grid.kappa * grid.kappa);
  const float omegac = sigmax;
  const auto nu = static_cast<std::size_t>(grid.iustar) + 1;
  std::ranges::fill(tauhft, 0.0F); // table initialization
  for (int l = 0; l <= grid.ialpha; ++l) {
    for (int k = 0; k <= grid.iustar; ++k) {
      const float ust = std::max(0.000001F, static_cast<float>(k) * inc.delust);
      float zz00 = (ust * ust) * grid.aalpha / grid.grav;
      if (grid.zz0max != 0) {
        zz00 = std::min(zz00, grid.zz0max);
      }
      const float zz0 =
          zz00 * (1 + (static_cast<float>(l) * inc.delalp / grid.aalpha));
      const float omegacc = std::max(omegac, kTabX0 * grid.grav / ust);
      const float yc = omegacc * std::sqrt(zz0 / grid.grav);
      const float dely =
          std::max(0.F, (1.F - yc) / static_cast<float>(kTabSteps));
      // the wave-supported stress is integrated all the way to 0.05*g/UST
      float &tau = tauhft[static_cast<std::size_t>(k) +
                          (nu * static_cast<std::size_t>(l))];
      for (int j = 1; j <= kTabSteps; ++j) {
        const float y = yc + (static_cast<float>(j - 1) * dely);
        const float omega = y * std::sqrt(grid.grav / zz0);
        const float cm = grid.grav / omega; // deep water phase speed
        const float zbeta = tail_integrand(ust, cm, zz0, const1, grid);
        // Power of Y in denominator should be FACHFE-4 tail applied here
        tau = tau + (trapezoid_weight(j) * zbeta / y * dely);
      }
    }
  }
}

// --- compute_tabu_tauhf2 ----------------------------------------------------
/**
 * @brief Tables of the high-frequency wave-supported stress TAUHFT(u*,
 * alpha) and TAUHFT2(u*, alpha, tail level) (TABU_TAUHF2).
 * @details Translation of the computations of TABU_TAUHF2 (the check, read
 * and write of the file ST4TABUHF2.bin stay in the Fortran code): as
 * TABU_TAUHF, but with the Charnock coefficient AALPHA + alpha and without
 * the limit ZZ0MAX, and in addition TAUHFT2 with the friction velocity
 * reduced along the tail by the stress supported by the tail for the tail
 * level (sheltering).
 * @param sigmax Highest radian frequency of the model (SIGMAX).
 * @param grid Settings and constants.
 * @param compute False to set only the increments (tables read from file).
 * @param[out] tauhft TAUHFT(0:IUSTAR, 0:IALPHA) in Fortran order.
 * @param[out] tauhft2 TAUHFT2(0:IUSTAR, 0:IALPHA, 0:ILEVTAIL).
 * @param[in,out] inc Increments; delust, delalp and deltail are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 TABU_TAUHF2 (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_tauhf2(const float sigmax, const St4TabGrid &grid,
                         const bool compute, const std::span<float> tauhft,
                         const std::span<float> tauhft2,
                         St4TabIncrements &inc) noexcept {
  const float alpham = kAlphaFactor * grid.aalpha;
  inc.delust = kUstarMax / static_cast<float>(grid.iustar);
  inc.delalp = alpham / static_cast<float>(grid.ialpha);
  // Possible bug (kept): ALPHAM instead of LEVTAILM (see the file
  // description)
  inc.deltail = alpham / static_cast<float>(grid.ilevtail);
  if (!compute) {
    return;
  }
  const float const1 = grid.bbeta / (grid.kappa * grid.kappa);
  const float omegac = sigmax;
  const auto nu = static_cast<std::size_t>(grid.iustar) + 1;
  const auto na = static_cast<std::size_t>(grid.ialpha) + 1;
  std::ranges::fill(tauhft, 0.0F); // table initialization
  for (int k = 0; k <= grid.iustar; ++k) {
    const float ust0 = std::max(0.000001F, static_cast<float>(k) * inc.delust);
    for (int l = 0; l <= grid.ialpha; ++l) {
      const float zz0 = (ust0 * ust0) *
                        (grid.aalpha + (static_cast<float>(l) * inc.delalp)) /
                        grid.grav;
      const float omegacc = std::max(omegac, kTabX0 * grid.grav / ust0);
      const float yc = omegacc * std::sqrt(zz0 / grid.grav);
      const float dely =
          std::max(0.F, (1.F - yc) / static_cast<float>(kTabSteps));
      const std::size_t ikl =
          static_cast<std::size_t>(k) + (nu * static_cast<std::size_t>(l));
      // TAUHFT(K,L) is computed for each tail level I by the Fortran code,
      // with the same result; it is computed once here
      float tau = 0.;
      for (int j = 1; j <= kTabSteps; ++j) {
        const float y = yc + (static_cast<float>(j - 1) * dely);
        const float omega = y * std::sqrt(grid.grav / zz0);
        const float cm = grid.grav / omega; // deep water phase speed
        const float zbeta = tail_integrand(ust0, cm, zz0, const1, grid);
        // Power of Y in denominator should be FACHFE-4
        tau = tau + (trapezoid_weight(j) * zbeta / y * dely);
      }
      tauhft[ikl] = tau;
      // Possible bug (kept): UST is not reset for each tail level I (see the
      // file description)
      float ust = ust0;
      for (int i = 0; i <= grid.ilevtail; ++i) {
        const float levtail = static_cast<float>(i) * inc.deltail;
        float tau2 = 0.;
        float tauw = ust0 * ust0;
        for (int j = 1; j <= kTabSteps; ++j) {
          const float y = yc + (static_cast<float>(j - 1) * dely);
          const float omega = y * std::sqrt(grid.grav / zz0);
          const float cm = grid.grav / omega;
          const float zbeta = tail_integrand(ust, cm, zz0, const1, grid);
          const float wj = trapezoid_weight(j);
          const float r = ust / ust0;
          tau2 = tau2 + (wj * zbeta * (r * r) / y * dely);
          tauw = tauw - (wj * (ust * ust) * zbeta * levtail / y * dely);
          ust = std::sqrt(std::max(0.F, tauw));
        }
        tauhft2[ikl + (nu * na * static_cast<std::size_t>(i))] = tau2;
      }
    }
  }
}

// --- compute_insin4 ---------------------------------------------------------
/**
 * @brief Tables of the dissipation of ST4 (sections 2 and 3 of INSIN4).
 * @details Translation of sections 2 and 3 of INSIN4 (the allocations and the
 * TABU routines of section 1 stay in the Fortran code): (2.a) the indices and
 * weights for the integration of the saturation over the directions, (2.b)
 * for SSDSBCK > 0 the upper indices of the frequency windows IKTAB for the
 * depths 1 to NDTAB m and the tabulated dissipation DCKI and breaking
 * probability QBI of Filipot and Ardhuin (2012) (otherwise IKTAB = 1 and DCKI
 * = QBI = 0), and (3) for SSDSC(3) < 0 the weights of the cumulative effect
 * CUMULW (otherwise 0).
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param[out] tables Tables to fill.
 * @return DIKCUMUL, the difference in frequency bands of the cumulative
 * effect (0 if SSDSC(3) >= 0).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSIN4 (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
int compute_insin4(const St4TabGrid &grid, const St4InitBins &bins,
                   const St4InitTables &tables) {
  // 2.a Indices and weights for the saturation
  saturation_indices(grid, bins, tables);
  // 2.b Precomputes QBI and DCKI (TEST 500)
  if (grid.ssdsbck > 0) {
    std::ranges::fill(tables.iktab, 0);
    window_indices(grid, bins, tables.iktab);
    breaking_tables(grid, tables.dcki, tables.qbi);
  } else {
    std::ranges::fill(tables.iktab, 1);
    std::ranges::fill(tables.dcki, 0.0F);
    std::ranges::fill(tables.qbi, 0.0F);
  }
  // 3. Weights for the cumulative effect (TEST 441 and 500)
  int dikcumul = 0;
  std::ranges::fill(tables.cumulw, 0.0F);
  if (grid.ssdsc3 < 0.) {
    // integer difference in frequency bands between the "large breakers" and
    // short "wiped-out waves"
    dikcumul = static_cast<int>(std::lround(grid.ssdsbrf1 / (grid.xfr - 1.F)));
    cumulative_weights(grid, bins, dikcumul, tables.cumulw);
  }
  return dikcumul;
}

} // namespace ww4_st4

// Layout of the structures shared with the BIND(C) types of w3src4md.F90
static_assert(std::is_standard_layout_v<St4SdsGrid>);
static_assert(std::is_standard_layout_v<St4SinGrid>);
static_assert(std::is_standard_layout_v<St4TabGrid>);
static_assert(std::is_standard_layout_v<St4TabIncrements>);
static_assert(sizeof(St4TabGrid) == (16 * sizeof(int)) + (24 * sizeof(float)));
static_assert(sizeof(St4TabIncrements) == 5 * sizeof(float));
static_assert(std::is_standard_layout_v<St4MeanParameters>);
static_assert(std::is_standard_layout_v<St4Stress>);
static_assert(sizeof(St4SinGrid) ==
              (11 * sizeof(int)) + ((29 + 7 + 5 + 10) * sizeof(float)));
static_assert(sizeof(St4MeanParameters) == 12 * sizeof(float));
static_assert(sizeof(St4Stress) == 4 * sizeof(float));
static_assert(sizeof(St4SdsGrid) ==
              (13 * sizeof(int)) + ((14 + 21 + 5) * sizeof(float)));

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- w3sds4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_w3sds4.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st4::compute_w3sds4. Bound in w3src4md.F90 as
 * BIND(C, name="w3sds4_cpp").
 * @param A Action density (NSPEC).
 * @param K Wavenumbers (NK).
 * @param CG Group velocities (NK).
 * @param USTAR Friction velocity.
 * @param USDIR Direction of the wind stress.
 * @param DEPTH Water depth.
 * @param DAIR Air density.
 * @param DLWMEAN Mean direction of the long waves.
 * @param GRID Dimensions, settings and constants (ST4_SDS_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param DSIP Frequency bandwidths DSIP(1:NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param SATINDICES Indices of the saturation (NSAT,NTH).
 * @param SATWEIGHTS Weights of the saturation (NSAT,NTH).
 * @param IKTAB Upper indices of the windows (LDIKTAB,NDTAB).
 * @param DCKI Tabulated dissipation (NKHS,NKD).
 * @param QBI Tabulated breaking probability (NKHS,NKD).
 * @param CUMULW Weights of the cumulative effect (LDCUMULW,NSPEC).
 * @param[out] SRHS Source term (NSPEC).
 * @param[out] DDIAG Diagonal term (NSPEC).
 * @param[out] BRLAMBDA Breaking crest length (NSPEC).
 * @param[out] WHITECAP Whitecap parameters (4).
 * @param[out] DIKCUMUL Difference in frequency bands of the cumulative
 * effect.
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int w3sds4_cpp(const float *const A, const float *const K,
               const float *const CG, const float USTAR, const float USDIR,
               const float DEPTH, const float DAIR, const float DLWMEAN,
               const St4SdsGrid *const GRID, const float *const SIG,
               const float *const DDEN, const float *const DSIP,
               const float *const ECOS, const float *const ESIN,
               const int *const SATINDICES, const float *const SATWEIGHTS,
               const int *const IKTAB, const float *const DCKI,
               const float *const QBI, const float *const CUMULW,
               float *const SRHS, float *const DDIAG, float *const BRLAMBDA,
               float *const WHITECAP, int *const DIKCUMUL) noexcept {
  const St4SdsGrid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const std::size_t nsat = static_cast<std::size_t>(grid.nsat) * nth;
  const std::size_t niktab = static_cast<std::size_t>(grid.ldiktab) *
                             static_cast<std::size_t>(grid.ndtab);
  const std::size_t ndcki =
      static_cast<std::size_t>(grid.nkhs) * static_cast<std::size_t>(grid.nkd);
  const std::size_t ncumulw = static_cast<std::size_t>(grid.ldcumulw) * nspec;
  constexpr std::size_t kWhitecapSize = 4;
  const ww4_st4::St4SdsInput input{
      .ustar = USTAR,
      .usdir = USDIR,
      .depth = DEPTH,
      .dair = DAIR,
      .dlwmean = DLWMEAN,
  };
  const ww4_st4::St4Bins bins{
      .sig = std::span<const float>(SIG, nk),
      .dden = std::span<const float>(DDEN, nk),
      .dsip = std::span<const float>(DSIP, nk),
      .ecos = std::span<const float>(ECOS, nspec),
      .esin = std::span<const float>(ESIN, nspec),
  };
  const ww4_st4::St4SdsTables tables{
      .satindices = std::span<const int>(SATINDICES, nsat),
      .satweights = std::span<const float>(SATWEIGHTS, nsat),
      .iktab = std::span<const int>(IKTAB, niktab),
      .dcki = std::span<const float>(DCKI, ndcki),
      .qbi = std::span<const float>(QBI, ndcki),
      .cumulw = std::span<const float>(CUMULW, ncumulw),
  };
  const ww4_st4::St4SdsOutput output{
      .srhs = std::span<float>(SRHS, nspec),
      .ddiag = std::span<float>(DDIAG, nspec),
      .brlambda = std::span<float>(BRLAMBDA, nspec),
      .whitecap = std::span<float>(WHITECAP, kWhitecapSize),
  };
  try {
    *DIKCUMUL = ww4_st4::compute_w3sds4(
        std::span<const float>(A, nspec), std::span<const float>(K, nk),
        std::span<const float>(CG, nk), input, grid, bins, tables, output);
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- calc_ustar_cpp ---------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_calc_ustar.
 * @details Bound in w3src4md.F90 as BIND(C, name="calc_ustar_cpp").
 * @param WINDSPEED Wind speed.
 * @param TAUW Wave-supported stress.
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param TAUT Table TAUT(0:ITAUMAX,0:JUMAX) (null if not allocated).
 * @param NTAUT Size of TAUT (0 if not allocated).
 * @param[out] USTAR Friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CHARN Charnock coefficient.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void calc_ustar_cpp(const float WINDSPEED, const float TAUW,
                    const St4SinGrid *const GRID, const float *const TAUT,
                    const int NTAUT, float *const USTAR, float *const Z0,
                    float *const CHARN) noexcept {
  const ww4_st4::St4Ustar u = ww4_st4::compute_calc_ustar(
      WINDSPEED, TAUW, *GRID,
      std::span<const float>(TAUT, static_cast<std::size_t>(NTAUT)));
  *USTAR = u.ustar;
  *Z0 = u.z0;
  *CHARN = u.charn;
}

// --- w3spr4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_w3spr4.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st4::compute_w3spr4. Bound in w3src4md.F90 as
 * BIND(C, name="w3spr4_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param LLWS Wind sea flags, 0 or 1 (NSPEC).
 * @param U Wind speed.
 * @param UDIR Wind direction.
 * @param TAUWX Wave-supported stress, x component.
 * @param TAUWY Wave-supported stress, y component.
 * @param USTAR Friction velocity (input).
 * @param USDIR Direction of the friction velocity (input).
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param TAUT Table TAUT (null if not allocated).
 * @param NTAUT Size of TAUT (0 if not allocated).
 * @param[in,out] MEAN Results (ST4_MEAN).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void w3spr4_cpp(const float *const A, const float *const CG,
                const float *const WN, const int *const LLWS, const float U,
                const float UDIR, const float TAUWX, const float TAUWY,
                const float USTAR, const float USDIR,
                const St4SinGrid *const GRID, const float *const SIG,
                const float *const DDEN, const float *const ECOS,
                const float *const ESIN, const float *const TAUT,
                const int NTAUT, St4MeanParameters *const MEAN) noexcept {
  const St4SinGrid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st4::St4Wind wind{
      .u = U,
      .udir = UDIR,
      .tauwx = TAUWX,
      .tauwy = TAUWY,
      .ustar = USTAR,
      .usdir = USDIR,
  };
  const ww4_st4::St4SinBins bins{
      .sig = std::span<const float>(SIG, nk),
      .sig2 = {},
      .dden = std::span<const float>(DDEN, nk),
      .dden2 = {},
      .ecos = std::span<const float>(ECOS, nspec),
      .esin = std::span<const float>(ESIN, nspec),
  };
  ww4_st4::compute_w3spr4(
      std::span<const float>(A, nspec), std::span<const float>(CG, nk),
      std::span<const float>(WN, nk), std::span<const int>(LLWS, nspec), wind,
      grid, bins, std::span<const float>(TAUT, static_cast<std::size_t>(NTAUT)),
      *MEAN);
}

// --- w3sin4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_w3sin4.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st4::compute_w3sin4. Bound in w3src4md.F90 as
 * BIND(C, name="w3sin4_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param K Wavenumber of each spectral bin (NSPEC).
 * @param U Wind speed.
 * @param USTAR Friction velocity.
 * @param DRAT Air/water density ratio.
 * @param AS Air-sea temperature difference.
 * @param USDIR Direction of the friction velocity.
 * @param Z0 Roughness length.
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DDEN Integration factors (NK).
 * @param DDEN2 Integration factors of each bin (NSPEC).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param TAUHFT Table TAUHFT (null if not allocated).
 * @param NTAUHFT Size of TAUHFT (0 if not allocated).
 * @param TAUHFT2 Table TAUHFT2 (null if not allocated).
 * @param NTAUHFT2 Size of TAUHFT2 (0 if not allocated).
 * @param FWTABLE Friction factor table FWTABLE(0:SIZEFWTABLE).
 * @param[out] STRESS Wave-supported stresses (ST4_STRESS).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @param[out] LLWS Wind sea flags, 0 or 1 (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
int w3sin4_cpp(const float *const A, const float *const CG,
               const float *const K, const float U, const float USTAR,
               const float DRAT, const float AS, const float USDIR,
               const float Z0, const St4SinGrid *const GRID,
               const float *const SIG, const float *const SIG2,
               const float *const DDEN, const float *const DDEN2,
               const float *const ECOS, const float *const ESIN,
               const float *const TAUHFT, const int NTAUHFT,
               const float *const TAUHFT2, const int NTAUHFT2,
               const float *const FWTABLE, St4Stress *const STRESS,
               float *const S, float *const D, int *const LLWS) noexcept {
  const St4SinGrid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const ww4_st4::St4SinInput input{
      .u = U,
      .ustar = USTAR,
      .drat = DRAT,
      .as = AS,
      .usdir = USDIR,
      .z0 = Z0,
  };
  const ww4_st4::St4SinBins bins{
      .sig = std::span<const float>(SIG, nk),
      .sig2 = std::span<const float>(SIG2, nspec),
      .dden = std::span<const float>(DDEN, nk),
      .dden2 = std::span<const float>(DDEN2, nspec),
      .ecos = std::span<const float>(ECOS, nspec),
      .esin = std::span<const float>(ESIN, nspec),
  };
  const ww4_st4::St4SinTables tables{
      .taut = {},
      .tauhft =
          std::span<const float>(TAUHFT, static_cast<std::size_t>(NTAUHFT)),
      .tauhft2 =
          std::span<const float>(TAUHFT2, static_cast<std::size_t>(NTAUHFT2)),
      .fwtable = std::span<const float>(
          FWTABLE, static_cast<std::size_t>(grid.sizefwtable) + 1),
  };
  try {
    *STRESS = ww4_st4::compute_w3sin4(
        std::span<const float>(A, nspec), std::span<const float>(CG, nk),
        std::span<const float>(K, nspec), input, grid, bins, tables,
        std::span<float>(S, nspec), std::span<float>(D, nspec),
        std::span<int>(LLWS, nspec));
    return 0;
  } catch (...) {
    return 1;
  }
}

// --- tabu_stress_cpp --------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_tabu_stress.
 * @details Bound in w3src4md.F90 as BIND(C, name="tabu_stress_cpp").
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param[out] TAUT Table TAUT(0:ITAUMAX,0:JUMAX).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void tabu_stress_cpp(const St4TabGrid *const GRID, float *const TAUT,
                     St4TabIncrements *const INC) noexcept {
  const St4TabGrid &grid = *GRID;
  const std::size_t n = (static_cast<std::size_t>(grid.itaumax) + 1) *
                        (static_cast<std::size_t>(grid.jumax) + 1);
  ww4_st4::compute_tabu_stress(grid, std::span<float>(TAUT, n), *INC);
}

// --- tabu_tauhf_cpp ---------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_tabu_tauhf.
 * @details Bound in w3src4md.F90 as BIND(C, name="tabu_tauhf_cpp").
 * @param SIGMAX Highest radian frequency of the model.
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param[out] TAUHFT Table TAUHFT(0:IUSTAR,0:IALPHA).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void tabu_tauhf_cpp(const float SIGMAX, const St4TabGrid *const GRID,
                    float *const TAUHFT, St4TabIncrements *const INC) noexcept {
  const St4TabGrid &grid = *GRID;
  const std::size_t n = (static_cast<std::size_t>(grid.iustar) + 1) *
                        (static_cast<std::size_t>(grid.ialpha) + 1);
  ww4_st4::compute_tabu_tauhf(SIGMAX, grid, std::span<float>(TAUHFT, n), *INC);
}

// --- tabu_tauhf2_cpp --------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_tabu_tauhf2.
 * @details Bound in w3src4md.F90 as BIND(C, name="tabu_tauhf2_cpp").
 * @param SIGMAX Highest radian frequency of the model.
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param COMPUTE 1 to compute the tables, 0 to set only the increments.
 * @param[out] TAUHFT Table TAUHFT(0:IUSTAR,0:IALPHA).
 * @param[out] TAUHFT2 Table TAUHFT2(0:IUSTAR,0:IALPHA,0:ILEVTAIL).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void tabu_tauhf2_cpp(const float SIGMAX, const St4TabGrid *const GRID,
                     const int COMPUTE, float *const TAUHFT,
                     float *const TAUHFT2,
                     St4TabIncrements *const INC) noexcept {
  const St4TabGrid &grid = *GRID;
  const std::size_t n = (static_cast<std::size_t>(grid.iustar) + 1) *
                        (static_cast<std::size_t>(grid.ialpha) + 1);
  const std::size_t n2 = n * (static_cast<std::size_t>(grid.ilevtail) + 1);
  ww4_st4::compute_tabu_tauhf2(SIGMAX, grid, COMPUTE != 0,
                               std::span<float>(TAUHFT, n),
                               std::span<float>(TAUHFT2, n2), *INC);
}

// --- insin4_cpp -------------------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::compute_insin4.
 * @details Wraps the raw Fortran arrays in non-owning spans and forwards to
 * ww4_st4::compute_insin4. Bound in w3src4md.F90 as
 * BIND(C, name="insin4_cpp").
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param TH Directions TH(1:NTH).
 * @param DSIP Frequency bandwidths DSIP(1:NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param[out] SATINDICES Indices of the saturation (NSAT,NTH).
 * @param[out] SATWEIGHTS Weights of the saturation (NSAT,NTH).
 * @param[out] IKTAB Upper indices of the windows (LDIKTAB,NDTAB).
 * @param[out] DCKI Tabulated dissipation (NKHS,NKD).
 * @param[out] QBI Tabulated breaking probability (NKHS,NKD).
 * @param[out] CUMULW Weights of the cumulative effect (LDCUMULW,NSPEC).
 * @param[out] DIKCUMUL Difference in frequency bands of the cumulative
 * effect.
 * @return 0 on success, 1 if the work arrays could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
int insin4_cpp(const St4TabGrid *const GRID, const float *const SIG,
               const float *const TH, const float *const DSIP,
               const float *const ECOS, int *const SATINDICES,
               float *const SATWEIGHTS, int *const IKTAB, float *const DCKI,
               float *const QBI, float *const CUMULW,
               int *const DIKCUMUL) noexcept {
  const St4TabGrid &grid = *GRID;
  const auto nk = static_cast<std::size_t>(grid.nk);
  const auto nth = static_cast<std::size_t>(grid.nth);
  const auto nspec = static_cast<std::size_t>(grid.nspec);
  const std::size_t nsat = static_cast<std::size_t>(grid.nsat) * nth;
  const std::size_t niktab = static_cast<std::size_t>(grid.ldiktab) *
                             static_cast<std::size_t>(grid.ndtab);
  const std::size_t ndcki =
      static_cast<std::size_t>(grid.nkhs) * static_cast<std::size_t>(grid.nkd);
  const std::size_t ncumulw = static_cast<std::size_t>(grid.ldcumulw) * nspec;
  const ww4_st4::St4InitBins bins{
      .sig = std::span<const float>(SIG, nk),
      .th = std::span<const float>(TH, nth),
      .dsip = std::span<const float>(DSIP, nk),
      .ecos = std::span<const float>(ECOS, nspec),
  };
  const ww4_st4::St4InitTables tables{
      .satindices = std::span<int>(SATINDICES, nsat),
      .satweights = std::span<float>(SATWEIGHTS, nsat),
      .iktab = std::span<int>(IKTAB, niktab),
      .dcki = std::span<float>(DCKI, ndcki),
      .qbi = std::span<float>(QBI, ndcki),
      .cumulw = std::span<float>(CUMULW, ncumulw),
  };
  try {
    *DIKCUMUL = ww4_st4::compute_insin4(grid, bins, tables);
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
