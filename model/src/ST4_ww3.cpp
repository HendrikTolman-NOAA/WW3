/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_ww3.cpp
 * @brief Implementation of the single-point Ardhuin et al. (ST4) source term
 * routines for WAVEWATCH IV (WW4).
 * @details Translation of W3SDS4 of w3src4md.F90 (declarations in
 * ST4_ww3.h), the first stage of the conversion of ST4. The possible bugs
 * that are kept are also marked with a "Possible bug" comment at the
 * corresponding lines below and in w3src4md.F90.
 *
 * Method: the dissipation of ST4 consists of a spontaneous breaking term, a
 * cumulative breaking term and a wave-turbulence interaction term. The
 * spontaneous breaking is selected with SSDSC(1) (SDSBCHOICE):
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
 * Input and output spectrum: the routine takes the wave action density
 * spectrum N(k,theta), as used internally by WW3, in Fortran order A(ith, ik)
 * (1-D index ith + nth * ik, both 0-based). The source term, the diagonal
 * term and Lambda are returned on the same grid, the source term in action
 * density form.
 *
 * Changes from the Fortran code:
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
 * (W3SDS4) by F. Ardhuin, F. Leckler and L. Romero.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

// Local
#include "ST4_ww3.h"

// System
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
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

} // namespace ww4_st4

// Layout of the structure shared with the BIND(C) type of w3src4md.F90
static_assert(std::is_standard_layout_v<St4SdsGrid>);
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

} // extern "C"
