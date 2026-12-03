/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_grid.cpp
 * @brief Implementation of the interaction grid computation of the Xnl
 * library for the WRT (exact) nonlinear four-wave interactions.
 * @details Pure C++20 translation of the computation of the interaction grid of
 * the Xnl library by G. Ph. van Vledder (the loops of Q_MAKEGRID, and
 * Q_CMPLOCUS, Q_LOCPOS, Q_POLAR2, Q_LOC_W1W3, Q_MODIFY, Q_SYMMETRY, Q_WEIGHT,
 * Z_ROOT2, Z_INTP1, Z_POLYAREA and Y_GAULEG), called from Xnl::make_grid
 * (xnl4v5_control.cpp, former Q_MAKEGRID), with the declarations in
 * xnl4v5_grid.h. Third stage of the translation of the Xnl library, which is
 * kept as a separate library (namespace xnl4v5, CMake target xnl4v5_lib). The
 * method, the changes from the Fortran code, and the parts of the WW3 code that
 * are kept for review are described below. The possible bugs that are kept are
 * also marked with a "Possible bug" comment at the corresponding lines of code
 * below.
 *
 * This is the third stage of the translation of the Xnl library. For each
 * reference combination of the wavenumbers k1 and k3 (k1 at the first
 * wavenumbers and the reference direction, k3 at all wavenumbers above k1
 * and all directions of the grid sector), the locus of the wavenumbers k2
 * (and k4 = k1 + k2 - k3) that satisfy the resonance conditions is computed
 * (Q_CMPLOCUS with Q_LOCPOS, Q_POLAR2 and Q_LOC_W1W3), redistributed along
 * the locus (Q_MODIFY with Z_INTP1 or Y_GAULEG, and lumping), and the
 * symmetry factor (Q_SYMMETRY), the interpolation weights of k2 and k4 on
 * the spectral grid (Q_WEIGHT), and the combined factor Z of the coupling
 * coefficient, step along the locus, symmetry factor, Jacobian and tail
 * factor are computed and stored in the QUAD arrays (Q_MAKEGRID). The
 * physics functions of xnl4v5_physics.h are used for the dispersion
 * relation, the locus functions, the Jacobian and the coupling coefficient,
 * and the root finder Z_ROOT2 and the polygon area Z_POLYAREA are
 * translated here. All options of the Fortran code are translated (IQ_LOCUS
 * 0 to 3, IQ_MOD, IQ_LUMP, IQ_GAULEG, IQ_COMPACT, IQ_SYM, IQ_GEOM, IQ_DISP
 * and IQ_CPLE). The setup of the grid (Q_INIT), the selection, reading and
 * writing of the grid files (Q_CTRGRID, Q_MAKEGRID), logging and error
 * reporting were translated later (xnl4v5_init.h, xnl4v5_io.h,
 * xnl4v5_control.cpp, xnl4v5_report.h). The Fortran versions of the translated
 * routines, including Z_ROOT2, Z_INTP1, Z_POLYAREA and Y_GAULEG of
 * serv_xnl4v5.f90, are removed from the WW3 code. Their possible bugs are
 * documented here and at the corresponding lines below.
 *
 * Changes from the Fortran code:
 * - Before the computation, all QUAD arrays are set to zero (QUAD_NLOC to
 *   -1, as in Q_MAKEGRID), so that the entries that are not computed are
 *   zero instead of undefined, and the BQF files are reproducible.
 * - If a locus has more points than the QUAD arrays hold (KLOCUS), the
 *   Fortran code writes beyond its arrays (and stops with a segmentation
 *   fault in the tests). The C++ code returns an error instead
 *   (kLocusTooLong). This occurs for IQ_GAULEG > NLOCUS0 or IQ_LUMP >
 *   NLOCUS0, and would occur for IQ_MOD = 0 with IQ_LOCUS = 2 or an odd
 *   NLOCUS0 (IQ_MOD = 0 is presently always rejected by Q_CHKCONFIG, which
 *   tests KLOCUS before it is set).
 * - Diagnostic output inside the loops (test output with IQ_TEST, screen
 *   output with IQ_SCREEN, trace output with IQ_TRACE, the output of Z_ROOT2
 *   and the messages of Z_INTP1 to the screen) is not reproduced. Errors are
 *   returned and reported by the Fortran code as before. The interpolation
 *   messages, written to the error file by Q_MODIFY, are reproduced for the
 *   locus that caused the error only (as additional lines of the message in
 *   the status report, xnl4v5_report.h).
 * - The work arrays of the loci are kept in C++ across all loci, as the
 *   module arrays in the Fortran code, but start with zero values.
 *
 * Kept as in the WW3 code (please review, see the code below for details):
 * - Q_LOC_W1W3 computes the angle of the symmetry axis with 180 (degrees)
 *   from directions in radians.
 * - Q_CMPLOCUS uses a straight locus for |q| < 0.001 (EPS_Q), while
 *   Q_MODIFY treats the locus as straight only for |q| < 1e-5.
 * - Q_MODIFY does not check the interpolation errors for |q| < 1e-5.
 * - With lumping, the entries of the Jacobian and coupling coefficient that
 *   are not set keep the values of earlier loci.
 * - With IQ_LOCUS = 0 (accepted by Q_CHKCONFIG), Q_POLAR2 does not compute
 *   the wavenumbers along the symmetry axis, and the polar arrays of the
 *   previous locus are used (for the first locus, the zero initial values
 *   in C++, undefined values in Fortran). In the tests, the computation of
 *   the grid then fails in both codes.
 * - In one of its calls of Z_ROOT2 (kb for finite depth and q > 0),
 *   Q_LOCPOS passes the test file unit LUQ_TST instead of LUTEST, so that
 *   the iterations would be written to the test file. This output is not
 *   reproduced. The branch is not reached from Q_MAKEGRID, where k3 >= k1
 *   and therefore q <= 0.
 * - When the root of Z_ROOT2 is not bracketed, the Fortran result is
 *   undefined. The C++ code returns zero.
 * - Z_INTP1 assumes increasing x-values in its interpolation, although it
 *   accepts decreasing data, and its error codes are ambiguous (2 for two
 *   conditions) and partly documented wrongly. Q_MODIFY only passes
 *   increasing data and tests for a non-zero error.
 * - Z_POLYAREA has no IMPLICIT NONE and sets undeclared variables (CRF, XZ,
 *   YZ) for fewer than 2 points; the center of gravity is computed but not
 *   returned.
 * - In the adaptive stepping of Q_POLAR2 (IQ_LOCUS = 2), the new step DKE
 *   is undefined in the Fortran code if the first estimate of the step
 *   along the locus has zero length. The C++ code keeps the step. With
 *   gfortran -O3, the Fortran code uses a value left on the stack, so that
 *   these loci differ between the codes. In the tests, this occurred only
 *   for very narrow loci (k3/k1 near 27) without non-zero contributions
 *   (QUAD_NLOC = 0), so that only unused slots of the BQF files differ. With
 *   DKE set to the step in the Fortran code, the BQF files are identical.
 *
 * Input and output: the spectral grid (wavenumbers Q_K and directions Q_AD
 * of the Xnl library) and the settings are input. The output are the QUAD
 * arrays of the Xnl library in Fortran (column-major) order, with
 * dimensions (mk, ma, nl) (QUAD_NLOC: (mk, ma)), as described in
 * xnl4v5_kernel.h, where they are used.
 *
 * Indices: the work arrays of the loci are 1-based (OneBasedArray), and the
 * loop counters have the values of the Fortran code, to keep the
 * translation easy to compare with mod_xnl4v5.f90. The input grid and the
 * QUAD arrays are accessed through 0-based spans with explicit conversion
 * of the Fortran indices.
 *
 * Floating point: all computations are in single precision, as in the
 * Fortran code, except for Y_GAULEG, which uses double precision as in the
 * Fortran code. Integer powers x**2 are evaluated as x * x, as gfortran does.
 * The order of all operations follows the Fortran expressions (left to
 * right for operators of equal precedence).
 *
 * References:
 * - van Vledder, G. Ph., 2006: The WRT method for the computation of
 *   non-linear four-wave interactions in discrete spectral wave models.
 *   Coastal Eng., 53, 223-242.
 * - Press, W. H., S. A. Teukolsky, W. T. Vetterling and B. P. Flannery,
 *   1992: Numerical Recipes in Fortran, 2nd ed. Cambridge University Press
 *   (Ridders' method, ZRIDDR; Gauss-Legendre weights, GAULEG).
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
 * Vledder: mod_xnl4v5.f90 (Q_MAKEGRID, Q_CMPLOCUS, Q_LOCPOS, Q_POLAR2,
 * Q_LOC_W1W3, Q_MODIFY, Q_SYMMETRY, Q_WEIGHT) and serv_xnl4v5.f90 (Z_ROOT2,
 * Z_INTP1, Z_POLYAREA, Y_GAULEG), as included in WAVEWATCH III (WW3) for the
 * NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5_grid.h"
#include "xnl4v5_physics.h"

// System
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace xnl4v5 {

namespace {

// --- Constants --------------------------------------------------------------
/// Maximum number of iterations of Z_ROOT2 (MAXIT).
constexpr int kRootMaxIterations = 20;

/// Start value of the root in Z_ROOT2 (UNUSED).
constexpr float kRootUnused = -1.11e30F;

/// Maximum number of steps to bracket a root in Q_LOCPOS (MAXITER).
constexpr int kBracketMaxIterations = 20;

/// Factor of the machine accuracy for the root accuracy in Q_LOCPOS.
constexpr float kRootAccuracyFactor = 10.0F;

/// First step perpendicular to the symmetry axis in Q_LOCPOS (BETA2).
constexpr float kFirstWidthStep = 0.5F;

/// Coefficients of the approximation of the ellipse circumference (Q_LOCPOS).
constexpr float kEllipseA1 = 0.4630151F;
constexpr float kEllipseA2 = 0.1077812F; ///< See kEllipseA1.
constexpr float kEllipseB1 = 0.2452727F; ///< See kEllipseA1.
constexpr float kEllipseB2 = 0.0412496F; ///< See kEllipseA1.

/// Small value in the tests of Z_INTP1 (EPS).
constexpr float kInterpolationEps = 1.0e-20F;

/// Accuracy of the roots of the Legendre polynomials in Y_GAULEG (EPS).
constexpr double kGaulegEps = 3.0e-14;

/// Value of pi in Y_GAULEG.
// NOLINTNEXTLINE(modernize-use-std-numbers): value of the Fortran code
constexpr double kGaulegPi = 3.141592654;

/// Threshold for a straight locus in Q_MODIFY (Q_EPS, and 1.e-5).
constexpr float kModifyStraightLimit = 1.0e-5F;

/// Rounding offset of the lumped bin index of a closed locus (Q_MODIFY).
constexpr float kLumpRounding = 1.49999F;

/// Limit of the area ratio of the locus in Q_CMPLOCUS.
constexpr float kAreaRatioLimit = 1.5F;

/// Wavenumber ratio k3/k1 below which the area ratio is checked.
constexpr float kAreaCheckRatio = 100.0F;

/// Half circle in degrees, used in Q_LOC_W1W3 (applied to radians).
constexpr float kHalfCircleDeg = 180.0F;

/// Length of the straight locus in Q_LOC_W1W3.
constexpr float kStraightLocusLength = 3.0F;

/// Number of passes to estimate the adaptive step in Q_POLAR2 (NPASS).
constexpr int kPolarPasses = 3;

/// Relative step below which the adaptive stepping of Q_POLAR2 ends.
constexpr float kPolarEndFraction = 0.0005F;

/// Threshold for zero values on a locus in Q_MAKEGRID.
constexpr float kCompactThreshold = 1.0e-15F;

/// Number of calls of Z_INTP1 in Q_MODIFY.
constexpr std::size_t kNumInterpolations = 7;

/// Slots of the calls of Z_INTP1 in XnlGridStatus::intp.
enum class InterpolationSlot : std::uint8_t {
  kX2 = 0,
  kY2 = 1,
  kX4 = 2,
  kY4 = 3,
  kDistance = 4,
  kJacobian = 5,
  kCoupling = 6,
};

// --- to_index ---------------------------------------------------------------
/**
 * @brief Converts a non-negative Fortran index or size to std::size_t.
 * @param value The index or size.
 * @return The same value as std::size_t.
 */
constexpr std::size_t to_index(const int value) noexcept {
  return static_cast<std::size_t>(value);
}

// --- OneBasedArray ----------------------------------------------------------
/**
 * @brief Array with 1-based indexing, as the Fortran work arrays.
 * @details Element 0 is not used. Follows the Rule of Zero.
 */
template <typename T> class OneBasedArray {
public:
  /**
   * @brief Allocates the array with zero values.
   * @param size Largest index.
   */
  explicit OneBasedArray(const int size) : values_(to_index(size) + 1U) {}

  /**
   * @brief Element access.
   * @param index 1-based index.
   * @return The element.
   */
  [[nodiscard]] T &operator()(const int index) noexcept {
    return values_[to_index(index)];
  }

  /**
   * @brief Element access.
   * @param index 1-based index.
   * @return The element.
   */
  [[nodiscard]] const T &operator()(const int index) const noexcept {
    return values_[to_index(index)];
  }

  /**
   * @brief View of the elements 1 to count.
   * @param count Number of elements.
   * @return The view.
   */
  [[nodiscard]] std::span<T> first(const int count) noexcept {
    return std::span<T>(values_).subspan(1U, to_index(count));
  }

  /**
   * @brief View of the elements 1 to count.
   * @param count Number of elements.
   * @return The view.
   */
  [[nodiscard]] std::span<const T> first(const int count) const noexcept {
    return std::span<const T>(values_).subspan(1U, to_index(count));
  }

  /**
   * @brief Sets the elements 1 to count (Fortran array assignment).
   * @param count Number of elements.
   * @param value The value.
   */
  void fill(const int count, const T value) noexcept {
    std::ranges::fill(first(count), value);
  }

private:
  std::vector<T> values_; ///< Values, element 0 not used.
};

using WorkArray = OneBasedArray<float>;

// --- LocusPoints ------------------------------------------------------------
/**
 * @brief Points on a locus and the coefficients at the points.
 * @details Used for the locus as computed (X2_LOC ... SYM_LOC) and as
 * modified (X2_MOD ... SYM_MOD).
 */
struct LocusPoints {
  WorkArray k2x;      ///< x-component of k2 (X2_LOC, X2_MOD).
  WorkArray k2y;      ///< y-component of k2 (Y2_LOC, Y2_MOD).
  WorkArray k4x;      ///< x-component of k4 (X4_LOC, X4_MOD).
  WorkArray k4y;      ///< y-component of k4 (Y4_LOC, Y4_MOD).
  WorkArray distance; ///< Distance along the locus (S_LOC, S_MOD).
  WorkArray step;     ///< Step along the locus (DS_LOC, DS_MOD).
  WorkArray jacobian; ///< Jacobian term (JAC_LOC, JAC_MOD).
  WorkArray coupling; ///< Coupling coefficient (CPLE_LOC, CPLE_MOD).
  WorkArray symmetry; ///< Symmetry factor (SYM_LOC, SYM_MOD).

  /**
   * @brief Allocates the arrays with zero values.
   * @param size Largest index.
   */
  explicit LocusPoints(const int size)
      : k2x(size), k2y(size), k4x(size), k4y(size), distance(size), step(size),
        jacobian(size), coupling(size), symmetry(size) {}
};

// --- PolarPoints ------------------------------------------------------------
/**
 * @brief Polar coordinates of the locus (K_POL, C_POL, A_POL).
 */
struct PolarPoints {
  WorkArray wavenumber; ///< Wavenumber along the symmetry axis (K_POL).
  WorkArray cosine;     ///< Cosine of the polar angle (C_POL).
  WorkArray angle;      ///< Polar angle (A_POL).

  /**
   * @brief Allocates the arrays with zero values.
   * @param size Largest index.
   */
  explicit PolarPoints(const int size)
      : wavenumber(size), cosine(size), angle(size) {}
};

// --- LocusWeights -----------------------------------------------------------
/**
 * @brief Positions of k2 and k4 in the spectral grid.
 */
struct LocusWeights {
  WorkArray k2_magnitude; ///< |k2| (K2M_MOD).
  WorkArray k2_angle;     ///< Direction of k2 in degrees (K2A_MOD).
  WorkArray k4_magnitude; ///< |k4| (K4M_MOD).
  WorkArray k4_angle;     ///< Direction of k4 in degrees (K4A_MOD).
  WorkArray k2_kpos;      ///< Real wavenumber index of k2 (WK_K2).
  WorkArray k2_apos;      ///< Real direction index of k2 (WA_K2).
  WorkArray k2_tail;      ///< Tail factor of k2 (WT_K2).
  WorkArray k4_kpos;      ///< Real wavenumber index of k4 (WK_K4).
  WorkArray k4_apos;      ///< Real direction index of k4 (WA_K4).
  WorkArray k4_tail;      ///< Tail factor of k4 (WT_K4).

  /**
   * @brief Allocates the arrays with zero values.
   * @param size Largest index.
   */
  explicit LocusWeights(const int size)
      : k2_magnitude(size), k2_angle(size), k4_magnitude(size), k4_angle(size),
        k2_kpos(size), k2_apos(size), k2_tail(size), k4_kpos(size),
        k4_apos(size), k4_tail(size) {}
};

// --- work_size --------------------------------------------------------------
/**
 * @brief Size of the work arrays.
 * @details MLOCUS in the Fortran code. The C++ arrays also hold the
 * largest number of points that the settings allow (closed locus with
 * NLOCUS0 + 2 points, IQ_GAULEG and IQ_LUMP points), so that settings for
 * which the Fortran code writes beyond its arrays do not do so in C++
 * (these settings return kLocusTooLong).
 * @param settings The settings.
 * @return The size.
 */
int work_size(const XnlGridSettings &settings) noexcept {
  return std::max({
      settings.mlocus,
      settings.nlocus0 + 2,
      settings.iq_gauleg,
      settings.iq_lump,
  });
}

// --- GridContext ------------------------------------------------------------
/**
 * @brief Grid, settings and work arrays shared by the grid routines.
 * @details Holds the module variables of the Fortran code that are set for
 * each (k1, k3) combination. The work arrays keep their values across loci,
 * as the module arrays in the Fortran code.
 */
struct GridContext {
  XnlGridSettings settings;          ///< Settings (copy).
  std::span<const float> wavenumber; ///< Q_K (0-based view).
  LocusParameters locus{};           ///< Q, PX, PY, PMAG, KMIDX, KMIDY, ...
  float k1x = 0.0F;                  ///< x-component of k1 (K1X).
  float k1y = 0.0F;                  ///< y-component of k1 (K1Y).
  float k3x = 0.0F;                  ///< x-component of k3 (K3X).
  float k3y = 0.0F;                  ///< y-component of k3 (K3Y).
  float p_angle = 0.0F;              ///< Direction of p = k1 - k3 (PANG).
  int raw_count = 0;                 ///< Points on the locus (NLOCUS1).
  int count = 0;                     ///< Points on the modified locus (NLOCUS).
  LocusPoints raw;                   ///< Locus as computed (*_LOC).
  LocusPoints modified;              ///< Modified locus (*_MOD).
  PolarPoints polar;                 ///< Polar coordinates (*_POL).
  LocusWeights weights;              ///< Positions in the grid (W*_K2/4).
  std::array<int, kNumInterpolations> interpolation{}; ///< Z_INTP1 errors.

  /**
   * @brief Sets up the context.
   * @param grid_settings The settings.
   * @param grid_wavenumber The wavenumbers Q_K.
   */
  GridContext(const XnlGridSettings &grid_settings,
              const std::span<const float> grid_wavenumber)
      : settings(grid_settings), wavenumber(grid_wavenumber),
        raw(work_size(grid_settings)), modified(work_size(grid_settings)),
        polar(work_size(grid_settings)), weights(work_size(grid_settings)) {
    locus.depth = settings.q_depth;
    locus.gravity = settings.q_grav;
    locus.sqrt_gravity = settings.sqrtg;
    locus.dispersion = settings.iq_disp;
  }

  /**
   * @brief Wavenumber of the grid, Q_K(index).
   * @param index 1-based wavenumber index.
   * @return The wavenumber.
   */
  [[nodiscard]] float q_k(const int index) const noexcept {
    return wavenumber[to_index(index - 1)];
  }
};

// --- fortran_minval ---------------------------------------------------------
/**
 * @brief Minimum of an array as Fortran MINVAL in gfortran.
 * @details Starts from +infinity, takes the first value that is not NaN, and
 * then the minimum of the remaining values. Returns NaN if all values are
 * NaN, and +infinity for an empty array.
 * @param values The array.
 * @return The minimum value.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
float fortran_minval(const std::span<const float> values) noexcept {
  float result = std::numeric_limits<float>::infinity();
  std::size_t i = 0;
  for (; i < values.size(); ++i) {
    if (values[i] <= result) {
      result = values[i];
      break;
    }
  }
  if (i == values.size()) {
    return values.empty() ? result : std::numeric_limits<float>::quiet_NaN();
  }
  for (++i; i < values.size(); ++i) {
    // std::min(a, b) returns b only if b < a, as the test b < a
    result = std::min(result, values[i]);
  }
  return result;
}

// --- fortran_maxval ---------------------------------------------------------
/**
 * @brief Maximum of an array as Fortran MAXVAL in gfortran.
 * @details Starts from -infinity, takes the first value that is not NaN, and
 * then the maximum of the remaining values. Returns NaN if all values are
 * NaN, and -infinity for an empty array.
 * @param values The array.
 * @return The maximum value.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float fortran_maxval(const std::span<const float> values) noexcept {
  float result = -std::numeric_limits<float>::infinity();
  std::size_t i = 0;
  for (; i < values.size(); ++i) {
    if (values[i] >= result) {
      result = values[i];
      break;
    }
  }
  if (i == values.size()) {
    return values.empty() ? result : std::numeric_limits<float>::quiet_NaN();
  }
  for (++i; i < values.size(); ++i) {
    // std::max(a, b) returns b only if a < b, as the test b > a
    result = std::max(result, values[i]);
  }
  return result;
}

// --- fortran_floor ----------------------------------------------------------
/**
 * @brief Fortran FLOOR of a real to a default integer.
 * @param value The value.
 * @return The largest integer not above the value.
 */
int fortran_floor(const float value) noexcept {
  return static_cast<int>(std::floor(value));
}

// --- ScalarFunction ---------------------------------------------------------
/**
 * @brief Real function of one real argument, as FUNC in Z_ROOT2.
 */
template <typename Function>
concept ScalarFunction =
    std::regular_invocable<const Function &, float> &&
    std::same_as<std::invoke_result_t<const Function &, float>, float>;

// --- RootResult -------------------------------------------------------------
/**
 * @brief Result of Z_ROOT2.
 */
struct RootResult {
  float root = 0.0F; ///< The root (Z_ROOT2).
  int error = 0;     ///< Error indicator (IERR), 0 to 3.
};

// --- RootBracket ------------------------------------------------------------
/**
 * @brief Interval around the root in Z_ROOT2 (XL, XH, FL, FH).
 */
struct RootBracket {
  float xl; ///< Lower boundary of the interval (XL).
  float xh; ///< Upper boundary of the interval (XH).
  float fl; ///< Function value at xl (FL).
  float fh; ///< Function value at xh (FH).
};

// --- RidderStep -------------------------------------------------------------
/**
 * @brief Result of one iteration of Ridders' method.
 */
enum class RidderStep : std::uint8_t {
  kContinue = 0,  ///< Next iteration needed.
  kConverged = 1, ///< Root found (SUCCESS).
  kDeadEnd = 2,   ///< Dead end (IERR = 1, SUCCESS).
};

// --- ridders_step -----------------------------------------------------------
/**
 * @brief One iteration of Ridders' method (loop body of Z_ROOT2).
 * @tparam Function Type of the function.
 * @param function The function f(x).
 * @param accuracy Requested accuracy of the root (XACC).
 * @param[in,out] bracket Interval around the root.
 * @param[in,out] root Latest estimate of the root (ZRIDDR).
 * @return kContinue, kConverged or kDeadEnd.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Z_ROOT2 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
template <ScalarFunction Function>
RidderStep ridders_step(const Function &function, const float accuracy,
                        RootBracket &bracket, float &root) noexcept {
  const float xm = 0.5F * (bracket.xl + bracket.xh);
  const float fm = function(xm);
  const float s = std::sqrt((fm * fm) - (bracket.fl * bracket.fh));
  if (s == 0.0F) {
    return RidderStep::kConverged;
  }
  const float xnew =
      xm + ((xm - bracket.xl) *
            (std::copysign(1.0F, bracket.fl - bracket.fh) * fm / s));
  if (std::abs(xnew - root) <= accuracy) {
    return RidderStep::kConverged;
  }
  root = xnew;
  const float fnew = function(root);
  if (fnew == 0.0F) {
    return RidderStep::kConverged;
  }
  if (std::copysign(fm, fnew) != fm) {
    bracket.xl = xm;
    bracket.fl = fm;
    bracket.xh = root;
    bracket.fh = fnew;
  } else if (std::copysign(bracket.fl, fnew) != bracket.fl) {
    bracket.xh = root;
    bracket.fh = fnew;
  } else if (std::copysign(bracket.fh, fnew) != bracket.fh) {
    bracket.xl = root;
    bracket.fl = fnew;
  } else {
    return RidderStep::kDeadEnd;
  }
  if (std::abs(bracket.xh - bracket.xl) <= accuracy) {
    return RidderStep::kConverged;
  }
  return RidderStep::kContinue;
}

// --- z_root2 ----------------------------------------------------------------
/**
 * @brief Root of a function by Ridders' method (Z_ROOT2).
 * @details Translation of Z_ROOT2 of serv_xnl4v5.f90, adapted from ZRIDDR of
 * Numerical Recipes, with at most 20 iterations. The error indicator is 0
 * without errors, 1 for a dead end, 2 if the maximum number of iterations
 * is exceeded, and 3 if the root is not bracketed. The callers in the Xnl
 * library do not use the error indicator. The test output of Z_ROOT2 is not
 * reproduced.
 *
 * Kept as in the WW3 code (please review): when the root is not bracketed
 * (error 3), the Fortran function returns without setting its result, which
 * is then undefined. The C++ function returns zero.
 * @tparam Function Type of the function.
 * @param function The function f(x).
 * @param x1 x-value at one side of the root.
 * @param x2 x-value at the other side of the root.
 * @param accuracy Requested accuracy of the root (XACC).
 * @return The root and the error indicator.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Z_ROOT2 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
template <ScalarFunction Function>
RootResult z_root2(const Function &function, const float x1, const float x2,
                   const float accuracy) noexcept {
  float xx1 = x1;
  float xx2 = x2;
  if (xx1 > xx2) {
    std::swap(xx1, xx2);
  }
  const float fl = function(xx1);
  const float fh = function(xx2);

  RootResult result;
  if ((fl > 0.0F && fh < 0.0F) || (fl < 0.0F && fh > 0.0F)) {
    RootBracket bracket{.xl = xx1, .xh = xx2, .fl = fl, .fh = fh};
    result.root = kRootUnused;
    RidderStep step = RidderStep::kContinue;
    for (int iter = 1; iter <= kRootMaxIterations; ++iter) {
      step = ridders_step(function, accuracy, bracket, result.root);
      if (step != RidderStep::kContinue) {
        break;
      }
    }
    if (step == RidderStep::kDeadEnd) {
      result.error = 1;
    } else if (step == RidderStep::kContinue) {
      result.error = 2;
    }
  } else if (fl == 0.0F) {
    result.root = xx1;
  } else if (fh == 0.0F) {
    result.root = xx2;
  } else {
    // Possible bug: the Fortran result is undefined here, C++ returns zero
    result.error = 3;
    result.root = 0.0F;
  }
  return result;
}

// --- intp1_monotonic --------------------------------------------------------
/**
 * @brief Check of the monotonicity of the data of Z_INTP1.
 * @param x1 x-values of the input data.
 * @param x2 x-values of the output data.
 * @return 0 if monotonic, 1 or 2 if x1 is not monotonic increasing or
 * decreasing, 10 or 20 if x2 is not monotonic increasing or decreasing.
 * @pre x1 has at least 2 values.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Z_INTP1 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int intp1_monotonic(const std::span<const float> x1,
                    const std::span<const float> x2) noexcept {
  const bool increasing = x1.front() < x1.back();
  const auto wrong_order = [increasing](const float a, const float b) {
    return increasing ? (a > b) : (a < b);
  };
  for (std::size_t i = 0; i + 1U < x1.size(); ++i) {
    if (wrong_order(x1[i], x1[i + 1U])) {
      return increasing ? 1 : 2;
    }
  }
  for (std::size_t i = 0; i + 1U < x2.size(); ++i) {
    if (wrong_order(x2[i], x2[i + 1U])) {
      return increasing ? 10 : 20;
    }
  }
  return 0;
}

// --- z_intp1 ----------------------------------------------------------------
/**
 * @brief Linear interpolation of a function (Z_INTP1).
 * @details Translation of Z_INTP1 of serv_xnl4v5.f90. Points outside the
 * range of the input data get the nearest input value. The messages
 * written to the screen for non-monotonic data are not reproduced.
 *
 * Kept as in the WW3 code (please review):
 * - The interpolation assumes increasing x-values. For decreasing x1 (which
 *   passes the checks), the Fortran code returns y1(1) for x2 inside the
 *   range of x1 instead of the interpolated values, and extrapolates before
 *   it takes y1(n1) above the range. Q_MODIFY always passes increasing
 *   coordinates along the locus, so this does not occur in the Xnl library.
 * - Error 2 is used both for x1 not monotonically decreasing and for no
 *   variation in x1. The Fortran documentation also describes error 20 as
 *   "x1-data not monotonic decreasing" (the code uses it for x2), and lists
 *   errors 11 and 22, which the code cannot return. The callers only test
 *   for a non-zero error.
 * @param x1 x-values of the input data (size n1).
 * @param y1 y-values of the input data (size n1).
 * @param x2 x-values of the output data (size n2).
 * @param[out] y2 y-values of the output data (size n2).
 * @return Error indicator (IERR): 0 no error, 1 or 2 x1 not monotonic, 10 or
 * 20 x2 not monotonic, 2 no variation in x1, 3 no variation in x2.
 * @pre y1.size() == x1.size(), y2.size() == x2.size(), x1 not empty.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Z_INTP1 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int z_intp1(const std::span<const float> x1, const std::span<const float> y1,
            const std::span<const float> x2,
            const std::span<float> y2) noexcept {
  const std::size_t n1 = x1.size();
  const std::size_t n2 = x2.size();
  if (n1 == 1U) {
    std::ranges::fill(y2, y1[0]);
    return 0;
  }
  // Possible bug: error 2 also means x1 not monotonically decreasing

  const float xmin1 = fortran_minval(x1);
  const float xmax1 = fortran_maxval(x1);
  const float xmin2 = fortran_minval(x2);
  const float xmax2 = fortran_maxval(x2);

  if (std::abs(xmin1 - xmax1) < kInterpolationEps ||
      std::abs(x1[0] - x1[n1 - 1U]) < kInterpolationEps) {
    return 2;
  }
  if ((std::abs(xmin2 - xmax2) < kInterpolationEps ||
       std::abs(x2[0] - x2[n2 - 1U]) < kInterpolationEps) &&
      n2 > 1U) {
    return 3;
  }

  const int monotonic = intp1_monotonic(x1, x2);
  if (monotonic != 0) {
    return monotonic;
  }

  // Possible bug: the search assumes increasing x1, wrong for decreasing x1
  // i1 is the 1-based index of the Fortran code
  std::size_t i1 = 1;
  float s1 = x1[0];
  for (std::size_t i2 = 0; i2 < n2; ++i2) {
    const float s2 = x2[i2];
    while (s1 <= s2 && i1 < n1) {
      ++i1;
      s1 = x1[i1 - 1U];
    }
    if (i1 == 1U) {
      y2[i2] = y1[0];
    } else {
      const float ds = s2 - x1[i1 - 2U];
      const float fac = ds / (x1[i1 - 1U] - x1[i1 - 2U]);
      y2[i2] = y1[i1 - 2U] + (fac * (y1[i1 - 1U] - y1[i1 - 2U]));
    }
    if (i2 + 1U == n2 && s2 > s1) {
      y2[n2 - 1U] = y1[n1 - 1U];
    }
  }
  return 0;
}

// --- z_polyarea -------------------------------------------------------------
/**
 * @brief Area of a closed polygon (Z_POLYAREA).
 * @details Translation of Z_POLYAREA of serv_xnl4v5.f90. The center of
 * gravity, which is computed but not returned by the Fortran code, is
 * omitted.
 *
 * Kept as in the WW3 code (please review): Z_POLYAREA has no IMPLICIT NONE.
 * For fewer than 2 points, it sets the variables CRF, XZ and YZ, which are
 * not declared and therefore implicit local variables, apparently intended
 * as outputs (circumference and center of gravity). The center of gravity
 * (SUMX, SUMY) is accumulated but never returned. Only the area is used.
 * @param x x-coordinates of the polygon.
 * @param y y-coordinates of the polygon.
 * @return The area (positive for a counter-clockwise polygon), zero for
 * fewer than 2 points.
 * @pre y.size() == x.size().
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Z_POLYAREA by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float z_polyarea(const std::span<const float> x,
                 const std::span<const float> y) noexcept {
  const std::size_t npol = x.size();
  if (npol <= 1U) {
    // Possible bug: the Fortran code also sets undeclared (implicit local)
    // variables CRF, XZ and YZ here
    return 0.0F;
  }
  const float xmean = 0.5F * (fortran_minval(x) + fortran_maxval(x));
  const float ymean = 0.5F * (fortran_minval(y) + fortran_maxval(y));

  float area = 0.0F;
  for (std::size_t ipol = 0; ipol < npol; ++ipol) {
    const std::size_t ipol1 = (ipol + 1U == npol) ? 0U : ipol + 1U;
    const float xa = x[ipol];
    const float ya = y[ipol];
    const float xb = x[ipol1];
    const float yb = y[ipol1];
    const float darea =
        0.5F * (((xa - xmean) * (yb - ymean)) - ((xb - xmean) * (ya - ymean)));
    area = area + darea;
  }
  return area;
}

// --- y_gauleg ---------------------------------------------------------------
/**
 * @brief Gauss-Legendre positions and weights (Y_GAULEG).
 * @details Translation of Y_GAULEG of serv_xnl4v5.f90 (GAULEG of Numerical
 * Recipes), in double precision as the Fortran code. The interval limits
 * are added in single precision before the conversion to double precision,
 * as in the Fortran expressions 0.5d0*(x2+x1) and 0.5d0*(x2-x1).
 * @param x1 Lower limit of the interval.
 * @param x2 Upper limit of the interval.
 * @param[out] x Positions (size n).
 * @param[out] w Weights (size n).
 * @pre w.size() == x.size().
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Y_GAULEG by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void y_gauleg(const float x1, const float x2, const std::span<float> x,
              const std::span<float> w) noexcept {
  const auto n = static_cast<int>(x.size());
  const int m = (n + 1) / 2;
  const double xm = 0.5 * static_cast<double>(x2 + x1);
  const double xl = 0.5 * static_cast<double>(x2 - x1);
  for (int i = 1; i <= m; ++i) {
    double z = std::cos(kGaulegPi * (static_cast<double>(i) - 0.25) /
                        (static_cast<double>(n) + 0.5));
    double p1 = 0.0;
    double p2 = 0.0;
    double pp = 0.0;
    for (;;) {
      p1 = 1.0;
      p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        const auto dj = static_cast<double>(j);
        p1 = ((((2.0 * dj) - 1.0) * z * p2) - ((dj - 1.0) * p3)) / dj;
      }
      pp = static_cast<double>(n) * ((z * p1) - p2) / ((z * z) - 1.0);
      const double z1 = z;
      z = z1 - (p1 / pp);
      if (std::abs(z - z1) <= kGaulegEps) {
        break;
      }
    }
    const std::size_t lower = to_index(i - 1);
    const std::size_t upper = to_index(n - i);
    x[lower] = static_cast<float>(xm - (xl * z));
    x[upper] = static_cast<float>(xm + (xl * z));
    w[lower] = static_cast<float>(2.0 * xl / ((1.0 - (z * z)) * pp * pp));
    w[upper] = w[lower];
  }
}

// --- q_loc_w1w3 -------------------------------------------------------------
/**
 * @brief Straight locus for the special case sigma_1 = sigma_3
 * (Q_LOC_W1W3).
 * @details Translation of Q_LOC_W1W3 of mod_xnl4v5.f90, based on SHLOCX of
 * Resio and Tracy. Computes NLOCUS0 points of k2 and k4 on two parallel
 * lines, and the distance along the locus.
 *
 * Kept as in the WW3 code (please review): the angle of the symmetry axis is
 * computed as 0.5 (180 - |180 - |dir3 - dir1||) with the directions in
 * radians. The constant 180 is in degrees, so that the expression reduces
 * to 0.5 |dir3 - dir1|.
 * @param[in,out] context Context with k1 and k3, and the raw locus.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_LOC_W1W3 by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_loc_w1w3(GridContext &context) noexcept {
  const int npts = context.settings.nlocus0;
  LocusPoints &raw = context.raw;
  const float dir1 = std::atan2(context.k1y, context.k1x);
  const float dir3 = std::atan2(context.k3y, context.k3x);
  // Possible bug: 180 (degrees) applied to directions in radians
  float dirs = 0.5F * (kHalfCircleDeg -
                       std::abs(kHalfCircleDeg - std::abs(dir3 - dir1)));
  const float k1m =
      std::sqrt((context.k1x * context.k1x) + (context.k1y * context.k1y));
  const float xk0 = k1m * std::cos(dirs);
  const float yk0 = k1m * std::sin(dirs);
  const float dk0 = kStraightLocusLength / (static_cast<float>(npts) - 1.0F);
  dirs = dirs + dir1;
  const int half = npts / 2; // integer division as in the Fortran code
  for (int ipt = 1; ipt <= npts; ++ipt) {
    const float w2 = 2.0F * static_cast<float>(ipt - half) * dk0;
    const float xx2 = w2 * xk0;
    const float yy2 = yk0;
    raw.k2x(ipt) = (xx2 * std::cos(dirs)) - (yy2 * std::sin(dirs));
    raw.k2y(ipt) = (yy2 * std::cos(dirs)) + (xx2 * std::sin(dirs));
    const float xx4 = xx2;
    const float yy4 = -yy2;
    raw.k4x(ipt) = (xx4 * std::cos(dirs)) - (yy4 * std::sin(dirs));
    raw.k4y(ipt) = (yy4 * std::cos(dirs)) + (xx4 * std::sin(dirs));
    raw.distance(ipt) = static_cast<float>(ipt - 1) * dk0 * xk0;
  }
}

// --- LocusExtent ------------------------------------------------------------
/**
 * @brief Position and size of a locus (output of Q_LOCPOS).
 */
struct LocusExtent {
  float ka = 0.0F;     ///< Lowest k on the symmetry axis (KA).
  float kb = 0.0F;     ///< Highest k on the symmetry axis (KB).
  float kw = 0.0F;     ///< Half width of the locus (KW).
  float length = 0.0F; ///< Estimated length of the locus (LOCLEN).
};

// --- bracket_root -----------------------------------------------------------
/**
 * @brief Doubles the second start value until the root is bracketed (loops
 * in Q_LOCPOS for ka and kb at finite depth).
 * @tparam Function Type of the locus function.
 * @param function The locus function X_LOCUS1.
 * @param value1 Value of the function at the first start value (ZZ1).
 * @param[in,out] start2 Second start value (KK2).
 * @param value2 Value of the function at start2 (ZZ2).
 * @return False if the maximum number of iterations is reached (ITER >=
 * MAXITER), as in the Fortran code, also if the last step brackets the root.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
template <ScalarFunction Function>
bool bracket_root(const Function &function, const float value1, float &start2,
                  float value2) noexcept {
  int iter = 0;
  while (value1 * value2 >= 0.0F && iter < kBracketMaxIterations) {
    iter = iter + 1;
    start2 = start2 * 2.0F;
    value2 = function(start2);
  }
  return iter < kBracketMaxIterations;
}

// --- locus_axis_finite_depth ------------------------------------------------
/**
 * @brief Positions ka and kb of the locus on the symmetry axis for finite
 * depth (part of Q_LOCPOS).
 * @param context Context with the locus parameters.
 * @param kp |k2| at the maximum of the locus function, |p|.
 * @param[out] extent ka and kb.
 * @return kSuccess, kStartKa or kStartKb.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_LOCPOS by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError locus_axis_finite_depth(const GridContext &context, const float kp,
                                  LocusExtent &extent) noexcept {
  const LocusParameters &locus = context.locus;
  const auto locus1 = [&locus](const float k) noexcept {
    return compute_x_locus1(k, locus);
  };
  const float eps = std::numeric_limits<float>::epsilon();
  if (locus.frequency_difference < 0.0F) {
    float kk1 = 0.0F;
    float kk2 = kp;
    float kacc = kRootAccuracyFactor * std::max(kk1, kk2) * eps;
    extent.ka = z_root2(locus1, kk1, kk2, kacc).root;

    const float zp = locus1(kp);
    kk1 = kp;
    kk2 = kp;
    if (!bracket_root(locus1, zp, kk2, zp)) {
      return GridError::kStartKb;
    }
    kacc = kRootAccuracyFactor * std::max(kk1, kk2) * eps;
    extent.kb = z_root2(locus1, kk1, kk2, kacc).root;
  } else {
    float kk1 = 0.0F;
    float kk2 = -kp;
    if (!bracket_root(locus1, locus1(kk1), kk2, locus1(kk2))) {
      return GridError::kStartKa;
    }
    float kacc =
        kRootAccuracyFactor * std::max(std::abs(kk1), std::abs(kk2)) * eps;
    extent.ka = z_root2(locus1, kk1, kk2, kacc).root;

    kk1 = 0.0F;
    kk2 = kp;
    if (!bracket_root(locus1, locus1(kk1), kk2, locus1(kk2))) {
      return GridError::kStartKb;
    }
    kacc = kRootAccuracyFactor * std::max(kk1, kk2) * eps;
    // Possible bug: the Fortran code passes LUQ_TST instead of LUTEST to
    // Z_ROOT2 here, so that the iterations are written to the test file
    // (not reproduced)
    extent.kb = z_root2(locus1, kk1, kk2, kacc).root;
  }
  return GridError::kSuccess;
}

// --- locus_width ------------------------------------------------------------
/**
 * @brief Half width of the locus at the midpoint (part of Q_LOCPOS).
 * @param context Context with the locus parameters (with the midpoint).
 * @return The parameter BETAW of the crossing of the locus perpendicular to
 * the symmetry axis.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_LOCPOS by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float locus_width(const GridContext &context) noexcept {
  const LocusParameters &locus = context.locus;
  const float eps = std::numeric_limits<float>::epsilon();
  const float px = locus.difference_x;
  const float py = locus.difference_y;
  const float kmidx = locus.midpoint_x;
  const float kmidy = locus.midpoint_y;

  const float beta1 = 0.0F;
  const float kk1x = kmidx;
  const float kk1y = kmidy;
  float beta2 = kFirstWidthStep;
  float kk2x = kmidx - (beta2 * py);
  float kk2y = kmidy + (beta2 * px);
  float zz1 = compute_x_flocus(kk1x, kk1y, locus);
  float zz2 = compute_x_flocus(kk2x, kk2y, locus);

  int iter = 0;
  while (zz1 * zz2 > 0.0F && iter < kBracketMaxIterations) {
    iter = iter + 1;
    kk2x = kmidx - (beta2 * py);
    kk2y = kmidy + (beta2 * px);
    zz1 = compute_x_flocus(kk1x, kk1y, locus);
    zz2 = compute_x_flocus(kk2x, kk2y, locus);
    beta2 = beta2 * 2.0F;
  }

  const float bacc = kRootAccuracyFactor * std::max(beta1, beta2) * eps;
  const auto locus2 = [&locus](const float lambda) noexcept {
    return compute_x_locus2(lambda, locus);
  };
  return z_root2(locus2, beta1, beta2, bacc).root;
}

// --- locus_length -----------------------------------------------------------
/**
 * @brief Estimated length of the locus as the circumference of an ellipse
 * (part of Q_LOCPOS).
 * @param extent ka, kb and kw of the locus.
 * @return The estimated length (LOCLEN).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_LOCPOS by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float locus_length(const LocusExtent &extent) noexcept {
  const float aa = 0.5F * std::abs(extent.ka - extent.kb);
  const float bb = extent.kw;
  float mm = 0.0F;
  if (aa > bb) {
    const float ratio = bb / aa;
    mm = 1.0F - (ratio * ratio);
  } else {
    const float ratio = aa / bb;
    mm = 1.0F - (ratio * ratio);
  }
  const float mm1 = 1.0F - mm;
  if (mm1 == 0.0F) {
    return 4.0F * std::max(aa, bb);
  }
  return 4.0F * std::max(aa, bb) *
         ((1.0F + (kEllipseA1 * mm1) + (kEllipseA2 * (mm1 * mm1))) +
          (((kEllipseB1 * mm1) + (kEllipseB2 * (mm1 * mm1))) *
           std::log(1.0F / mm1)));
}

// --- q_locpos ---------------------------------------------------------------
/**
 * @brief Position, size and estimated length of the locus (Q_LOCPOS).
 * @details Translation of Q_LOCPOS of mod_xnl4v5.f90. Computes the lowest
 * and highest wavenumbers ka and kb of the locus on its symmetry axis
 * (explicitly for deep water, with Z_ROOT2 for finite depth), the midpoint
 * (module variables KMIDX and KMIDY, stored in the locus parameters), the
 * half width kw and the estimated length of the locus. The values of the
 * locus functions at ka, kb and the width (ZA, ZB, ZW) and KM, which are
 * computed but not used, are omitted.
 * @param[in,out] context Context with the locus parameters; the midpoint is
 * set.
 * @param[out] extent ka, kb, kw and the length.
 * @return kSuccess, kStartKa or kStartKb.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_LOCPOS by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError q_locpos(GridContext &context, LocusExtent &extent) noexcept {
  LocusParameters &locus = context.locus;
  const float q = locus.frequency_difference;
  const float pmag = locus.difference_magnitude;
  const float kpx = -locus.difference_x;
  const float kpy = -locus.difference_y;
  const float kp = std::sqrt((kpx * kpx) + (kpy * kpy));

  if (locus.dispersion == 1) {
    const float qs = q / locus.sqrt_gravity;
    const float qsq = qs * qs;
    float ka = 0.5F * (-qs + std::sqrt((2.0F * pmag) - qsq));
    float kb = 0.0F;
    if (qs < 0.0F) {
      ka = ka * ka;
      kb = (pmag + qsq) / (2.0F * qs);
    } else {
      ka = -(ka * ka);
      kb = (pmag - qsq) / (2.0F * qs);
    }
    extent.ka = ka;
    extent.kb = kb * kb;
  } else {
    const GridError error = locus_axis_finite_depth(context, kp, extent);
    if (error != GridError::kSuccess) {
      return error;
    }
  }

  const float kmid = 0.5F * (extent.ka + extent.kb);
  if (q < 0.0F) {
    locus.midpoint_x = kmid * std::cos(context.p_angle + context.settings.pi);
    locus.midpoint_y = kmid * std::sin(context.p_angle + context.settings.pi);
  } else {
    locus.midpoint_x = kmid * std::cos(context.p_angle);
    locus.midpoint_y = kmid * std::sin(context.p_angle);
  }

  const float betaw = locus_width(context);
  extent.kw = betaw * pmag;
  extent.length = locus_length(extent);
  return GridError::kSuccess;
}

// --- polar_adaptive ---------------------------------------------------------
/**
 * @brief Adaptive wavenumber steps along the symmetry axis (case 2 of
 * Q_POLAR2).
 * @details The steps are chosen such that the step along the locus is
 * about constant.
 *
 * Kept as in the WW3 code (please review): if the first estimate of the
 * step along the locus has zero length, the new step (DKE) is undefined in
 * the Fortran code. The C++ code keeps the step. With gfortran -O3, the
 * Fortran code uses a value left on the stack, so that such (very narrow)
 * loci differ between the codes (see the file description).
 * @param[in,out] context Context with the locus parameters and the polar
 * arrays.
 * @param kmin Lowest wavenumber of the locus.
 * @param kmax Highest wavenumber of the locus.
 * @param length Estimated length of the locus.
 * @param npol First estimate of the number of points on the axis.
 * @return The number of points on the symmetry axis (NPOL).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_POLAR2 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int polar_adaptive(GridContext &context, const float kmin, const float kmax,
                   const float length, const int npol) noexcept {
  const LocusParameters &locus = context.locus;
  PolarPoints &polar = context.polar;
  const int mpol = context.settings.mlocus / 2;
  const float pang = context.p_angle;

  int ipol = 1;
  polar.wavenumber(ipol) = kmin;
  polar.cosine(ipol) = -1.0F;
  float kold = kmin;
  float cosold = -1.0F;

  float dk0 = (kmax - kmin) / static_cast<float>(npol);
  const float dsz = length / static_cast<float>(context.settings.nlocus0);
  dk0 = dk0 / 2.0F;
  float dk = dk0;
  bool end = false;
  float knew = 0.0F;
  float dkold = 0.0F;
  float cosnew = 0.0F;

  while (polar.wavenumber(ipol) < kmax && !end && ipol < mpol) {
    for (int ipass = 1; ipass <= kPolarPasses; ++ipass) {
      knew = std::min(kmax, polar.wavenumber(ipol) + dk);
      dkold = knew - polar.wavenumber(ipol);
      cosnew = compute_x_cosk(knew, locus);
      const float ang1 = pang + std::acos(cosold);
      const float ang2 = pang + std::acos(cosnew);
      const float kk1 = kold;
      const float kk2 = knew;
      const float arg = (kk1 * kk1) + (kk2 * kk2) -
                        (2.0F * kk1 * kk2 * std::cos(ang1 - ang2));
      const float dsnew = std::sqrt(std::abs(arg));
      // Possible bug: the Fortran DKE is undefined if the first DSNEW is 0
      if (dsnew > 0.0F) {
        dk = dk * dsz / dsnew;
      }
    }
    ipol = ipol + 1;
    polar.wavenumber(ipol) = polar.wavenumber(ipol - 1) + dkold;
    polar.cosine(ipol) = cosnew;
    kold = knew;
    cosold = cosnew;
    if (std::abs(dkold) < kPolarEndFraction * (kmax - kmin)) {
      end = true;
    }
  }

  if (polar.wavenumber(ipol) < kmax && ipol < mpol) {
    ipol = ipol + 1;
    polar.cosine(ipol) = -1.0F;
    polar.wavenumber(ipol) = kmax;
  }
  return ipol;
}

// --- q_polar2 ---------------------------------------------------------------
/**
 * @brief Position of the locus with the polar method (Q_POLAR2).
 * @details Translation of Q_POLAR2 of mod_xnl4v5.f90 (van Vledder, 2000).
 * The wavenumbers along the symmetry axis are linearly spaced (IQ_LOCUS =
 * 1), adaptively spaced (2) or geometrically spaced (3). The second half of
 * the locus is the mirror image of the first half. The start and end points
 * of the Fortran interface are not used and are omitted.
 *
 * Kept as in the WW3 code (please review): with IQ_LOCUS = 0 (accepted by
 * Q_CHKCONFIG), no wavenumbers are computed along the symmetry axis, and the
 * polar arrays of the previous locus are used.
 * @param[in,out] context Context with the locus parameters; the polar
 * arrays, the points of k2 of the raw locus and NLOCUS1 are set.
 * @param kmin Lowest wavenumber of the locus.
 * @param kmax Highest wavenumber of the locus.
 * @param length Estimated length of the locus.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_POLAR2 by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_polar2(GridContext &context, const float kmin, const float kmax,
              const float length) noexcept {
  const LocusParameters &locus = context.locus;
  PolarPoints &polar = context.polar;
  const float pang = context.p_angle;
  int npol = ((context.settings.nlocus0 + 1) / 2) + 1;

  switch (context.settings.iq_locus) {
  case 1: {
    const float dk = (kmax - kmin) / static_cast<float>(npol - 1);
    for (int ipol = 1; ipol <= npol; ++ipol) {
      polar.wavenumber(ipol) = kmin + (static_cast<float>(ipol - 1) * dk);
      polar.cosine(ipol) = compute_x_cosk(polar.wavenumber(ipol), locus);
    }
    break;
  }
  case 2:
    npol = polar_adaptive(context, kmin, kmax, length, npol);
    break;
  case 3: {
    const float kratio =
        std::pow(kmax / kmin, 1.0F / (static_cast<float>(npol) - 1.0F));
    for (int ipol = 1; ipol <= npol; ++ipol) {
      polar.wavenumber(ipol) =
          kmin * std::pow(kratio, static_cast<float>(ipol) - 1.0F);
      polar.cosine(ipol) = compute_x_cosk(polar.wavenumber(ipol), locus);
    }
    break;
  }
  default:
    // Possible bug: IQ_LOCUS = 0 uses the polar arrays of the previous locus
    break;
  }

  context.raw_count = (2 * npol) - 2;

  polar.angle(1) = pang + std::acos(polar.cosine(1));
  polar.cosine(1) = std::cos(polar.angle(1));
  for (int ipol = 2; ipol <= npol; ++ipol) {
    const int jpol = (2 * npol) - ipol;
    polar.angle(ipol) = pang + std::acos(polar.cosine(ipol));
    polar.angle(jpol) = pang - std::acos(polar.cosine(ipol));
    polar.cosine(jpol) = std::cos(polar.angle(jpol));
    polar.wavenumber(jpol) = polar.wavenumber(ipol);
  }

  for (int ipol = 1; ipol <= context.raw_count; ++ipol) {
    context.raw.k2x(ipol) =
        polar.wavenumber(ipol) * std::cos(polar.angle(ipol));
    context.raw.k2y(ipol) =
        polar.wavenumber(ipol) * std::sin(polar.angle(ipol));
  }
}

// --- locus_coefficients -----------------------------------------------------
/**
 * @brief Steps, Jacobian and coupling coefficient along the locus (last
 * part of Q_CMPLOCUS).
 * @param[in,out] context Context with the raw locus.
 * @param straight True for the straight locus (|q| < EPS_Q).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_CMPLOCUS by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void locus_coefficients(GridContext &context, const bool straight) noexcept {
  const XnlGridSettings &settings = context.settings;
  LocusPoints &raw = context.raw;
  const int nlocus1 = context.raw_count;
  raw.distance(1) = 0.0F;
  for (int iloc = 1; iloc <= nlocus1; ++iloc) {
    if (!straight) {
      const int ip1 = (iloc + 1 > nlocus1) ? 1 : iloc + 1;
      const int im1 = (iloc - 1 < 1) ? nlocus1 : iloc - 1;
      const float dxp = raw.k2x(iloc) - raw.k2x(ip1);
      const float dyp = raw.k2y(iloc) - raw.k2y(ip1);
      const float dxm = raw.k2x(iloc) - raw.k2x(im1);
      const float dym = raw.k2y(iloc) - raw.k2y(im1);
      const float dsp = std::sqrt((dxp * dxp) + (dyp * dyp));
      const float dsm = std::sqrt((dxm * dxm) + (dym * dym));
      if (iloc < nlocus1) {
        raw.distance(iloc + 1) = raw.distance(iloc) + dsp;
      }
      raw.step(iloc) = 0.5F * (dsp + dsm);
    }
    raw.jacobian(iloc) =
        compute_x_jacobian(raw.k2x(iloc), raw.k2y(iloc), raw.k4x(iloc),
                           raw.k4y(iloc), settings.q_depth, settings.q_grav);
    raw.coupling(iloc) =
        compute_x_cple(context.k1x, context.k1y, raw.k2x(iloc), raw.k2y(iloc),
                       context.k3x, context.k3y, raw.k4x(iloc), raw.k4y(iloc),
                       settings.iq_cple, settings.q_depth, settings.q_grav);
  }
}

// --- q_cmplocus -------------------------------------------------------------
/**
 * @brief Locus of one (k1, k3) combination (Q_CMPLOCUS).
 * @details Translation of Q_CMPLOCUS of mod_xnl4v5.f90. Sets the locus
 * parameters, computes the locus (Q_LOC_W1W3 for |q| < EPS_Q, otherwise
 * Q_LOCPOS and Q_POLAR2 with a check of the area of the locus), and the
 * steps, Jacobian and coupling coefficient along the locus. The angles
 * XANG and SANG and the start and end points, which are computed but not
 * used, are omitted.
 *
 * Kept as in the WW3 code (please review): the locus is computed as a
 * straight line for |q| < EPS_Q = 0.001, while Q_MODIFY treats it as a
 * straight line only for |q| < 1e-5.
 * @param[in,out] context Context with k1 and k3; the locus parameters and
 * the raw locus are set.
 * @return kSuccess, kStartKa, kStartKb or kPolar2.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_CMPLOCUS by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError q_cmplocus(GridContext &context) noexcept {
  const XnlGridSettings &settings = context.settings;
  LocusParameters &locus = context.locus;
  LocusPoints &raw = context.raw;

  const float px = context.k1x - context.k3x;
  const float py = context.k1y - context.k3y;
  locus.difference_x = px;
  locus.difference_y = py;
  locus.difference_magnitude = std::sqrt((px * px) + (py * py));
  context.p_angle = std::atan2(py, px);
  const float k1m =
      std::sqrt((context.k1x * context.k1x) + (context.k1y * context.k1y));
  const float k3m =
      std::sqrt((context.k3x * context.k3x) + (context.k3y * context.k3y));
  const float w1 = compute_x_disper(k1m, settings.q_depth, settings.iq_disp,
                                    settings.q_grav);
  const float w3 = compute_x_disper(k3m, settings.q_depth, settings.iq_disp,
                                    settings.q_grav);
  const float q = w1 - w3;
  locus.frequency_difference = q;

  // Possible bug: EPS_Q = 0.001 here, while Q_MODIFY uses 1e-5
  const bool straight = std::abs(q) < settings.eps_q;
  if (straight) {
    q_loc_w1w3(context);
    context.raw_count = settings.nlocus0;
    raw.step.fill(settings.mlocus, raw.distance(2) - raw.distance(1));
  } else {
    LocusExtent extent;
    const GridError error = q_locpos(context, extent);
    if (error != GridError::kSuccess) {
      return error;
    }
    q_polar2(context, extent.ka, extent.kb, extent.length);

    const float area1 = z_polyarea(raw.k2x.first(context.raw_count),
                                   raw.k2y.first(context.raw_count));
    const float area2 =
        settings.pi * (extent.kb - extent.ka) * 0.5F * extent.kw;
    const float ratio = std::max(area1 / area2, area2 / area1);
    if (ratio > kAreaRatioLimit && k3m / k1m < kAreaCheckRatio) {
      return GridError::kPolar2;
    }

    for (int iloc = 1; iloc <= context.raw_count; ++iloc) {
      raw.k4x(iloc) = raw.k2x(iloc) + px;
      raw.k4y(iloc) = raw.k2y(iloc) + py;
    }
  }

  locus_coefficients(context, straight);
  return GridError::kSuccess;
}

// --- q_symmetry -------------------------------------------------------------
/**
 * @brief Symmetry factor to reduce the integration (Q_SYMMETRY).
 * @details Translation of Q_SYMMETRY of mod_xnl4v5.f90. With IQ_SYM = 1, the
 * factor is 0 where |k3 - k1| >= |k4 - k1|, and 1 elsewhere.
 * @param context Context with k1, k3 and IQ_SYM.
 * @param k4x x-components of k4.
 * @param k4y y-components of k4.
 * @param[out] symmetry Symmetry factor (elements 1 to nloc).
 * @param nloc Number of points.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SYMMETRY by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_symmetry(const GridContext &context, const WorkArray &k4x,
                const WorkArray &k4y, WorkArray &symmetry,
                const int nloc) noexcept {
  symmetry.fill(nloc, 1.0F);
  if (context.settings.iq_sym == 1) {
    const float dx13 = context.k1x - context.k3x;
    const float dy13 = context.k1y - context.k3y;
    const float dk13 = (dx13 * dx13) + (dy13 * dy13);
    for (int iloc = 1; iloc <= nloc; ++iloc) {
      const float dx14 = context.k1x - k4x(iloc);
      const float dy14 = context.k1y - k4y(iloc);
      const float dk14 = (dx14 * dx14) + (dy14 * dy14);
      if (dk13 >= dk14) {
        symmetry(iloc) = 0.0F;
      }
    }
  }
}

// --- LocusSpacing -----------------------------------------------------------
/**
 * @brief Old and new coordinates along the locus in Q_MODIFY.
 */
struct LocusSpacing {
  int nold = 0;      ///< Old number of points (NOLD).
  int nnew = 0;      ///< New number of points (NNEW).
  float slen = 0.0F; ///< Length of the locus (SLEN).
  WorkArray sold;    ///< Old coordinates along the locus (SOLD).
  WorkArray snew;    ///< New coordinates along the locus (SNEW).

  /**
   * @brief Allocates the coordinates.
   * @param old_count Old number of points.
   * @param new_count New number of points.
   */
  LocusSpacing(const int old_count, const int new_count)
      : nold(old_count), nnew(new_count), sold(old_count), snew(new_count) {}
};

// --- modify_spacing ---------------------------------------------------------
/**
 * @brief Length of the locus and new coordinates along the locus (part of
 * Q_MODIFY).
 * @details Closes the raw locus (for |q| > 1e-5), and computes the new
 * coordinates and steps along the locus (Gauss-Legendre or equidistant).
 * @param[in,out] context Context with the raw locus; the raw locus is
 * closed, and the steps of the modified locus are set.
 * @param[in,out] spacing nold and nnew; the length and coordinates are set.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MODIFY by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void modify_spacing(GridContext &context, LocusSpacing &spacing) noexcept {
  const XnlGridSettings &settings = context.settings;
  const float q = context.locus.frequency_difference;
  LocusPoints &raw = context.raw;
  const int nold = spacing.nold;
  const int nnew = spacing.nnew;

  if (std::abs(q) < kModifyStraightLimit) {
    spacing.slen = raw.distance(nold);
    for (int iold = 1; iold <= nold; ++iold) {
      spacing.sold(iold) = raw.distance(iold);
    }
  } else {
    spacing.slen = 0.0F;
    for (int iold = 1; iold <= nold - 1; ++iold) {
      spacing.sold(iold) = raw.distance(iold);
      spacing.slen = spacing.slen + raw.step(iold);
    }
    spacing.sold(nold) = spacing.slen;
    raw.k2x(nold) = raw.k2x(1);
    raw.k2y(nold) = raw.k2y(1);
    raw.k4x(nold) = raw.k4x(1);
    raw.k4y(nold) = raw.k4y(1);
    raw.jacobian(nold) = raw.jacobian(1);
    raw.coupling(nold) = raw.coupling(1);
  }

  if (settings.iq_gauleg > 0) {
    // The Fortran test IQ_GAULEG > NNEW (STOP) cannot be true here
    y_gauleg(0.0F, spacing.slen, spacing.snew.first(nnew),
             context.modified.step.first(nnew));
  } else {
    float dsnew = 0.0F;
    if (std::abs(q) > kModifyStraightLimit) {
      dsnew = spacing.slen / static_cast<float>(nnew);
      for (int inew = 1; inew <= nnew; ++inew) {
        spacing.snew(inew) = (static_cast<float>(inew) - 1.0F) * dsnew;
      }
    } else {
      dsnew = spacing.slen / (static_cast<float>(nnew) - 1.0F);
      for (int inew = 1; inew <= nnew; ++inew) {
        spacing.snew(inew) = static_cast<float>(inew - 1) * dsnew;
      }
    }
    context.modified.step.fill(settings.mlocus, dsnew);
  }
}

// --- interpolate ------------------------------------------------------------
/**
 * @brief One call of Z_INTP1 in Q_MODIFY.
 * @param[in,out] context Context; the error is stored in its slot.
 * @param spacing Old and new coordinates.
 * @param source Values on the raw locus.
 * @param[out] target Values on the modified locus.
 * @param slot Slot of the error in XnlGridStatus::intp.
 * @return The error of Z_INTP1.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int interpolate(GridContext &context, const LocusSpacing &spacing,
                const WorkArray &source, WorkArray &target,
                const InterpolationSlot slot) noexcept {
  const int ierr =
      z_intp1(spacing.sold.first(spacing.nold), source.first(spacing.nold),
              spacing.snew.first(spacing.nnew), target.first(spacing.nnew));
  std::span(context.interpolation)[static_cast<std::size_t>(slot)] = ierr;
  return ierr;
}

// --- lump_locus -------------------------------------------------------------
/**
 * @brief Lumping of the coefficients along the locus (part of Q_MODIFY).
 * @details For the straight locus (|q| < 1e-5), the NLOCUS1 points are
 * lumped with the index floor((i - 1) diold / dinew) + 1, and for the closed
 * locus the NOLD - 1 points with the index floor((i - 1) diold / dinew +
 * 1.49999), cyclic.
 *
 * Kept as in the WW3 code (please review): only the entries of the Jacobian
 * and coupling coefficient of the modified locus that receive lumped points
 * are set (to 1). The other entries keep the values of earlier loci.
 * @param[in,out] context Context with the raw locus; the modified locus is
 * set.
 * @param spacing Old and new number of points and length of the locus.
 * @param straight True for the straight locus.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MODIFY by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void lump_locus(GridContext &context, const LocusSpacing &spacing,
                const bool straight) noexcept {
  const XnlGridSettings &settings = context.settings;
  LocusPoints &raw = context.raw;
  LocusPoints &modified = context.modified;
  const int nold = spacing.nold;
  const int nnew = spacing.nnew;

  const float diold = straight ? spacing.slen / static_cast<float>(nold)
                               : spacing.slen / static_cast<float>(nold - 1);
  const float dinew = spacing.slen / static_cast<float>(nnew);
  modified.step.fill(settings.mlocus, 0.0F);
  q_symmetry(context, raw.k4x, raw.k4y, raw.symmetry, nold);

  const int npoints = straight ? context.raw_count : nold - 1;
  for (int iloc = 1; iloc <= npoints; ++iloc) {
    int jloc = 0;
    if (straight) {
      jloc =
          fortran_floor((static_cast<float>(iloc) - 1.0F) * diold / dinew) + 1;
    } else {
      jloc = fortran_floor(((static_cast<float>(iloc) - 1.0F) * diold / dinew) +
                           kLumpRounding);
      jloc = ((jloc - 1 + nnew) % nnew) + 1;
    }
    modified.step(jloc) =
        modified.step(jloc) + (raw.coupling(iloc) * raw.step(iloc) /
                               raw.jacobian(iloc) * raw.symmetry(iloc));
    // Possible bug: entries without lumped points keep earlier values
    modified.jacobian(jloc) = 1.0F;
    modified.coupling(jloc) = 1.0F;
  }
  modified.symmetry.fill(settings.mlocus, 1.0F);
}

// --- modify_locus -----------------------------------------------------------
/**
 * @brief Redistribution of the points along the locus (Q_MODIFY with IQ_MOD
 * = 1).
 * @details Kept as in the WW3 code (please review): for the straight locus
 * (|q| < 1e-5), the interpolation errors are not checked (the original
 * Fortran code wrote them to the error file without an error; this message
 * is not reproduced).
 * @param[in,out] context Context with the raw locus; the modified locus and
 * NLOCUS are set.
 * @return kSuccess or kInterpolation.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MODIFY by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError modify_locus(GridContext &context) noexcept {
  const XnlGridSettings &settings = context.settings;
  const float q = context.locus.frequency_difference;
  LocusPoints &raw = context.raw;
  LocusPoints &modified = context.modified;

  int nold = context.raw_count;
  if (std::abs(q) > kModifyStraightLimit) {
    nold = nold + 1;
  }
  int nnew = settings.nlocus0;
  if (settings.iq_gauleg > 0) {
    nnew = settings.iq_gauleg;
  } else if (settings.iq_lump > 0) {
    nnew = settings.iq_lump;
  }

  LocusSpacing spacing(nold, nnew);
  modify_spacing(context, spacing);

  const bool straight = std::abs(q) < kModifyStraightLimit;
  int jerr = 0;
  jerr += interpolate(context, spacing, raw.k2x, modified.k2x,
                      InterpolationSlot::kX2);
  jerr += interpolate(context, spacing, raw.k2y, modified.k2y,
                      InterpolationSlot::kY2);
  jerr += interpolate(context, spacing, raw.k4x, modified.k4x,
                      InterpolationSlot::kX4);
  jerr += interpolate(context, spacing, raw.k4y, modified.k4y,
                      InterpolationSlot::kY4);
  jerr += interpolate(context, spacing, raw.distance, modified.distance,
                      InterpolationSlot::kDistance);
  q_symmetry(context, modified.k4x, modified.k4y, modified.symmetry, nnew);

  if (settings.iq_lump > 0) {
    lump_locus(context, spacing, straight);
  } else {
    jerr += interpolate(context, spacing, raw.jacobian, modified.jacobian,
                        InterpolationSlot::kJacobian);
    jerr += interpolate(context, spacing, raw.coupling, modified.coupling,
                        InterpolationSlot::kCoupling);
  }

  // Possible bug: no error check for the straight locus (|q| < 1e-5)
  if (!straight && jerr > 0) {
    return GridError::kInterpolation;
  }
  context.count = nnew;
  return GridError::kSuccess;
}

// --- q_modify ---------------------------------------------------------------
/**
 * @brief Modification of the points along the locus (Q_MODIFY).
 * @details Translation of Q_MODIFY of mod_xnl4v5.f90. With IQ_MOD = 0, the
 * raw locus is copied. With IQ_MOD = 1, the points are redistributed along
 * the locus by linear interpolation (Z_INTP1) at equidistant or
 * Gauss-Legendre (Y_GAULEG) positions, optionally with lumping of the
 * coefficients. The symmetry factors (Q_SYMMETRY), and the magnitudes and
 * directions of k2 and k4 are computed. The test output is not
 * reproduced.
 * @param[in,out] context Context with the raw locus; the modified locus and
 * NLOCUS are set.
 * @return kSuccess or kInterpolation.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MODIFY by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError q_modify(GridContext &context) noexcept {
  LocusPoints &raw = context.raw;
  LocusPoints &modified = context.modified;
  context.interpolation.fill(0);

  if (context.settings.iq_mod == 0) {
    context.count = context.raw_count;
    modified.k2x = raw.k2x;
    modified.k2y = raw.k2y;
    modified.k4x = raw.k4x;
    modified.k4y = raw.k4y;
    modified.distance = raw.distance;
    modified.step = raw.step;
    modified.jacobian = raw.jacobian;
    modified.coupling = raw.coupling;
    q_symmetry(context, modified.k4x, modified.k4y, modified.symmetry,
               context.count);
  } else {
    const GridError error = modify_locus(context);
    if (error != GridError::kSuccess) {
      return error;
    }
  }

  const float rade = context.settings.rade;
  LocusWeights &weights = context.weights;
  for (int iloc = 1; iloc <= context.count; ++iloc) {
    const float k2x = modified.k2x(iloc);
    const float k2y = modified.k2y(iloc);
    const float k4x = modified.k4x(iloc);
    const float k4y = modified.k4y(iloc);
    weights.k2_magnitude(iloc) = std::sqrt((k2x * k2x) + (k2y * k2y));
    weights.k4_magnitude(iloc) = std::sqrt((k4x * k4x) + (k4y * k4y));
    weights.k2_angle(iloc) = std::atan2(k2y, k2x) * rade;
    weights.k4_angle(iloc) = std::atan2(k4y, k4x) * rade;
  }
  return GridError::kSuccess;
}

// --- grid_position ----------------------------------------------------------
/**
 * @brief Position of a wavenumber in the non-geometric wavenumber grid, and
 * tail factor (part of Q_WEIGHT).
 * @details Outside the grid, the position below the lowest wavenumber is
 * k / k(1) with a tail factor 0, and above the highest wavenumber the
 * position is extrapolated (limited to WK_MAX) with the tail factor
 * (k / k(nkq))**(QK_TAIL - 1). For a NaN wavenumber, the position is not
 * changed, as in the Fortran code.
 * @param context Context with the grid.
 * @param magnitude The wavenumber magnitude.
 * @param[in,out] position Real wavenumber index (WK_K2, WK_K4).
 * @param[in,out] tail Tail factor (WT_K2, WT_K4).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_WEIGHT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void grid_position(const GridContext &context, const float magnitude,
                   float &position, float &tail) noexcept {
  const XnlGridSettings &settings = context.settings;
  const int nkq = settings.nkq;
  int jpos = 1;
  while (magnitude > context.q_k(jpos)) {
    jpos = jpos + 1;
    if (jpos > nkq) {
      break;
    }
  }

  if (magnitude <= context.q_k(1)) {
    position = magnitude / context.q_k(1);
    tail = 0.0F;
  } else if (magnitude < context.q_k(nkq) && magnitude > context.q_k(1)) {
    const float dk = context.q_k(jpos) - context.q_k(jpos - 1);
    position = static_cast<float>(jpos - 1) +
               ((magnitude - context.q_k(jpos - 1)) / dk);
    tail = 1.0F;
  } else if (magnitude >= context.q_k(nkq)) {
    position = std::min(settings.wk_max, static_cast<float>(nkq) +
                                             ((magnitude - context.q_k(nkq)) /
                                              settings.q_sk_max));
    tail = std::pow(magnitude / context.q_k(nkq), settings.qk_tail - 1.0F);
  }
}

// --- geometric_position -----------------------------------------------------
/**
 * @brief Position of a wavenumber in the geometric wavenumber grid (part of
 * Q_WEIGHT for deep water and geometric scaling).
 * @param settings The settings.
 * @param magnitude The wavenumber magnitude.
 * @return Real wavenumber index, with the log-spacing converted to linear
 * spacing within the bin.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_WEIGHT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
float geometric_position(const XnlGridSettings &settings,
                         const float magnitude) noexcept {
  const float ff =
      1.0F + (std::log(magnitude / settings.kqmin) / std::log(settings.q_kfac));
  const float gg = std::floor(ff);
  return gg + ((std::pow(settings.q_kfac, ff - gg) - 1.0F) /
               (settings.q_kfac - 1.0F));
}

// --- q_weight ---------------------------------------------------------------
/**
 * @brief Positions of k2 and k4 in the spectral grid (Q_WEIGHT).
 * @details Translation of Q_WEIGHT of mod_xnl4v5.f90. Computes the real
 * direction and wavenumber indices of k2 and k4 and the tail factors.
 * @param[in,out] context Context with the magnitudes and directions; the
 * positions and tail factors are set.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_WEIGHT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void q_weight(GridContext &context) noexcept {
  const XnlGridSettings &settings = context.settings;
  LocusWeights &weights = context.weights;
  for (int iloc = 1; iloc <= context.count; ++iloc) {
    const float k2m = weights.k2_magnitude(iloc);
    const float k2a = weights.k2_angle(iloc);
    const float k4m = weights.k4_magnitude(iloc);
    const float k4a = weights.k4_angle(iloc);
    weights.k2_tail(iloc) = 0.0F;
    weights.k4_tail(iloc) = 0.0F;
    weights.k2_apos(iloc) =
        ((k2a - settings.q_ang1) / settings.q_deltad) + 1.0F;
    weights.k4_apos(iloc) =
        ((k4a - settings.q_ang1) / settings.q_deltad) + 1.0F;
    if (settings.iq_disp == 1 && settings.iq_geom == 1) {
      weights.k2_kpos(iloc) = geometric_position(settings, k2m);
      weights.k2_tail(iloc) = 1.0F;
      weights.k4_kpos(iloc) = geometric_position(settings, k4m);
      weights.k4_tail(iloc) = 1.0F;
    } else {
      grid_position(context, k2m, weights.k2_kpos(iloc), weights.k2_tail(iloc));
      grid_position(context, k4m, weights.k4_kpos(iloc), weights.k4_tail(iloc));
    }
  }
}

// --- BilinearWeights --------------------------------------------------------
/**
 * @brief Lower grid indices and bilinear weights of one wavenumber.
 */
struct BilinearWeights {
  int k_index = 0; ///< Lower wavenumber index.
  int a_index = 0; ///< Lower direction index.
  float w1 = 0.0F; ///< Weight (1 - wk)(1 - wa).
  float w2 = 0.0F; ///< Weight wk (1 - wa).
  float w3 = 0.0F; ///< Weight (1 - wk) wa.
  float w4 = 0.0F; ///< Weight wk wa.
};

// --- bilinear_weights -------------------------------------------------------
/**
 * @brief Integer indices and bilinear weights from real indices (part of
 * Q_MAKEGRID).
 * @details Without geometric scaling, points below the lowest wavenumber
 * get index 1 and their weights are moved to the lower index, such that the
 * directional position is retained.
 * @param kpos Real wavenumber index.
 * @param apos Real direction index.
 * @param geometric IQ_GEOM.
 * @return The indices and weights.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MAKEGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
BilinearWeights bilinear_weights(const float kpos, const float apos,
                                 const int geometric) noexcept {
  BilinearWeights result;
  result.k_index = fortran_floor(kpos);
  result.a_index = fortran_floor(apos);
  const float wk = kpos - static_cast<float>(result.k_index);
  const float wa = apos - static_cast<float>(result.a_index);
  result.w1 = (1.0F - wk) * (1.0F - wa);
  result.w2 = wk * (1.0F - wa);
  result.w3 = (1.0F - wk) * wa;
  result.w4 = wk * wa;
  if (geometric == 0 && result.k_index == 0) {
    result.k_index = 1;
    result.w1 = result.w1 + result.w2;
    result.w2 = 0.0F;
    result.w3 = result.w3 + result.w4;
    result.w4 = 0.0F;
  }
  return result;
}

// --- store_locus ------------------------------------------------------------
/**
 * @brief Stores the locus of one (k1, k3) combination in the QUAD arrays
 * (part of Q_MAKEGRID).
 * @details With IQ_COMPACT = 1, the points with |Z| <= 1e-15 are removed.
 * As in the Fortran code, the value of Z of each point is first stored at
 * its own index, and the data of points with zero Z are written at their
 * own index.
 * @param context Context with the modified locus and the positions.
 * @param[in,out] quad The QUAD arrays.
 * @param kmem Wavenumber address in the QUAD arrays (KMEM).
 * @param amem Direction address in the QUAD arrays (AMEM).
 * @param[in,out] status Point counts NZTOT1 and NZTOT2.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MAKEGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void store_locus(const GridContext &context, const QuadArrays &quad,
                 const int kmem, const int amem,
                 XnlGridStatus &status) noexcept {
  const XnlGridSettings &settings = context.settings;
  const LocusPoints &modified = context.modified;
  const LocusWeights &weights = context.weights;
  const std::size_t base =
      to_index(kmem - 1) + (to_index(settings.mkq) * to_index(amem - 1));
  const std::size_t layer = to_index(settings.mkq) * to_index(settings.maq);
  const auto address = [base, layer](const int iloc) noexcept {
    return base + (layer * to_index(iloc - 1));
  };

  int nzloc = 0;
  for (int iloc = 1; iloc <= context.count; ++iloc) {
    const BilinearWeights k2 = bilinear_weights(
        weights.k2_kpos(iloc), weights.k2_apos(iloc), settings.iq_geom);
    const BilinearWeights k4 = bilinear_weights(
        weights.k4_kpos(iloc), weights.k4_apos(iloc), settings.iq_geom);

    const float tfac = weights.k2_tail(iloc) * weights.k4_tail(iloc);
    const std::size_t i = address(iloc);
    quad.locus_factor[i] = modified.coupling(iloc) * modified.step(iloc) *
                           modified.symmetry(iloc) / modified.jacobian(iloc) *
                           tfac;

    int jloc = iloc;
    if (settings.iq_compact == 1 &&
        std::abs(quad.locus_factor[i]) > kCompactThreshold) {
      nzloc = nzloc + 1;
      jloc = nzloc;
      status.nztot1 = status.nztot1 + 1;
    }
    status.nztot2 = status.nztot2 + 1;

    const std::size_t j = address(jloc);
    quad.locus_factor[j] = quad.locus_factor[i];
    quad.k2_index[j] = k2.k_index;
    quad.a2_index[j] = k2.a_index;
    quad.k4_index[j] = k4.k_index;
    quad.a4_index[j] = k4.a_index;
    quad.k2_weight1[j] = k2.w1;
    quad.k2_weight2[j] = k2.w2;
    quad.k2_weight3[j] = k2.w3;
    quad.k2_weight4[j] = k2.w4;
    quad.k4_weight1[j] = k4.w1;
    quad.k4_weight2[j] = k4.w2;
    quad.k4_weight3[j] = k4.w3;
    quad.k4_weight4[j] = k4.w4;
  }

  quad.num_points[base] = (settings.iq_compact == 1) ? nzloc : context.count;
}

// --- compute_combination ----------------------------------------------------
/**
 * @brief Locus and QUAD entries of one (k1, k3) combination (body of the
 * loops of Q_MAKEGRID).
 * @param[in,out] context Context with k1 and k3.
 * @param[in,out] quad The QUAD arrays.
 * @param kmem Wavenumber address in the QUAD arrays (KMEM).
 * @param amem Direction address in the QUAD arrays (AMEM).
 * @param[in,out] status Point counts and interpolation errors.
 * @return kSuccess or the error.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MAKEGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
GridError compute_combination(GridContext &context, const QuadArrays &quad,
                              const int kmem, const int amem,
                              XnlGridStatus &status) noexcept {
  GridError error = q_cmplocus(context);
  if (error != GridError::kSuccess) {
    return error;
  }
  error = q_modify(context);
  if (error != GridError::kSuccess) {
    std::ranges::copy(context.interpolation, status.intp.begin());
    return error;
  }
  // The Fortran code writes beyond the QUAD arrays in this case
  if (context.count > context.settings.klocus) {
    return GridError::kLocusTooLong;
  }
  q_weight(context);
  store_locus(context, quad, kmem, amem, status);
  return GridError::kSuccess;
}

// --- clear_quad -------------------------------------------------------------
/**
 * @brief Sets all QUAD arrays to zero, and QUAD_NLOC to -1.
 * @param[out] quad The QUAD arrays.
 */
void clear_quad(const QuadArrays &quad) noexcept {
  std::ranges::fill(quad.num_points, -1);
  for (const std::span<int> values :
       {quad.k2_index, quad.a2_index, quad.k4_index, quad.a4_index}) {
    std::ranges::fill(values, 0);
  }
  for (const std::span<float> values : {
           quad.k2_weight1,
           quad.k2_weight2,
           quad.k2_weight3,
           quad.k2_weight4,
           quad.k4_weight1,
           quad.k4_weight2,
           quad.k4_weight3,
           quad.k4_weight4,
           quad.locus_factor,
       }) {
    std::ranges::fill(values, 0.0F);
  }
}

} // namespace

// --- compute_q_makegrid -----------------------------------------------------
/**
 * @brief Computes the interaction grid (computation part of Q_MAKEGRID).
 * @details Translation of the loops of Q_MAKEGRID of mod_xnl4v5.f90. For
 * all wavenumbers k1 (only the first one with geometric scaling in deep
 * water) at the reference direction, and all wavenumbers k3 at or above k1
 * and all directions of k3 in the grid sector (except k3 = k1), the locus
 * is computed (Q_CMPLOCUS), modified (Q_MODIFY), its positions in the grid
 * are computed (Q_WEIGHT), and the indices, weights and factors are stored
 * in the QUAD arrays. The QUAD entry of the combination is (KMEM, AMEM)
 * with KMEM = (ikq3 - ikq1 + 1) - (ikq1 - 2 nkq - 2)(ikq1 - 1)/2 and AMEM =
 * iaq3 - iaref + 1. All QUAD arrays are first set to zero (QUAD_NLOC to
 * -1). The computation stops at the first error. See the file description for
 * the changes from the Fortran code and the parts that are kept for review.
 * @param[in] settings Settings of the computation.
 * @param[in] wavenumber Wavenumbers of the grid (Q_K, size nkq).
 * @param[in] direction_deg Directions of the grid in degrees (Q_AD, size
 * naq).
 * @param[out] quad The QUAD arrays.
 * @return Error status, interpolation errors (of the locus with an
 * interpolation error) and point counts.
 * @pre wavenumber.size() >= nkq, direction_deg.size() >= naq, the QUAD
 * arrays have mkq * maq * klocus elements (num_points mkq * maq), and the
 * combinations of the loops fit in mkq and maq.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MAKEGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
XnlGridStatus compute_q_makegrid(const XnlGridSettings &settings,
                                 const std::span<const float> wavenumber,
                                 const std::span<const float> direction_deg,
                                 const QuadArrays &quad) noexcept {
  XnlGridStatus status{};
  clear_quad(quad);
  if (settings.iq_err != 0) {
    status.error = static_cast<int>(GridError::kPreviousError);
    return status;
  }

  GridContext context(settings, wavenumber);
  const auto q_ad = [direction_deg](const int index) noexcept {
    return direction_deg[to_index(index - 1)];
  };
  const int nkq = settings.nkq;
  const int nkq1 = (settings.iq_geom == 0 || settings.iq_disp != 1) ? nkq : 1;
  const float dera = settings.dera;

  GridError error = GridError::kSuccess;
  for (int ikq1 = 1; ikq1 <= nkq1 && error == GridError::kSuccess; ++ikq1) {
    const float kk1 = context.q_k(ikq1);
    context.k1x = kk1 * std::cos(q_ad(settings.iaref) * dera);
    context.k1y = kk1 * std::sin(q_ad(settings.iaref) * dera);
    for (int ikq3 = ikq1; ikq3 <= nkq && error == GridError::kSuccess; ++ikq3) {
      const float kk3 = context.q_k(ikq3);
      for (int iaq3 = settings.iag1;
           iaq3 <= settings.iag2 && error == GridError::kSuccess; ++iaq3) {
        if (iaq3 == settings.iag1 && ikq3 == ikq1) {
          continue;
        }
        const float aa3 = q_ad(iaq3);
        context.k3x = kk3 * std::cos(aa3 * dera);
        context.k3y = kk3 * std::sin(aa3 * dera);
        const int kmem =
            (ikq3 - ikq1 + 1) - ((ikq1 - (2 * nkq) - 2) * (ikq1 - 1) / 2);
        const int amem = iaq3 - settings.iaref + 1;
        error = compute_combination(context, quad, kmem, amem, status);
      }
    }
  }

  status.error = static_cast<int>(error);
  status.nlocus = context.count;
  return status;
}

} // namespace xnl4v5
