/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5.cpp
 * @brief Implementation of the top-level routines of the Xnl library for the
 * WRT (exact) nonlinear four-wave interactions.
 * @details Translation of XNL_INIT, XNL_MAIN, Q_XNL4V4, Q_SETCONFIG,
 * Q_CHKCONFIG, Q_ALLOCATE, Q_SUMMARY, Q_ERROR, Q_STACK, Q_DSCALE and Q_CHKCONS
 * of mod_xnl4v5.f90 (Xnl library by G. Ph. van Vledder), members of the class
 * Xnl (xnl4v5.h). The comments with the Fortran names and formats allow a line
 * by line comparison with the Fortran code. The routines for the spectral and
 * interaction grids are in xnl4v5_control.cpp. The changes from the Fortran
 * code and the parts of the WW3 code that are kept for review are described
 * below.
 *
 * This is a straight translation of the Fortran code without further
 * development or refactoring. The top-level routines and the remaining
 * routines of the former Fortran module are implemented in this file
 * (XNL_INIT, XNL_MAIN, Q_XNL4V4, Q_SETCONFIG, Q_CHKCONFIG, Q_ALLOCATE,
 * Q_SUMMARY, Q_ERROR, Q_STACK, Q_DSCALE, Q_CHKCONS) and xnl4v5_control.cpp
 * (Q_INIT, Q_CTRGRID, Q_SEARCHGRID, Q_MAKEGRID); the computations are in the
 * other files of the library (xnl4v5_kernel.h, xnl4v5_grid.h, ...). The
 * output lines keep the Fortran formats (xnl4v5_format.h). Settings that are
 * part of XnlConfig (xnl4v5_config.h) are kept there, as the Fortran module
 * variables copied with XNL_CONFIG_GET/PUT.
 *
 * Changes from the Fortran code:
 * - No files are opened: the configuration file is read by the caller, the
 *   unit numbers (IUFIND, LUQ_CFG) and the log lines with the unit number of
 *   the configuration file are removed.
 * - No output by default: PRINT, LOGGING and SCREEN are 0 by default (as
 *   before), and the lines that XNL_INIT wrote to the print output without a
 *   test of PRINT (the banner with the version, the MPI process number, and
 *   "For deep water only one grid suffices") are only written for PRINT >=
 *   1. The banner is therefore written after the configuration (Q_SETCONFIG),
 *   so that PRINT of the configuration file applies, and is followed by the
 *   print line of Q_SETCONFIG ("geometric scaling disabled"), as before. The
 *   warnings and errors are always reported.
 * - The stack of routines (Q_STACK) is a scope object (StackFrame), used for
 *   the trace of the messages only. Pushes and pops are always balanced, and
 *   the depth is at most 7, so that the errors STACKMAX, STACKNAME and
 *   STACKCALL of Q_STACK cannot occur and are removed.
 * - Guards against invalid input that the Fortran code did not check (it
 *   then accessed arrays out of bounds): Xnl::init returns 9 for fewer than
 *   one frequency or two directions, and 8 if the arrays cannot be allocated
 *   (Q_ALLOCATE reported the error MEMORY, but XNL_INIT continued with
 *   unallocated arrays); Xnl::compute gives the error GRID if the spectral
 *   grid differs in size from the grid of Xnl::init.
 *
 * Kept as in the WW3 code (please review, not tested unless stated):
 * - IERR of XNL_MAIN is the number of errors (IQ_ERR) of the call. The
 *   warning for a depth below Q_MINDEPTH sets IERR = 1, which is then
 *   overwritten, so that 0 is returned (with a zero transfer).
 * - The error 'wrtvv' of XNL_MAIN cannot occur, since Q_XNL4V4 always
 *   returns IERR = 0 (its errors are counted in IQ_ERR).
 * - For IQUAD outside 1 to 3, IERR of XNL_MAIN was undefined before the
 *   conservation check (XNL_INIT rejects these values, so that this is not
 *   reached); it is 0 here.
 * - The number of warnings in the log (IQ_WARN) is never reset, so that it
 *   counts all warnings since the first call, while the number of errors is
 *   that of the call.
 * - With SEARCH = 1 (IQUAD = 3), Q_XNL4V4 does not call Q_INIT, so that the
 *   wavenumbers passed to the kernel are those of the last call of Q_INIT
 *   (the last depth of XNL_INIT), not those of the actual depth.
 * - Possible bug of the host model interface: the Fortran library had one
 *   state. In WAVEWATCH III, the NL2 interface (NL2_ww3.h) still uses a
 *   single instance, which INSNL2 initializes each time a model definition
 *   file is read, so that with several grids (ww3_multi) the settings and
 *   interaction grids of the last grid are used for all grids, which is
 *   wrong if the spectral grids differ. Each Xnl instance has its own state,
 *   so that a host model can use one instance per grid.
 * See also the notes in the headers of the computations.
 *
 * Attribution: translated from the Xnl library (GurboQuad version 5.03),
 * 1999-2003, Gerbrant Ph. van Vledder, ALKYON Hydraulic Consultancy &
 * Research. No separate copyright statement was included in the original
 * source. The author shared the code through WAVEWATCH III (WW3) before WW3
 * was licensed; the history of the code is documented in the WW3 repository.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from mod_xnl4v5.f90 (XNL_INIT, XNL_MAIN,
 * Q_XNL4V4, Q_SETCONFIG, Q_CHKCONFIG, Q_ALLOCATE, Q_SUMMARY, Q_ERROR,
 * Q_STACK, Q_SETVERSION, Q_DSCALE, Q_CHKCONS) of the Xnl library by G. Ph.
 * van Vledder, as included in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5.h"
#include "xnl4v5_format.h"
#include "xnl4v5_kernel.h"
#include "xnl4v5_main.h"

// System
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace xnl4v5 {

namespace {

/// Line of dashes of the banner of XNL_INIT.
constexpr std::string_view kBannerLine =
    "---------------------------------------------------------------";
/// Line of dashes of the summary (Q_SUMMARY).
constexpr std::string_view kSummaryLine =
    "------------------------------------------------";
/// Last line of the summary (Q_SUMMARY).
constexpr std::string_view kSummaryEnd =
    "----------------------------------------------";
/// Water depth for the deep water methods in XNL_MAIN (IQUAD = 1, 2).
constexpr float kDeepWaterDepth = 1000.0F;
/// Tolerance of the check of a full circle for sector grids (XNL_INIT).
constexpr float kCircleTolerance = 0.001F;
/// Tolerance of the check of a symmetric sector (XNL_INIT).
constexpr float kSymmetryTolerance = 0.01F;
/// Half circle in degrees (XNL_INIT).
constexpr float kHalfCircleDeg = 180.0F;
/// Factor of MLOCUS = 1.3 NLOCUS0 (Q_ALLOCATE).
constexpr float kMlocusFactor = 1.3F;
/// Gravity of the former module m_constants, used for SQRTG (see
/// xnl4v5_physics.h: g = 9.81 there, Q_GRAV elsewhere).
constexpr float kConstantsGravity = 9.81F;
/// Length of the trace of a message (CHARACTER(LEN=256) in Q_ERROR).
constexpr std::size_t kTraceLength = 256;

// --- upper_case -------------------------------------------------------------
/**
 * @brief Key in upper case (Z_UPPER, letters a to z only).
 * @param key The key.
 * @return The key in upper case.
 */
std::string upper_case(const std::string_view key) {
  std::string result(key);
  for (char &c : result) {
    if (c >= 'a' && c <= 'z') {
      c = static_cast<char>(c - 'a' + 'A');
    }
  }
  return result;
}

} // namespace

// --- StackFrame -------------------------------------------------------------
/**
 * @brief Pushes a routine name (Q_STACK('+name')).
 * @param stack The stack.
 * @param name Name of the routine (a string literal).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_STACK by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
StackFrame::StackFrame(std::vector<std::string_view> &stack,
                       const std::string_view name)
    : stack_(stack) {
  stack_.push_back(name);
}

/**
 * @brief Pops the routine name (Q_STACK('-name')).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_STACK by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
StackFrame::~StackFrame() { stack_.pop_back(); }

// --- Xnl::Xnl ---------------------------------------------------------------
/**
 * @brief Sets the constants of the former module m_constants
 * (INIT_CONSTANTS, called by INSNL2 in WW3).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from INIT_CONSTANTS of mod_constants.f90.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
Xnl::Xnl()
    : pi_(4.0F * std::atan(1.0F)), dera_(pi_ / kHalfCircleDeg),
      rade_(kHalfCircleDeg / pi_), sqrtg_(std::sqrt(kConstantsGravity)) {}

// --- Xnl::print -------------------------------------------------------------
/**
 * @brief Adds an output line to the report (Q_REPORT).
 * @param channel Channel.
 * @param line The line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::print(const Channel channel, const std::string_view line) {
  report_.add_line(channel, line);
}

// --- Xnl::error -------------------------------------------------------------
/**
 * @brief Warning or error (Q_ERROR): counted and added to the report.
 * @details The trace is the stack of routines joined with " > ".
 * @param type 'w' or 'W' warning, 'e' or 'E' error (other: not counted,
 * reported as error).
 * @param name Name of the error.
 * @param text Message.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_ERROR by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::error(const char type, const std::string_view name,
                const std::string_view text) {
  const bool warning = type == 'w' || type == 'W';
  if (warning) {
    ++iq_warn_;
  } else if (type == 'e' || type == 'E') {
    ++iq_err_;
  }
  std::string trace;
  for (const std::string_view entry : stack_) {
    if (!trace.empty()) {
      trace += " > ";
    }
    trace += entry;
  }
  // character(len=256) trace of the Fortran code
  if (trace.size() > kTraceLength) {
    trace.resize(kTraceLength);
  }
  report_.add_message(warning ? Severity::kWarning : Severity::kError, name,
                      text, trace);
}

// --- Xnl::init --------------------------------------------------------------
/**
 * @brief Initialization (XNL_INIT).
 * @details Translation of XNL_INIT: version, settings, checks of the
 * spectral grid, configuration (Q_SETCONFIG, Q_CHKCONFIG), summary,
 * allocation and the interaction grids for the depths (Q_INIT, Q_CTRGRID).
 * See the file description for the changes from the Fortran code.
 * @param input The input.
 * @return The error code IERR, see the file description.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl XNL_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
// Kept as one function, as XNL_INIT, for the comparison with the Fortran code
// NOLINTNEXTLINE(readability-function-cognitive-complexity)
int Xnl::init(const InitInput &input) {
  // user defined settings and initializations (Q_SETVERSION: kVersion)
  config_.q_dstep = kDefaultDepthStep;
  stack_.clear();
  lastquadfile_ = "quad?????_bqf.nc";

  // physical quantities and settings
  q_grav_ = input.gravity;
  config_.qf_tail = input.tail_power;
  iq_type_ = input.iquad;
  config_.iq_prt = 0;
  config_.iq_log = 0;
  config_.iq_grid = input.grid_type;
  config_.iq_screen = 0;

  // check input
  if (iq_type_ < 1 || iq_type_ > 3) {
    return 1;
  }
  if (config_.iq_grid < 1 || config_.iq_grid > 3) {
    return 2;
  }
  // new in C++: the Fortran code accessed DIRD(2) and SIGMA(1) unchecked
  if (input.sigma.empty() || input.direction_deg.size() < 2U) {
    return kInitBadGrid;
  }

  // size of the spectral grid
  const std::span<const float> dird = input.direction_deg;
  config_.fqmin = input.sigma.front() / (2.0F * pi_);
  config_.fqmax = input.sigma.back() / (2.0F * pi_);
  config_.nkq = static_cast<int>(input.sigma.size());
  config_.naq = static_cast<int>(dird.size());

  // full circle or symmetric sector
  const float dstep = dird[1] - dird[0];
  const float dgap =
      kHalfCircleDeg -
      std::fabs(kHalfCircleDeg - std::fabs(dird[0] - dird.back()));
  if (config_.iq_grid == 1 || config_.iq_grid == 2) {
    if (std::fabs(dstep - dgap) < kCircleTolerance) {
      return kInitFullCircle;
    }
    if (std::fabs(dird[0] + dird.back()) > kSymmetryTolerance) {
      return kInitNotSymmetric;
    }
  }
  q_dird1_ = dird[0];
  q_dird2_ = dird.back();

  // configuration, from the file passed by the caller (backdoor)
  const int geometry_notices = set_config(input.iquad, input.config);
  if (iq_err_ != 0) {
    return kInitConfig;
  }

  // banner, written before Q_SETCONFIG without a test of PRINT. Changed
  // 2026-12-02: only for PRINT >= 1 (default: no output), and therefore
  // after the configuration, followed by the print line of Q_SETCONFIG
  if (config_.iq_prt >= 1) {
    print(Channel::kPrint, kBannerLine);
    print(Channel::kPrint, kVersion);
    print(Channel::kPrint,
          "Solution of Boltzmann integral using Webb/Resio/Tracy method");
    print(Channel::kPrint, kBannerLine);
    print(Channel::kPrint, list_directed({}));
    print(Channel::kPrint, "Initialisation");
    print(Channel::kPrint, list_directed({}));
    if (input.process >= 0) {
      print(
          Channel::kPrint,
          FortranLine().a("(MPI) processor number:").i(input.process, 5).str());
    }
  }
  for (int k = 0; k < geometry_notices; ++k) {
    print(Channel::kPrint, "Q_SETCONFIG: geometric scaling disabled");
  }
  check_config();
  if (iq_err_ != 0) {
    return kInitCheck;
  }

  // number of points on the locus as stored in the grid
  config_.klocus = compute_klocus(config_);
  summary();
  if (!allocate()) {
    return kInitMemory;
  }

  // interaction grid for each valid depth
  for (const float depth : input.depths) {
    config_.q_depth = depth;
    if (input.iquad == 1 || input.iquad == 2) {
      config_.q_depth = kMaxDepth;
    }
    if (config_.q_depth < kMinDepth) {
      error('w', "DEPTH", "Invalid depth");
      report_.add_message_line(FortranLine()
                                   .a("Incorrect depth & minimum:")
                                   .e(config_.q_depth, 12, 5)
                                   .f(kMinDepth, 10, 2)
                                   .str());
    } else {
      init_grid();
      static_cast<void>(control_grid(2));
      if (iq_err_ != 0) {
        return kInitGrid;
      }
    }
    if (input.iquad == 1 && !input.depths.empty()) {
      // changed 2026-12-02: only for PRINT >= 1 (was written always)
      if (config_.iq_prt >= 1) {
        print(Channel::kPrint,
              "XNL_INIT: For deep water only one grid suffices");
      }
      break;
    }
  }
  return 0;
}

// --- Xnl::compute -----------------------------------------------------------
/**
 * @brief Transfer and diagonal term (XNL_MAIN).
 * @details Translation of XNL_MAIN. See the file description for the notes
 * on IERR.
 * @param action Action density A(sigma, theta), sigma fastest.
 * @param sigma Radian frequencies.
 * @param direction Directions in radians.
 * @param depth Water depth in m.
 * @param iquad Method.
 * @param process Process number, printed (IPROC).
 * @param[out] transfer Transfer.
 * @param[out] diagonal Diagonal term.
 * @return The number of errors of the call (IERR = IQ_ERR).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl XNL_MAIN by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int Xnl::compute(const std::span<const float> action,
                 const std::span<const float> sigma,
                 const std::span<const float> direction, const float depth,
                 const int iquad, const int process,
                 const std::span<float> transfer,
                 const std::span<float> diagonal) {
  stack_.clear();
  const StackFrame frame(stack_, "xnl_main");

  if (config_.iq_prt >= 1) {
    print(Channel::kPrint, list_directed({}));
    print(Channel::kPrint,
          FortranLine()
              .a("XNL_MAIN: Input arguments: iquad depth iproc:")
              .i(iquad, 4)
              .f(depth, 16, 3)
              .i(process, 4)
              .str());
  }

  // initializations for error handling
  iq_err_ = 0;
  config_.q_depth = depth;
  if (iquad == 1 || iquad == 2) {
    config_.q_depth = kDeepWaterDepth;
  }

  // new in C++: the Fortran code assumed the spectral grid of XNL_INIT
  const std::size_t num_values = sigma.size() * direction.size();
  if (sigma.size() != static_cast<std::size_t>(config_.nkq) ||
      direction.size() != static_cast<std::size_t>(config_.naq) ||
      action.size() < num_values || transfer.size() < num_values ||
      diagonal.size() < num_values || a_.size() < num_values) {
    error('e', "GRID", "Spectral grid differs from XNL_INIT");
    return iq_err_;
  }
  const std::span<const float> spectrum = action.first(num_values);
  const std::span<float> xnl = transfer.first(num_values);
  const std::span<float> diag = diagonal.first(num_values);

  // possible bug (kept): IERR was undefined here for IQUAD outside 1 to 3
  int ierr = 0;
  if (config_.q_depth < kMinDepth) {
    std::ranges::fill(xnl, 0.0F);
    std::ranges::fill(diag, 0.0F); // 01/12/2026: DIAG was undefined
    error('w', "DEPTH", "Zero transfer returned");
    ierr = 1;
  } else if (iquad >= 1 && iquad <= 3) {
    std::ranges::copy(spectrum, a_.begin());
    // possible bug (kept): Q_XNL4V4 always returned IERR = 0, so that the
    // error 'wrtvv' ("Problem in Q_XNL4V4") of XNL_MAIN cannot occur
    compute_transfer(spectrum, sigma, depth, xnl, diag);
    // WAM depth scaling
    if (config_.iq_dscale == 1) {
      const float q_dfac = depth_scale(spectrum, sigma, direction, depth);
      for (float &value : xnl) {
        value = value * q_dfac;
      }
      if (config_.iq_prt >= 1) {
        print(Channel::kPrint, FortranLine()
                                   .a("XNL_MAIN depth scale factor:")
                                   .f(q_dfac, 7, 4)
                                   .str());
      }
    }
  }

  if (ierr == 0) {
    // check of the conservation laws (Q_CHKCONS)
    ConservationSums sums;
    {
      // possible bug (kept): the stack name is Q_CHKLAW instead of Q_CHKCONS
      const StackFrame chkcons(stack_, "q_chklaw");
      // possible bug (kept): the loops run over NKQ and NAQ, not over NK
      // and NDIR (equal here)
      const ConservationGrid grid{
          .num_wavenumbers = config_.nkq,
          .num_directions = config_.naq,
          .direction_step = grid_.q_delta,
          .wavenumber_step = q_dk_,
          .wavenumber = q_k_,
          .frequency = q_sig_,
          .direction = q_a_,
      };
      sums = compute_q_chkcons(xnl, sigma.size(), grid);
    }
    if (config_.iq_prt >= 1) {
      print(Channel::kPrint, "XNL_MAIN: Conservation checks");
      print(Channel::kPrint, FortranLine()
                                 .a("XNL_MAIN: E/A/MOMX/MOMY:")
                                 .e(sums.energy, 13, 5)
                                 .e(sums.action, 13, 5)
                                 .e(sums.momentum_x, 13, 5)
                                 .e(sums.momentum_y, 13, 5)
                                 .str());
    }
  }

  // possible bug (kept): IERR = 1 of a depth below Q_MINDEPTH is overwritten
  ierr = iq_err_;

  if (config_.iq_log >= 1) {
    print(Channel::kLog, list_directed({}));
    print(
        Channel::kLog,
        FortranLine().a("XNL_MAIN: Number of warnings:").i(iq_warn_, 4).str());
    print(Channel::kLog,
          FortranLine().a("XNL_MAIN: Number of errors  :").i(iq_err_, 4).str());
  }
  return ierr;
}

// --- Xnl::compute_transfer --------------------------------------------------
/**
 * @brief Grid selection and transfer (Q_XNL4V4).
 * @details Translation of Q_XNL4V4: the interaction grid is selected,
 * computed or read (Q_INIT and Q_CTRGRID, or Q_SEARCHGRID), and the transfer
 * is computed by the kernel (compute_q_xnl4v4, xnl4v5_kernel.h). The errors
 * are counted in IQ_ERR (the former IERR of Q_XNL4V4 was always 0).
 * @param action Action density.
 * @param sigma Radian frequencies.
 * @param depth Water depth.
 * @param[out] transfer Transfer.
 * @param[out] diagonal Diagonal term.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_XNL4V4 by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::compute_transfer(const std::span<const float> action,
                           const std::span<const float> sigma,
                           const float depth, const std::span<float> transfer,
                           const std::span<float> diagonal) {
  const StackFrame frame(stack_, "q_xnl4v4");
  std::ranges::fill(diagonal, 0.0F);

  config_.q_depth = iq_type_ == 3 ? depth : kMaxDepth;

  if (config_.iq_screen >= 1) {
    print(Channel::kScreen, "Q_XNL4V4: Checking interaction grid ");
  }

  if (config_.iq_search == 0 || iq_type_ != 3) {
    init_grid();
    const int igrid = control_grid(2);
    if (iq_err_ != 0) {
      return;
    }
    if (igrid != 0) {
      error('e', "NOGRID", "No proper grid exists");
      return;
    }
    if (config_.iq_make == 3) {
      error('e', "MAKEGRID", "Only computation of grid");
      return;
    }
    q_scale_ = 1.0F;
  } else {
    // search the nearest valid grid (IQ_SEARCH = 1 and IQ_TYPE = 3).
    // Possible bug (kept, not tested): Q_INIT is not called, so that the
    // wavenumbers are those of the last call of Q_INIT
    const int igrid = search_grid(depth);
    if (igrid != 0) {
      error('e', "NOGRID", "No proper grid exists");
      return;
    }
    if (iq_err_ != 0) {
      return;
    }
  }

  // conversion of the spectrum, loop over all (k1,k3) and conversion of the
  // transfer in C++ (xnl4v5_kernel.cpp)
  const QuadDimensions &dims = quad_.dimensions();
  const QuadArrays quad = quad_.views();
  const WavenumberGrid grid{
      .wavenumber = q_k_,
      .wavenumber_step = q_dk_,
      .filter_power = q_kpow_,
      .direction_deg = q_ad_,
      .direction_step = grid_.q_delta,
      .direction_step_deg = grid_.q_deltad,
      .wavenumber_factor = grid_.q_kfac,
  };
  const InteractionGrid interactions{
      .num_k_entries = static_cast<std::size_t>(dims.mkq),
      .num_a_entries = static_cast<std::size_t>(dims.maq),
      .num_locus_points = static_cast<std::size_t>(dims.klocus),
      .num_points = quad.num_points,
      .k2_index = quad.k2_index,
      .a2_index = quad.a2_index,
      .k4_index = quad.k4_index,
      .a4_index = quad.a4_index,
      .k2_weight1 = quad.k2_weight1,
      .k2_weight2 = quad.k2_weight2,
      .k2_weight3 = quad.k2_weight3,
      .k2_weight4 = quad.k2_weight4,
      .k4_weight1 = quad.k4_weight1,
      .k4_weight2 = quad.k4_weight2,
      .k4_weight3 = quad.k4_weight3,
      .k4_weight4 = quad.k4_weight4,
      .locus_factor = quad.locus_factor,
  };
  const KernelSettings settings{
      .use_filter = config_.iq_filt,
      .use_symmetry = config_.iq_sym,
      .grid_type = config_.iq_grid,
      .geometric_grid = config_.iq_geom,
      .first_direction = grid_.iaq1,
      .last_direction = grid_.iaq2,
      .reference_direction = grid_.iaref,
      .max_direction_entry = grid_.iamax,
      .filter_fraction = config_.qf_frac,
      .filter_max_direction = config_.qf_dmax,
      .filter_max_k_ratio = config_.qf_krat,
      .grid_scale = q_scale_,
  };
  const KernelStatus status = compute_q_xnl4v4(
      action, sigma.first(static_cast<std::size_t>(config_.nkq)),
      static_cast<std::size_t>(config_.naq), config_.q_depth, q_grav_, grid,
      interactions, settings, transfer, diagonal);
  if (status != KernelStatus::kSuccess) {
    // locus address error, reported as before by Q_GETLOCUS (Q_T13V4)
    const StackFrame t13v4(stack_, "q_t13v4");
    const StackFrame getlocus(stack_, "q_getlocus");
    error('e', "MEMORY", "Incorrect addres");
    return;
  }

  if (config_.iq_screen >= 2) {
    print(Channel::kScreen, "Q_XNL4V4: Main computation ended");
  }
}

// --- Xnl::depth_scale -------------------------------------------------------
/**
 * @brief WAM depth scale factor (Q_DSCALE, computed by compute_q_dscale of
 * xnl4v5_main.h).
 * @param action Action density.
 * @param sigma Radian frequencies.
 * @param direction Directions in radians.
 * @param depth Water depth.
 * @return The scale factor.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_DSCALE by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
float Xnl::depth_scale(const std::span<const float> action,
                       const std::span<const float> sigma,
                       const std::span<const float> direction,
                       const float depth) {
  const StackFrame frame(stack_, "q_dscale");
  return compute_q_dscale(action.first(sigma.size() * direction.size()), sigma,
                          direction, depth, q_grav_);
}

// --- Xnl::set_config --------------------------------------------------------
/**
 * @brief Default settings for IQUAD and the configuration file
 * (Q_SETCONFIG).
 * @details Translation of Q_SETCONFIG. The configuration file is read by the
 * caller; its entries are converted to upper case (Z_UPPER) and applied
 * (apply_config_entry, xnl4v5_config.h). The log lines with the unit number
 * of the file ("connected to", "disconnected from") are removed. In WAVEWATCH
 * III, the keys are read into CHARACTER(LEN=10) by INSNL2, as before. The
 * print line "geometric scaling disabled" (GEOM = 1 with PRINT >= 1 at that
 * entry) is written by Xnl::init after the banner, which is now written after
 * the configuration; the screen line is written here.
 * @param iquad Method.
 * @param file Configuration file.
 * @return Number of print lines "geometric scaling disabled" to be written
 * (one for each such entry).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SETCONFIG by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int Xnl::set_config(const int iquad, const ConfigFile &file) {
  const StackFrame frame(stack_, "q_setconfig");
  int notices = 0;

  // default settings and settings depending on IQUAD
  if (!apply_default_settings(iquad, config_)) {
    if (config_.iq_screen > 0) {
      print(Channel::kScreen,
            FortranLine().a("Q_SETCONFIG: iquad=").i(iquad, 4).str());
    }
    error('e', "IQUAD",
          "No valid value of iquad has been given, default settings");
    report_.add_message_line(
        FortranLine().a("Q_SETCONFIG: Value of IQUAD:").i(iquad, 4).str());
    return 0;
  }

  // entries of the configuration file override the settings
  if (file.found) {
    if (config_.iq_log >= 1) {
      print(Channel::kLog, list_directed({}));
      print(Channel::kLog,
            "Q_SETCONFIG: Configuration file xnl4v5.cfg has been found");
    }
    for (const ConfigEntry &entry : file.entries) {
      const std::string key = upper_case(entry.key);
      if (apply_config_entry(key, entry.value, config_) ==
          ConfigNotice::kGeometricScalingDisabled) {
        if (config_.iq_screen > 0) {
          print(Channel::kScreen, "Q_SETCONFIG: geometric scaling disabled");
        }
        // print line written by Xnl::init after the banner
        if (config_.iq_prt >= 1) {
          ++notices;
        }
      }
    }
  } else if (config_.iq_log >= 1) {
    print(Channel::kLog, list_directed({}));
    print(Channel::kLog,
          "Q_SETCONFIG: Configuration file xnl4v5.CFG has not been found");
  }
  return notices;
}

// --- Xnl::check_config ------------------------------------------------------
/**
 * @brief Check of the settings (Q_CHKCONFIG).
 * @details The checks are done by check_config (xnl4v5_config.h); each
 * message is reported as an error CONFIG, with its extra line.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_CHKCONFIG by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::check_config() {
  const StackFrame frame(stack_, "Q_CHKCONFIG");
  std::vector<ConfigMessage> messages;
  try {
    messages = xnl4v5::check_config(config_);
  } catch (...) {
    error('e', "MEMORY", "Q_CHKCONFIG: allocation failed");
    return;
  }
  for (const ConfigMessage &message : messages) {
    error('e', message.name, message.text);
    if (message.extra_kind == ExtraLine::kValues) {
      // format (1x,a,2i4) with the values given
      FortranLine line;
      line.x(1).a(trim_trailing(message.extra));
      for (int k = 0; k < message.num_values; ++k) {
        line.i(message.values.at(static_cast<std::size_t>(k)), 4);
      }
      report_.add_message_line(line.str());
    } else if (message.extra_kind == ExtraLine::kText) {
      report_.add_message_line(message.extra);
    }
  }
}

// --- Xnl::allocate ----------------------------------------------------------
/**
 * @brief Allocation of the arrays (Q_ALLOCATE).
 * @details The QUAD arrays are allocated in QuadStorage (QUAD_NLOC set to
 * -1, other values to zero). The arrays DT13, NSPEC and NK1D of the Fortran
 * code were never used and are not allocated.
 * @return False if the arrays cannot be allocated (error MEMORY).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_ALLOCATE by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
bool Xnl::allocate() {
  const StackFrame frame(stack_, "q_allocate");
  mlocus_ =
      static_cast<int>(kMlocusFactor * static_cast<float>(config_.nlocus0));
  const auto nkq = static_cast<std::size_t>(config_.nkq);
  const auto naq = static_cast<std::size_t>(config_.naq);
  try {
    q_sk_.assign(nkq + 1U, 0.0F);
    quad_.allocate(compute_quad_dimensions(config_.nkq, config_.naq,
                                           config_.iq_geom, config_.klocus));
  } catch (...) {
    error('e', "MEMORY", "Q_ALLOCATE: allocation of QUAD arrays failed");
    return false;
  }
  const QuadDimensions &dims = quad_.dimensions();
  if (config_.iq_log >= 1) {
    print(Channel::kLog, FortranLine()
                             .a("Q_ALLOCATE:  mkq maq mlocus klocus:")
                             .i(dims.mkq, 4)
                             .i(dims.maq, 4)
                             .i(mlocus_, 4)
                             .i(config_.klocus, 4)
                             .str());
  }
  try {
    for (std::vector<float> *array :
         {&q_k_, &q_dk_, &q_kpow_, &q_f_, &q_df_, &q_sig_, &q_dsig_, &q_cg_}) {
      array->assign(nkq, 0.0F);
    }
    q_a_.assign(naq, 0.0F);
    q_ad_.assign(naq, 0.0F);
    a_.assign(nkq * naq, 0.0F);
  } catch (...) {
    // new in C++: the Fortran ALLOCATE stopped the program
    error('e', "MEMORY", "Q_ALLOCATE: allocation of arrays failed");
    return false;
  }
  if (config_.iq_log >= 1) {
    print(Channel::kLog, "Q_ALLOCATE: size of arrays");
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: mkq  :").i(dims.mkq, 4).str());
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: maq  :").i(dims.maq, 4).str());
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: nkq  :").i(config_.nkq, 4).str());
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: naq  :").i(config_.naq, 4).str());
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: mlocus:").i(mlocus_, 4).str());
    print(Channel::kLog,
          FortranLine().a("Q_ALLOCATE: klocus:").i(config_.klocus, 4).str());
  }
  return true;
}

// --- Xnl::summary -----------------------------------------------------------
/**
 * @brief Summary of the settings in the print output (Q_SUMMARY).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SUMMARY by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::summary() {
  const StackFrame frame(stack_, "q_summary");
  if (config_.iq_prt <= 0) {
    return;
  }
  const XnlConfig &c = config_;
  const auto line = [this](const std::string_view text) {
    print(Channel::kPrint, text);
  };
  const auto blank = [this] { print(Channel::kPrint, list_directed({})); };
  const auto choice = [&line](const bool condition,
                              const std::string_view text) {
    if (condition) {
      line(text);
    }
  };

  blank();
  line("Summary of settings for QUAD computation");
  line(kSummaryLine);
  line(FortranLine().a("Number of wave numbers          :").i(c.nkq, 4).str());
  line(FortranLine().a("Number of directions            :").i(c.naq, 4).str());
  line(FortranLine()
           .a("Minimum frequency (Hz)          :")
           .f(c.fqmin, 10, 5)
           .str());
  line(FortranLine()
           .a("Maximum frequency (Hz)          :")
           .f(c.fqmax, 10, 5)
           .str());
  line(FortranLine()
           .a("Water depth (m)                 :")
           .f(c.q_depth, 10, 2)
           .str());
  line(FortranLine()
           .a("Preferred number of locus points:")
           .i(c.nlocus0, 4)
           .str());

  blank();
  line(FortranLine().a("Gravitational acceleration:").f(q_grav_, 10, 3).str());

  blank();
  choice(iq_type_ == 1, "IQUAD = 1: Deep water");
  choice(iq_type_ == 2, "IQUAD = 2: Deep water & WAM depth scaling");
  choice(iq_type_ == 3, "IQUAD = 3: Direct finite depth calculation");
  blank();

  line(FortranLine()
           .a("Step size in m of BQF coding:")
           .f(c.q_dstep, 5, 2)
           .str());
  blank();

  choice(c.iq_grid == 1, "Symmetric sector grid");
  choice(c.iq_grid == 2, "Non-symmetric sector grid");
  choice(c.iq_grid == 3, "Non-symmetric full circle grid");

  blank();
  choice(c.iq_compact == 0, "No compacting of data along locus");
  choice(c.iq_compact == 1,
         "Compact data along locus by eliminating zero contributions");

  blank();
  choice(c.iq_dscale == 0, "No WAM depth scaling");
  choice(c.iq_dscale == 1, "WAM depth scaling of transfer");

  blank();
  choice(c.iq_screen == 0, "No output to screen");
  choice(c.iq_screen >= 1, "Intermediate output to screen");
  choice(c.iq_screen >= 2,
         "Intermediate output to screen + subroutine tracing");
  blank();

  blank();
  choice(c.iq_search == 0, "No search is carried out for nearest QUAD grid");
  choice(c.iq_search == 1, "A search is carried out for nearest QUAD grid");

  blank();
  choice(c.iq_gauleg == 0, "Rectangular integration");
  if (c.iq_gauleg > 0) {
    line(FortranLine()
             .a("Gauss-Legendre integration with N=")
             .i(c.iq_gauleg, 4)
             .str());
  }

  blank();
  choice(c.iq_cple == 1, "Deep water coupling coefficient of Webb");
  choice(c.iq_cple == 2, "Finite depth coupling coefficient of H&H");
  choice(c.iq_cple == 3, "Finite depth coupling coefficient of Gorman");
  choice(c.iq_cple == 4, "Deep water coefficient of Zakharov");
  choice(c.iq_cple == 5, "Finite depth coefficient of Zakharov");

  blank();
  choice(c.iq_disp == 1, "Deep water dispersion relation");
  choice(c.iq_disp == 2, "Finite depth linear dispersion relation");
  choice(c.iq_disp == 3, "Non linear finite depth dispersion");

  blank();
  choice(c.iq_filt == 0, "Filtering of quadruplets off");
  if (c.iq_filt == 1) {
    line("Filtering of quadruplets on");
    blank();
    line(FortranLine()
             .a("Maximum ratio of k1 and k3        :")
             .f(c.qf_krat, 8, 2)
             .str());
    line(FortranLine()
             .a("Maximum directional difference    :")
             .f(c.qf_dmax, 8, 2)
             .str());
    line(FortranLine()
             .a("Fraction of maximum energy density:")
             .e(c.qf_frac, 12, 3)
             .str());
  }

  blank();
  choice(c.iq_locus == 1, "Compute locus with polar method with fixed k-step");
  choice(c.iq_locus == 2,
         "Compute locus with polar method using adaptive k-step");
  choice(c.iq_locus == 3,
         "Compute locus with polar method using geometric k-step");

  blank();
  choice(c.iq_sym == 0, "Handling of symmetries disabled");
  choice(c.iq_sym == 1, "Handling of symmetries enabled");

  blank();
  choice(c.iq_make == 1, "Make quadruplet grid when necessary");
  choice(c.iq_make == 2, "Always make quadruplet grid");
  choice(c.iq_make == 3, "Stop after generation of quadruplet grid");

  blank();
  line("Apply bi-linear interpotion to retrieve action density");

  blank();
  choice(c.iq_lump == 0, "Lumping of coefficients along locus disabled");
  choice(c.iq_lump > 0, "Lumping of coefficients along locus enabled");

  blank();
  choice(c.iq_mod == 0,
         "?X? Spacing of point along locus as initially computed");
  choice(c.iq_mod == 1, "Equidistant spacing of points along locus");

  blank();
  blank();
  line(
      FortranLine().a("Level of printed output        :").i(c.iq_prt, 4).str());
  line(
      FortranLine().a("Level of logging output        :").i(c.iq_log, 4).str());
  line(kSummaryEnd);
}

} // namespace xnl4v5
