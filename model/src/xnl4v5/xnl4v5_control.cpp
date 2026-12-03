/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_control.cpp
 * @brief Implementation of the control of the spectral and interaction grids
 * of the Xnl library for the WRT (exact) nonlinear four-wave interactions.
 * @details Translation of Q_INIT, Q_CTRGRID, Q_SEARCHGRID, Q_MAKEGRID and
 * XNL_GRID_HEADER_GET of mod_xnl4v5.f90 (Xnl library by G. Ph. van Vledder),
 * members of the class Xnl (xnl4v5.h). The computations are done by
 * compute_q_init (xnl4v5_init.h) and compute_q_makegrid (xnl4v5_grid.h), the
 * grid files are checked, read and written by xnl4v5_io.h. The comments with
 * the Fortran names allow a line by line comparison with the Fortran code.
 *
 * Changes from the Fortran code: the explanation (REASON) of the status of a
 * grid file is limited to 160 characters, as CHARACTER(LEN=160) REASON; an
 * exception in the grid file routines gives the status unreadable with the
 * reason "exception", as the former C interface of the grid files.
 *
 * Kept as in the WW3 code (please review, not tested): for an invalid IQ_DISP,
 * Q_CTRGRID returned an undefined IGRID after the error DISPER; it is 0 here.
 * IQ_DISP is checked in Q_CHKCONFIG, so that this is not reached.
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
 * @author Code Heritage: Translated from mod_xnl4v5.f90 (Q_INIT, Q_CTRGRID,
 * Q_SEARCHGRID, Q_MAKEGRID, XNL_GRID_HEADER_GET) of the Xnl library by G.
 * Ph. van Vledder, as included in WAVEWATCH III (WW3) for the NL2 source
 * term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

// Local
#include "xnl4v5.h"
#include "xnl4v5_format.h"
#include "xnl4v5_grid.h"

// System
#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <string>
#include <string_view>

namespace xnl4v5 {

namespace {

/// Length of the explanation of a grid file status (REASON of Q_CTRGRID).
constexpr std::size_t kReasonLength = 160;
/// Largest coded depth in the name of a grid file.
constexpr int kMaxCodedDepth = 99999;
/// Factor of the coded depth (decimeters).
constexpr float kDepthCodeFactor = 10.0F;
/// Rounding offset of the coded depth.
constexpr float kHalf = 0.5F;
/// Accuracy of the depths of the grid search (EPS of Q_SEARCHGRID).
constexpr float kSearchEps = 0.0001F;
/// Name of the grid file after an error in the grid generation.
constexpr std::string_view kErrorGridName = "quad_err__bqf.nc";
/// Name of the grid file for deep water.
constexpr std::string_view kDeepGridName = "quad99999_bqf.nc";
/// Number of the interpolations of Q_MODIFY (Z_INTP1).
constexpr std::size_t kNumIntp = 7;
/// Names of the interpolated arrays of Q_MODIFY (INTP_NAME, trimmed).
constexpr std::array<std::string_view, kNumIntp> kIntpName{
    "x_loc", "y_loc", "x_loc", "y_loc", "s_loc", "jac_loc", "cp_loc",
};
/// Percent.
constexpr float kPercent = 100.0F;

// --- limited_reason ---------------------------------------------------------
/**
 * @brief Explanation of a grid file status, as CHARACTER(LEN=160).
 * @param reason The explanation.
 * @return The explanation, at most 160 characters, without trailing blanks.
 */
std::string_view limited_reason(const std::string &reason) noexcept {
  return trim_trailing(std::string_view(reason).substr(0, kReasonLength));
}

} // namespace

// --- Xnl::grid_header -------------------------------------------------------
/**
 * @brief Settings of the interaction grid for the grid files
 * (XNL_GRID_HEADER_GET).
 * @param depth Depth of the grid.
 * @return The header.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
XnlGridHeader Xnl::grid_header(const float depth) const noexcept {
  const QuadDimensions &dims = quad_.dimensions();
  return XnlGridHeader{
      .nkq = config_.nkq,
      .naq = config_.naq,
      .nlocus0 = config_.nlocus0,
      .klocus = dims.klocus,
      .mkq = dims.mkq,
      .maq = dims.maq,
      .iq_grid = config_.iq_grid,
      .iq_geom = config_.iq_geom,
      .iq_disp = config_.iq_disp,
      .iq_cple = config_.iq_cple,
      .iq_locus = config_.iq_locus,
      .iq_lump = config_.iq_lump,
      .iq_gauleg = config_.iq_gauleg,
      .iq_mod = config_.iq_mod,
      .iq_compact = config_.iq_compact,
      .iq_sym = config_.iq_sym,
      .depth = depth,
      .q_grav = q_grav_,
      .qk_tail = grid_.qk_tail,
  };
}

// --- Xnl::grid_spectrum -----------------------------------------------------
/**
 * @brief Spectral grid stored in the grid files (Q_SIG, Q_AD).
 * @return The spectrum.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
GridSpectrum Xnl::grid_spectrum() const noexcept {
  return GridSpectrum{.sigma = q_sig_, .direction_deg = q_ad_};
}

// --- Xnl::init_grid ---------------------------------------------------------
/**
 * @brief Spectral grid for the current depth (Q_INIT).
 * @details The grid is computed by compute_q_init (xnl4v5_init.h), with the
 * directional step of the previous call (see the note on Q_ANG2 there); the
 * print output is as in Q_INIT.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::init_grid() {
  const StackFrame frame(stack_, "q_init");

  const XnlInitSettings settings{
      .nkq = config_.nkq,
      .naq = config_.naq,
      .iq_grid = config_.iq_grid,
      .qf_tail = config_.qf_tail,
      .fqmin = config_.fqmin,
      .fqmax = config_.fqmax,
      .q_depth = config_.q_depth,
      .q_grav = q_grav_,
      .q_dird1 = q_dird1_,
      .q_dird2 = q_dird2_,
      .pi = pi_,
      .dera = dera_,
      .q_delta_in = grid_.q_delta,
  };
  const InitArrays arrays{
      .frequency = q_f_,
      .radian_frequency = q_sig_,
      .wavenumber = q_k_,
      .filter_power = q_kpow_,
      .group_velocity = q_cg_,
      .step_above = q_sk_,
      .frequency_step = q_df_,
      .radian_frequency_step = q_dsig_,
      .wavenumber_step = q_dk_,
      .direction_deg = q_ad_,
      .direction = q_a_,
  };
  grid_ = compute_q_init(settings, arrays);
  config_.q_sector = grid_.q_sector;

  // print output, as before
  const int prt = config_.iq_prt;
  const auto line = [this](const std::string_view text) {
    print(Channel::kPrint, text);
  };
  const auto blank = [this] { print(Channel::kPrint, list_directed({})); };
  if (prt >= 2) {
    blank();
    line(
        FortranLine().a("Q_INIT:  E(f)_tail: ").f(config_.qf_tail, 6, 1).str());
    line(FortranLine().a("Q_INIT:  N(k)_tail: ").f(grid_.qk_tail, 6, 1).str());
  }
  if (prt >= 2) {
    blank();
    line("Basic wave numbers, frequencies");
    for (std::size_t ikq = 0; ikq < q_k_.size(); ++ikq) {
      line(FortranLine()
               .a("Q_INIT: ikq f sigma k k^p:")
               .i(static_cast<int>(ikq) + 1, 4)
               .f(q_f_[ikq], 10, 5)
               .f(q_sig_[ikq], 10, 5)
               .f(q_k_[ikq], 10, 5)
               .e(q_kpow_[ikq], 12, 4)
               .str());
    }
    blank();
    line("Extended wave numbers and spacing");
  }
  if (prt >= 2) {
    blank();
    line("Q_INIT: Additional information");
    line(FortranLine().a("Q_depth (m):").f(config_.q_depth, 8, 1).str());
    line(FortranLine().a("Number of frequencies:").i(config_.nkq, 3).str());
    line(FortranLine()
             .a("Geometric f-spacing factor:")
             .f(grid_.q_ffac, 8, 4)
             .str());
    line(FortranLine()
             .a("Geometric k-spacing factor:")
             .f(grid_.q_kfac, 8, 4)
             .str());
    line(FortranLine()
             .a("fmin fmax (Hz):")
             .f(config_.fqmin, 8, 3)
             .f(config_.fqmax, 8, 3)
             .str());
    line(FortranLine()
             .a("kmin kmax (Hz):")
             .f(grid_.kqmin, 8, 3)
             .f(grid_.kqmax, 8, 3)
             .str());
    blank();
    line(list_directed({
        "     i      f         df       sig      dsig       k "
        "        dk         cg",
    }));
    for (std::size_t ikq = 0; ikq < q_k_.size(); ++ikq) {
      line(FortranLine()
               .x(1)
               .i(static_cast<int>(ikq) + 1, 4)
               .f(q_f_[ikq], 10, 4)
               .f(q_df_[ikq], 10, 4)
               .f(q_sig_[ikq], 10, 4)
               .f(q_dsig_[ikq], 10, 4)
               .f(q_k_[ikq], 10, 4)
               .f(q_dk_[ikq], 10, 4)
               .f(q_cg_[ikq], 10, 4)
               .str());
    }
  }
  if (prt >= 2) {
    line(FortranLine()
             .a("Q_INIT: Index of first direction for reference:")
             .i(grid_.iaref, 4)
             .str());
  }
  if (prt >= 2) {
    line(FortranLine()
             .a("Q_INIT: Range of indices for loop over directions:")
             .i(grid_.iaq1, 4)
             .i(grid_.iaq2, 4)
             .str());
  }
  if ((config_.iq_grid == 1 || config_.iq_grid == 2) && prt > 0) {
    line("Q_INIT: take care of q_dird1 and check if sector is OK");
  }
  if (prt >= 2) {
    line(FortranLine()
             .a("Q_INIT: d(1),d(n),dsector:")
             .f(q_dird1_, 10, 3)
             .f(q_dird2_, 10, 3)
             .f(config_.q_sector, 10, 3)
             .str());
    line(FortranLine()
             .a("Q_INIT: Angular step     :")
             .f(grid_.q_deltad, 6, 2)
             .a(" degrees")
             .str());
    line(FortranLine()
             .a("Q_INIT: ang1 ang2 nang   :")
             .f(grid_.q_ang1, 8, 2)
             .f(grid_.q_ang2, 8, 2)
             .i(config_.naq, 4)
             .a(" degrees")
             .str());
    line(FortranLine().a("Q_INIT: #Angles on circle:").i(grid_.ncirc, 4).str());
    blank();
    for (std::size_t iaq = 0; iaq < q_a_.size(); ++iaq) {
      line(FortranLine()
               .a("Q_INIT: iaq q_a q_ad:")
               .i(static_cast<int>(iaq) + 1, 4)
               .f(q_a_[iaq], 10, 4)
               .f(q_ad_[iaq], 10, 2)
               .str());
      if (iaq + 1U == q_a_.size()) {
        blank();
      }
    }
  }
}

// --- Xnl::control_grid ------------------------------------------------------
/**
 * @brief Check, read or computation of the interaction grid (Q_CTRGRID).
 * @details Translation of Q_CTRGRID: name of the grid file for the depth,
 * check of the file (all settings, spectral grid and depth), and for task 2
 * reading of a valid file or computation of a new grid (Q_MAKEGRID), as set
 * by IQ_MAKE. The grid of the last file read or computed is kept in memory.
 * @param task 1 check the grid file only, 2 also read or compute the grid.
 * @return Status IGRID: 0 grid available, 1 missing, 2 other settings, 3
 * unreadable.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_CTRGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
// Kept as one function, as Q_CTRGRID, for the comparison with the Fortran code
// NOLINTNEXTLINE(readability-function-cognitive-complexity)
int Xnl::control_grid(const int task) {
  const StackFrame frame(stack_, "q_ctrgrid");
  const XnlConfig &c = config_;
  int igrid = 0;
  const float q_depth_saved = config_.q_depth;

  if (c.iq_prt >= 2) {
    print(Channel::kPrint, FortranLine()
                               .a("Q_CTRGRID: naq nkq nlocus0:")
                               .i(c.naq, 5)
                               .i(c.nkq, 5)
                               .i(c.nlocus0, 5)
                               .str());
    print(Channel::kPrint, FortranLine()
                               .a("Q_CTRGRID: iq_grid,iq_geom,iq_disp:")
                               .i(c.iq_grid, 3)
                               .i(c.iq_geom, 3)
                               .i(c.iq_disp, 3)
                               .str());
    print(Channel::kPrint, FortranLine()
                               .a("Q_CTRGRID: iq_cple,iq_locus,iq_interp:")
                               .i(c.iq_cple, 3)
                               .i(c.iq_locus, 3)
                               .i(1, 3)
                               .str());
  }

  // name of the grid file
  float s_depth = 0.0F;
  if (c.iq_disp == 1) {
    bqname_ = kDeepGridName;
    s_depth = kMaxDepth;
  } else if (c.iq_disp == 2) {
    // code for the actual depth
    const int idep = static_cast<int>((c.q_depth / c.q_dstep) + kHalf);
    int jdep = idep * static_cast<int>(kDepthCodeFactor * c.q_dstep);
    jdep = std::max(1, jdep);
    jdep = std::min(kMaxCodedDepth, jdep);
    s_depth = static_cast<float>(idep) * c.q_dstep;
    const int code =
        std::min(static_cast<int>(kMaxDepth * kDepthCodeFactor), jdep);
    bqname_ = "quad" + format_int(code, 5, 5) + "_bqf.nc";
  } else {
    error('e', "DISPER", "Incorrect value for IQ_DISP");
    report_.add_message_line(FortranLine().a("IQ_DISP=").i(c.iq_disp, 4).str());
    return igrid;
  }

  // skip the check if the grid of this file is in memory
  if (lastquadfile_ == bqname_) {
    if (c.iq_screen > 0) {
      print(Channel::kScreen, FortranLine()
                                  .a("Q_CTRGRID: Rereading of bqfile skipped: ")
                                  .a(lastquadfile_)
                                  .str());
    }
    return 0;
  }
  if (c.iq_prt >= 2) {
    print(Channel::kPrint,
          FortranLine().a("Q_CTRGRID: Name of grid file:").a(bqname_).str());
  }

  // check of the grid file (xnl4v5_io.cpp)
  const XnlGridHeader header = grid_header(s_depth);
  GridFileResult check;
  try {
    check = check_grid_file(bqname_, header, grid_spectrum());
  } catch (...) {
    check = GridFileResult{
        .status = GridFileStatus::kUnreadable,
        .reason = "exception",
    };
  }
  int istat = static_cast<int>(check.status);
  if (task == 2 && c.iq_make == 2) {
    istat = static_cast<int>(GridFileStatus::kMissing);
  }
  const std::string_view check_reason = limited_reason(check.reason);
  switch (istat) {
  case static_cast<int>(GridFileStatus::kValid):
    if (c.iq_prt >= 2) {
      print(Channel::kPrint, FortranLine()
                                 .a("Q_CTRGRID: Valid grid file detected: ")
                                 .a(bqname_)
                                 .str());
    }
    lq_grid_ = false;
    igrid = 0;
    break;
  case static_cast<int>(GridFileStatus::kMismatch):
    if (c.iq_prt >= 2) {
      print(Channel::kPrint, FortranLine()
                                 .a("Q_CTRGRID: Settings of grid file differ: ")
                                 .a(check_reason)
                                 .str());
      print(Channel::kPrint, "Q_CTRGRID: A new grid will be generated");
    }
    lq_grid_ = true;
    igrid = 2;
    break;
  case static_cast<int>(GridFileStatus::kUnreadable):
    error('w', "READBQF", "Read error in grid file " + bqname_);
    report_.add_message_line(check_reason);
    report_.add_message_line("A new grid file will be generated");
    lq_grid_ = true;
    igrid = 3;
    break;
  default:
    lq_grid_ = true;
    igrid = 1;
    break;
  }
  if (task == 1) {
    return igrid;
  }

  // read a valid grid file; a read error leads to a new grid
  if (!lq_grid_ && c.iq_make != 2 && c.iq_make != 3) {
    if (c.iq_screen >= 1) {
      print(Channel::kScreen, FortranLine()
                                  .a("Q_CTRGRID: Reading existing grid: ")
                                  .a(bqname_)
                                  .str());
    }
    if (c.iq_prt >= 1) {
      print(Channel::kPrint, FortranLine()
                                 .a("Q_CTRGRID: Existing grid will be read:")
                                 .a(bqname_)
                                 .str());
    }
    if (c.iq_log >= 1) {
      print(Channel::kLog, FortranLine()
                               .a("Q_CTRGRID: Existing grid will be read:")
                               .a(bqname_)
                               .str());
    }
    GridFileResult read;
    try {
      read = read_grid_file(bqname_, header, grid_spectrum(), quad_.views());
    } catch (...) {
      read = GridFileResult{
          .status = GridFileStatus::kUnreadable,
          .reason = "exception",
      };
    }
    if (read.status == GridFileStatus::kValid) {
      lastquadfile_ = bqname_;
    } else {
      error('w', "READBQF", "Read error in grid file " + bqname_);
      report_.add_message_line(limited_reason(read.reason));
      report_.add_message_line("A new grid file will be generated");
      lq_grid_ = true;
    }
  }

  // new grid if needed (LQ_GRID), or always (IQ_MAKE = 2, 3)
  if (lq_grid_ || c.iq_make == 2 || c.iq_make == 3) {
    if (c.iq_log >= 1) {
      print(Channel::kLog, list_directed({}));
      print(Channel::kLog, "Q_CTRGRID: New grid will be generated");
      print(Channel::kLog,
            FortranLine().a("Q_CTRGRID: Name of grid file:").a(bqname_).str());
    }
    if (c.iq_screen >= 1) {
      print(Channel::kScreen,
            FortranLine()
                .a("Q_CTRGRID: Generating wave number grid for quadruplet "
                   "interactions: ")
                .a(bqname_)
                .str());
    }
    config_.q_depth = s_depth;
    make_grid();
    config_.q_depth = q_depth_saved;
    if (iq_err_ != 0) {
      lastquadfile_ = kErrorGridName;
      return igrid;
    }
    igrid = 0;
    if (c.iq_screen >= 1) {
      print(Channel::kScreen,
            "Q_CTRGRID: Grid generation completed succesfully");
    }
  }
  return igrid;
}

// --- Xnl::search_grid -------------------------------------------------------
/**
 * @brief Search for the nearest valid grid (Q_SEARCHGRID).
 * @details Translation of Q_SEARCHGRID, including the bug fix of
 * 2026-12-02 (depth and scale factor for the grid of the target depth, see
 * xnl4v5_kernel.h): if no grid exists for the target depth, the grids are
 * searched downwards and upwards in steps of 0.1 m, the nearest is read, and
 * the transfer is scaled with the ratio of the WAM depth scale factors.
 * @param depth Target depth.
 * @return Status IGRID (as control_grid).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SEARCHGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int Xnl::search_grid(const float depth) {
  const StackFrame frame(stack_, "q_searchgrid");

  // bug fixed (02/12/2026): target depth saved before the first test
  const float s_depth = depth;

  // grid for the target depth
  config_.q_depth = depth + kSearchEps;
  int igrid = control_grid(1);
  if (igrid == 0) {
    if (config_.iq_screen >= 1) {
      print(Channel::kScreen,
            "Q_SEARCHGRID: grid accepted, read whole database");
    }
    igrid = control_grid(2);
    // restore the depth, no scaling for the grid of the target depth (bug
    // fixed 02/12/2026)
    config_.q_depth = s_depth;
    q_scale_ = 1.0F;
    return igrid;
  }

  const int idepth =
      static_cast<int>((s_depth * kDepthCodeFactor) + kSearchEps);
  const int id_lower =
      static_cast<int>((kMinDepth * kDepthCodeFactor) + kSearchEps);
  int id_upper = static_cast<int>((kMaxDepth * kDepthCodeFactor) + kSearchEps);
  id_upper = std::min(config_.id_facmax * idepth, id_upper);

  // search downwards and upwards for a valid grid
  float d_lower = -1.0F;
  float d_upper = -1.0F;
  for (int id = idepth - 1; id >= id_lower; --id) {
    config_.q_depth = (static_cast<float>(id) / kDepthCodeFactor) + kSearchEps;
    igrid = control_grid(1);
    if (igrid == 0) {
      d_lower = config_.q_depth;
      break;
    }
  }
  for (int id = idepth + 1; id <= id_upper; ++id) {
    config_.q_depth = (static_cast<float>(id) / kDepthCodeFactor) + kSearchEps;
    igrid = control_grid(1);
    if (igrid == 0) {
      d_upper = config_.q_depth;
      break;
    }
  }
  if (config_.iq_prt >= 1) {
    print(Channel::kPrint, list_directed({}));
  }

  // nearest grid
  const float r_lower = d_lower > 0.0F ? s_depth / d_lower : -1.0F;
  const float r_upper = d_upper > 0.0F ? d_upper / s_depth : -1.0F;
  if (config_.iq_prt >= 1) {
    print(Channel::kPrint,
          FortranLine()
              .a("Q_SEARCHGRID: d_lower d_target d_upper      :")
              .f(d_lower, 8, 2)
              .f(s_depth, 8, 2)
              .f(d_upper, 8, 2)
              .str());
    print(Channel::kPrint,
          FortranLine()
              .a("Q_SEARCHGRID: r_lower r_upper               :")
              .f(r_lower, 8, 2)
              .f(r_upper, 8, 2)
              .str());
  }
  if (r_lower > 0.0F && r_upper > 0.0F) {
    config_.q_depth = r_lower < r_upper ? d_lower : d_upper;
  } else if (r_lower > 0.0F && r_upper < 0.0F) {
    config_.q_depth = d_lower;
  } else if (r_lower < 0.0F && r_upper > 0.0F) {
    config_.q_depth = d_upper;
  } else {
    error('e', "SEARCHGRID", "No valid nearest grid could be found");
    config_.q_depth = s_depth;
    return igrid;
  }

  // depth scale factors
  const float dfac1 = depth_scale(a_, q_sig_, q_a_, s_depth);
  const float dfac2 = depth_scale(a_, q_sig_, q_a_, config_.q_depth);
  q_scale_ = dfac1 / dfac2;
  if (config_.iq_prt >= 1) {
    print(Channel::kPrint,
          FortranLine()
              .a("Q_SEARCHGRID: target and nearest scale factors:")
              .f(dfac1, 8, 4)
              .f(dfac2, 8, 4)
              .str());
    print(Channel::kPrint,
          FortranLine()
              .a("Q_SEARCHGRID: compound scale factor           :")
              .f(q_scale_, 8, 4)
              .str());
  }

  // read the grid of the nearest valid depth
  igrid = control_grid(2);
  if (config_.iq_prt >= 2) {
    print(Channel::kPrint, FortranLine()
                               .a("Q_SEARCHGRID: Q_CTRGRID called with depth:")
                               .f(config_.q_depth, 12, 2)
                               .str());
    print(Channel::kPrint,
          FortranLine()
              .a("Q_SEARCHGRID: igrid of nearest grid operation:")
              .i(igrid, 4)
              .str());
  }
  config_.q_depth = s_depth;
  return igrid;
}

// --- Xnl::make_grid ---------------------------------------------------------
/**
 * @brief Computation and file of the interaction grid (Q_MAKEGRID).
 * @details The grid is computed by compute_q_makegrid (xnl4v5_grid.h); the
 * errors are reported as by the former routines Q_CMPLOCUS, Q_LOCPOS and
 * Q_MODIFY; the grid is written to the grid file (xnl4v5_io.h). If the file
 * cannot be written, the grid in memory is used (warning WRITEBQF).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_MAKEGRID by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Xnl::make_grid() {
  const StackFrame frame(stack_, "q_makegrid");
  const XnlConfig &c = config_;
  bool lwrite = false;
  const QuadDimensions &dims = quad_.dimensions();

  const XnlGridSettings settings{
      .nkq = c.nkq,
      .naq = c.naq,
      .iaref = grid_.iaref,
      .iag1 = grid_.iag1,
      .iag2 = grid_.iag2,
      .iq_geom = c.iq_geom,
      .iq_disp = c.iq_disp,
      .iq_cple = c.iq_cple,
      .iq_locus = c.iq_locus,
      .iq_mod = c.iq_mod,
      .iq_lump = c.iq_lump,
      .iq_gauleg = c.iq_gauleg,
      .iq_compact = c.iq_compact,
      .iq_sym = c.iq_sym,
      .nlocus0 = c.nlocus0,
      .mlocus = mlocus_,
      .mkq = dims.mkq,
      .maq = dims.maq,
      .klocus = dims.klocus,
      .iq_err = iq_err_,
      .q_depth = c.q_depth,
      .q_grav = q_grav_,
      .sqrtg = sqrtg_,
      .pi = pi_,
      .dera = dera_,
      .rade = rade_,
      .eps_q = grid_.eps_q,
      .wk_max = grid_.wk_max,
      .qk_tail = grid_.qk_tail,
      .q_ang1 = grid_.q_ang1,
      .q_deltad = grid_.q_deltad,
      .q_kfac = grid_.q_kfac,
      .kqmin = grid_.kqmin,
      .q_sk_max = q_sk_.at(static_cast<std::size_t>(c.nkq)),
  };

  // interaction grid for all combinations of k1 and k3
  const XnlGridStatus status =
      compute_q_makegrid(settings, q_k_, q_ad_, quad_.views());
  int nztot1 = status.nztot1;
  const int nztot2 = status.nztot2;
  const bool failed = status.error != 0;

  // errors, reported as by the former routines
  switch (static_cast<GridError>(status.error)) {
  case GridError::kStartKb:
  case GridError::kStartKa: {
    const StackFrame cmplocus(stack_, "q_cmplocus");
    const StackFrame locpos(stack_, "q_locpos");
    error('e',
          static_cast<GridError>(status.error) == GridError::kStartKb
              ? "Start kb"
              : "Start ka",
          "Too many iterations needed");
    break;
  }
  case GridError::kPolar2: {
    const StackFrame cmplocus(stack_, "q_cmplocus");
    error('e', "LOCUS", "Severe problem in POLAR2");
    report_.add_message_line("Q_CMPLOCUS: ratio > 1.5");
    break;
  }
  case GridError::kInterpolation: {
    const StackFrame modify(stack_, "q_modify");
    // possible bug (kept): the error is counted twice, here and in Q_ERROR,
    // as in the former Q_MODIFY
    ++iq_err_;
    error('e', "INTER", "Problem in interpolation process");
    for (std::size_t i = 0; i < kNumIntp; ++i) {
      if (status.intp.at(i) > 0) {
        const std::string text =
            "Z_INTP1 " + std::string(kIntpName.at(i)) + ", ierr=";
        report_.add_message_line(
            list_directed({std::string_view(text), status.intp.at(i)}));
      }
    }
    break;
  }
  case GridError::kLocusTooLong:
    error('e', "MEMORY", "Number of points on locus larger than KLOCUS");
    break;
  default:
    break;
  }

  if (!failed) {
    // grid file (NetCDF-4, xnl4v5_io.cpp); if it cannot be written, the grid
    // in memory is used for this run
    GridFileResult written;
    try {
      written = write_grid_file(bqname_, grid_header(c.q_depth),
                                grid_spectrum(), quad_.views(), kVersion);
    } catch (...) {
      written = GridFileResult{
          .status = GridFileStatus::kUnreadable,
          .reason = "exception",
      };
    }
    if (written.status == GridFileStatus::kNoNetcdf) {
      error('w', "NONETCDF", "Grid file not written, built without NetCDF");
    } else if (written.status != GridFileStatus::kValid) {
      error('w', "WRITEBQF", "Grid file " + bqname_ + " could not be written");
      report_.add_message_line(limited_reason(written.reason));
    }
    lwrite = true;
    lastquadfile_ = bqname_;
  }

  if (!lwrite && c.iq_log > 0) {
    print(Channel::kLog, list_directed({}));
    print(Channel::kLog, list_directed({
                             "Q_MAKEGRID: Grid file ",
                             std::string_view(bqname_),
                             " not written",
                         }));
    print(Channel::kLog,
          list_directed(
              {"Q_MAKEGRID: Since an error occurred during the generation"}));
    print(Channel::kLog,
          list_directed({"Q_MAKEGRID: of the interaction grid"}));
  }

  // statistics of the compaction
  if (c.iq_prt >= 1) {
    if (c.iq_compact == 0) {
      nztot1 = nztot2;
    }
    print(Channel::kPrint, FortranLine()
                               .a("Total number of points on loci        :")
                               .i(nztot2, 10)
                               .str());
    print(Channel::kPrint, FortranLine()
                               .a("Total number of stored points on locus:")
                               .i(nztot1, 10)
                               .str());
    print(Channel::kPrint, FortranLine()
                               .a("Total number of zero points on locus  :")
                               .i(nztot2 - nztot1, 10)
                               .str());
    print(Channel::kPrint, FortranLine()
                               .a("Reduction factor (%):")
                               .f(static_cast<float>(nztot2 - nztot1) /
                                      static_cast<float>(nztot2) * kPercent,
                                  8, 2)
                               .str());
  }
}

} // namespace xnl4v5
