/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5.h
 * @brief Public interface of the Xnl library for the WRT (exact) nonlinear
 * four-wave interactions.
 * @details The Xnl library (GurboQuad version 5.03) by G. Ph. van Vledder
 * computes the nonlinear four-wave interactions with the Webb-Resio-Tracy
 * (WRT) method, with precomputed interaction grids for each depth. The class
 * Xnl holds the state of the library (the former Fortran module m_xnldata of
 * mod_xnl4v5.f90) and has the two top-level routines of the library:
 * - Xnl::init (XNL_INIT): settings, spectral grid and interaction grids for
 *   the depths of the host model, read from or written to the grid files
 *   quadNNNNN_bqf.nc (xnl4v5_io.h);
 * - Xnl::compute (XNL_MAIN): transfer and diagonal term for an action
 *   density spectrum.
 * The library writes no output: all messages and output lines are added to
 * the status report of the instance (Xnl::report, xnl4v5_report.h), which
 * the caller reads and clears. The only files of the library are the grid
 * files. The configuration file xnl4v5.cfg is read by the caller, which
 * passes its entries in InitInput::config.
 *
 * This is a straight translation of the Fortran code without further
 * development or refactoring. The top-level routines and the remaining
 * routines of the former Fortran module are implemented in xnl4v5.cpp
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
 * @author Code Heritage: Translated from mod_xnl4v5.f90 (module m_xnldata,
 * XNL_INIT, XNL_MAIN, Q_ALLOCATE, Q_CHKCONFIG, Q_CHKCONS, Q_CTRGRID,
 * Q_DSCALE, Q_ERROR, Q_INIT, Q_MAKEGRID, Q_SETCONFIG, Q_SEARCHGRID,
 * Q_SETVERSION, Q_STACK, Q_SUMMARY, Q_XNL4V4) of the Xnl library by G. Ph.
 * van Vledder, as included in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_H
#define XNL4V5_H

// Local
#include "xnl4v5_config.h"
#include "xnl4v5_init.h"
#include "xnl4v5_io.h"
#include "xnl4v5_quad.h"
#include "xnl4v5_report.h"

// System
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace xnl4v5 {

/// Version of the Xnl library (Q_SETVERSION), also stored in the grid files.
inline constexpr std::string_view kVersion =
    "GurboQuad  Version: 5.03 Build: 59 Date: 2003/09/15 [S]";
/// Minimum water depth in m (Q_MINDEPTH).
inline constexpr float kMinDepth = 0.1F;
/// Maximum water depth in m, depth of the deep water grid (Q_MAXDEPTH).
inline constexpr float kMaxDepth = 2000.0F;
/// Default depth step in m of the names of the grid files (Q_DSTEP).
inline constexpr float kDefaultDepthStep = 0.1F;

/// Xnl::init: full circle given for a sector grid.
inline constexpr int kInitFullCircle = 31;
/// Xnl::init: sector not symmetric around zero.
inline constexpr int kInitNotSymmetric = 32;
/// Xnl::init: error in the settings (Q_SETCONFIG).
inline constexpr int kInitConfig = 5;
/// Xnl::init: error in the check of the settings (Q_CHKCONFIG).
inline constexpr int kInitCheck = 6;
/// Xnl::init: error in the interaction grid (Q_CTRGRID).
inline constexpr int kInitGrid = 7;
/// Xnl::init: arrays cannot be allocated (new in C++).
inline constexpr int kInitMemory = 8;
/// Xnl::init: fewer than one frequency or two directions (new in C++).
inline constexpr int kInitBadGrid = 9;

// --- ConfigEntry ------------------------------------------------------------
/**
 * @brief One KEY value pair of the configuration file xnl4v5.cfg.
 */
struct ConfigEntry {
  std::string key;    ///< Key as read (converted to upper case by the library).
  float value = 0.0F; ///< Value as read.
};

// --- ConfigFile -------------------------------------------------------------
/**
 * @brief Contents of the configuration file xnl4v5.cfg, read by the caller.
 */
struct ConfigFile {
  bool found = false;               ///< The file exists (and was read).
  std::vector<ConfigEntry> entries; ///< Entries in the order of the file.
};

// --- InitInput --------------------------------------------------------------
/**
 * @brief Input of Xnl::init (arguments of XNL_INIT).
 */
struct InitInput {
  std::span<const float> sigma;         ///< Radian frequencies (SIGMA).
  std::span<const float> direction_deg; ///< Directions in degrees (DIRD).
  float tail_power = -5.0F; ///< Power of the spectral tail of E(f) (PFTAIL).
  float gravity = 0.0F;     ///< Acceleration of gravity (X_GRAV).
  std::span<const float> depths; ///< Depths of the interaction grids (DEPTH).
  int iquad = 0;     ///< Method: 1 deep, 2 deep with WAM scaling, 3 finite.
  int grid_type = 0; ///< Spectral grid: 1, 2 sector, 3 circle (IQGRID).
  int process = -1;  ///< Process number, printed if >= 0 (IPROC).
  ConfigFile config; ///< Configuration file xnl4v5.cfg.
};

// --- StackFrame -------------------------------------------------------------
/**
 * @brief Entry of the stack of routines for the trace of messages (Q_STACK).
 * @details Pushes the name on construction and pops it on destruction.
 * Non-copyable and non-movable (Rule of Five).
 */
class StackFrame {
public:
  /**
   * @brief Pushes a routine name.
   * @param stack The stack.
   * @param name Name of the routine (a string literal).
   */
  StackFrame(std::vector<std::string_view> &stack, std::string_view name);
  /// Pops the routine name.
  ~StackFrame();
  StackFrame(const StackFrame &) = delete;            ///< Not copyable.
  StackFrame &operator=(const StackFrame &) = delete; ///< Not copyable.
  StackFrame(StackFrame &&) = delete;                 ///< Not movable.
  StackFrame &operator=(StackFrame &&) = delete;      ///< Not movable.

private:
  std::vector<std::string_view> &stack_; ///< The stack.
};

// --- Xnl --------------------------------------------------------------------
/**
 * @brief State and top-level routines of the Xnl library.
 * @details One instance holds the settings, the spectral grid, the
 * interaction grid of the current depth (QUAD arrays), the name of the last
 * grid file, the counters of warnings and errors, and the status report. Not
 * thread-safe. Rule of Zero.
 */
class Xnl {
public:
  /// Sets the constants of the former module m_constants.
  Xnl();

  /**
   * @brief Initialization (XNL_INIT).
   * @param input The input.
   * @return 0 on success; 1 invalid IQUAD; 2 invalid grid type; 31 full
   * circle for a sector grid; 32 sector not symmetric; 5 error in the
   * settings (Q_SETCONFIG); 6 error in the check of the settings
   * (Q_CHKCONFIG); 7 error in the interaction grid (Q_CTRGRID); 8 arrays
   * cannot be allocated (new); 9 fewer than one frequency or two directions
   * (new). The messages are in the report.
   */
  [[nodiscard]] int init(const InitInput &input);

  /**
   * @brief Transfer and diagonal term (XNL_MAIN).
   * @param action Action density A(sigma, theta), sigma fastest.
   * @param sigma Radian frequencies.
   * @param direction Directions in radians.
   * @param depth Water depth in m.
   * @param iquad Method (as for init).
   * @param process Process number, printed (IPROC).
   * @param[out] transfer Transfer, same layout as action.
   * @param[out] diagonal Diagonal term, same layout as action.
   * @return The number of errors of the call (IERR = IQ_ERR); the messages
   * are in the report.
   * @pre init was called with the same spectral grid.
   */
  [[nodiscard]] int compute(std::span<const float> action,
                            std::span<const float> sigma,
                            std::span<const float> direction, float depth,
                            int iquad, int process, std::span<float> transfer,
                            std::span<float> diagonal);

  /**
   * @brief The status report (messages and output lines).
   * @return The report.
   */
  [[nodiscard]] Report &report() noexcept { return report_; }

  /**
   * @brief The status report (messages and output lines).
   * @return The report.
   */
  [[nodiscard]] const Report &report() const noexcept { return report_; }

private:
  // --- former routines, xnl4v5.cpp ---

  /**
   * @brief Default settings for IQUAD and the configuration file
   * (Q_SETCONFIG).
   * @param iquad Method.
   * @param file Configuration file.
   * @return Number of print lines "geometric scaling disabled" to be
   * written (by init, after the banner).
   */
  [[nodiscard]] int set_config(int iquad, const ConfigFile &file);

  /// @brief Check of the settings (Q_CHKCONFIG).
  void check_config();

  /// @brief Summary of the settings in the print output (Q_SUMMARY).
  void summary();

  /**
   * @brief Allocation of the arrays (Q_ALLOCATE).
   * @return False if the arrays cannot be allocated.
   */
  [[nodiscard]] bool allocate();

  /**
   * @brief Grid selection and transfer (Q_XNL4V4).
   * @param action Action density.
   * @param sigma Radian frequencies.
   * @param depth Water depth.
   * @param[out] transfer Transfer.
   * @param[out] diagonal Diagonal term.
   */
  void compute_transfer(std::span<const float> action,
                        std::span<const float> sigma, float depth,
                        std::span<float> transfer, std::span<float> diagonal);

  /**
   * @brief WAM depth scale factor (Q_DSCALE).
   * @param action Action density.
   * @param sigma Radian frequencies.
   * @param direction Directions in radians.
   * @param depth Water depth.
   * @return The scale factor.
   */
  [[nodiscard]] float depth_scale(std::span<const float> action,
                                  std::span<const float> sigma,
                                  std::span<const float> direction,
                                  float depth);

  /**
   * @brief Warning or error (Q_ERROR): counted and added to the report.
   * @param type 'w' or 'W' warning, 'e' or 'E' error (other: not counted,
   * reported as error).
   * @param name Name of the error.
   * @param text Message.
   */
  void error(char type, std::string_view name, std::string_view text);

  /**
   * @brief Adds an output line to the report (Q_REPORT).
   * @param channel Channel.
   * @param line The line.
   */
  void print(Channel channel, std::string_view line);

  // --- former routines, xnl4v5_control.cpp ---

  /// @brief Spectral grid for the current depth (Q_INIT).
  void init_grid();

  /**
   * @brief Check, read or computation of the interaction grid (Q_CTRGRID).
   * @param task 1 check the grid file only, 2 also read or compute the grid.
   * @return Status IGRID: 0 grid available, 1 missing, 2 other settings, 3
   * unreadable.
   */
  [[nodiscard]] int control_grid(int task);

  /**
   * @brief Search for the nearest valid grid (Q_SEARCHGRID).
   * @param depth Target depth.
   * @return Status IGRID (as control_grid).
   */
  [[nodiscard]] int search_grid(float depth);

  /// @brief Computation and file of the interaction grid (Q_MAKEGRID).
  void make_grid();

  /**
   * @brief Settings of the interaction grid for the grid files
   * (XNL_GRID_HEADER_GET).
   * @param depth Depth of the grid.
   * @return The header.
   */
  [[nodiscard]] XnlGridHeader grid_header(float depth) const noexcept;

  /**
   * @brief Spectral grid stored in the grid files (Q_SIG, Q_AD).
   * @return The spectrum.
   */
  [[nodiscard]] GridSpectrum grid_spectrum() const noexcept;

  // --- constants of the former module m_constants ---
  float pi_;    ///< pi = 4 atan(1) (PI).
  float dera_;  ///< Degrees to radians (DERA).
  float rade_;  ///< Radians to degrees (RADE).
  float sqrtg_; ///< sqrt(9.81), g of m_constants (SQRTG).

  // --- settings and state of the former module m_xnldata ---
  XnlConfig config_{};   ///< Settings (XNL_CONFIG), incl. NKQ, NAQ, Q_DEPTH.
  XnlInitResult grid_{}; ///< Scalar results of Q_INIT (QK_TAIL, Q_DELTA..).
  float q_grav_ = 0.0F;  ///< Acceleration of gravity (Q_GRAV).
  float q_dird1_ = 0.0F; ///< First direction of the host model (Q_DIRD1).
  float q_dird2_ = 0.0F; ///< Last direction of the host model (Q_DIRD2).
  float q_scale_ = 0.0F; ///< Scale factor of the grid search (Q_SCALE).
  int iq_type_ = 0;      ///< Method IQUAD (IQ_TYPE).
  int mlocus_ = 0;       ///< Size of the locus work arrays (MLOCUS).
  int iq_err_ = 0;       ///< Number of errors (IQ_ERR).
  int iq_warn_ = 0;      ///< Number of warnings (IQ_WARN), never reset.
  bool lq_grid_ = false; ///< A new interaction grid is needed (LQ_GRID).
  std::string bqname_;   ///< Name of the grid file (BQNAME).
  std::string lastquadfile_;  ///< Last grid file read or computed.
  std::vector<float> q_f_;    ///< Frequencies in Hz (Q_F).
  std::vector<float> q_sig_;  ///< Radian frequencies (Q_SIG).
  std::vector<float> q_k_;    ///< Wavenumbers (Q_K).
  std::vector<float> q_kpow_; ///< Filter powers (Q_KPOW).
  std::vector<float> q_cg_;   ///< Group velocities (Q_CG).
  std::vector<float> q_sk_;   ///< Steps above the wavenumbers (Q_SK(0:NKQ)).
  std::vector<float> q_df_;   ///< Frequency bandwidths (Q_DF).
  std::vector<float> q_dsig_; ///< Radian frequency bandwidths (Q_DSIG).
  std::vector<float> q_dk_;   ///< Wavenumber bandwidths (Q_DK).
  std::vector<float> q_a_;    ///< Directions in radians (Q_A).
  std::vector<float> q_ad_;   ///< Directions in degrees (Q_AD).
  std::vector<float> a_;      ///< Copy of the action density of XNL_MAIN (A).
  QuadStorage quad_;          ///< Interaction grid (QUAD arrays).
  std::vector<std::string_view> stack_; ///< Stack of routines (CSTACK).
  Report report_;                       ///< Status report.
};

} // namespace xnl4v5

#endif // XNL4V5_H
