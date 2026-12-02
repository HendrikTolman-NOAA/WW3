/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL2_ww3.h
 * @brief Declarations of the interface routines of the exact nonlinear
 * interactions (NL2, WRT method of the Xnl library) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 versions of the WAVEWATCH III (WW3) interface
 * routines INSNL2 (initialization) and W3SNL2 (source term for one spatial
 * point) of w3snl2md.F90, and their C-compatible interface called from the
 * Fortran module w3snl2md.F90. The computations are done by the Xnl library
 * (class xnl4v5::Xnl, model/src/xnl4v5/xnl4v5.h), a C++ translation of the
 * Xnl library by G. Ph. van Vledder. Implementations are in NL2_ww3.cpp. The
 * ww4_nl2 routines use descriptive variable names. The extern "C" wrappers
 * keep the WW3 Fortran names (A, CG, SIG, TH, NLTAIL, DPTHNL, ...) for easy
 * cross-referencing with w3snl2md.F90.
 *
 * Spectra: WW3 stores the action density spectrum N(k,theta) as A(ITH,IK)
 * (direction fastest), the Xnl library uses the action density spectrum
 * A(sigma,theta) as a function of radian frequency and direction, with
 * frequency fastest. W3SNL2 converts the spectrum (transposition and
 * A(sigma,theta) = N(k,theta) / c_g), and converts the transfer and diagonal
 * term back (S = S2 c_g, D = D2), as the Fortran code.
 *
 * The C interface uses a single Xnl instance, as the former Fortran module
 * m_xnldata of the Xnl library. The configuration file xnl4v5.cfg is read by
 * INSNL2 in Fortran and passed with nl2_config_entry_add_cpp. The status
 * report of the library (warnings, errors and output lines) is read by
 * W3SNL2M in Fortran with the nl2_message_*, nl2_output_* and
 * nl2_report_clear_cpp functions, and written to the WW3 output units and
 * the files xnl4v5.log and xnl4v5.prt.
 *
 * Kept as in the WW3 code (please review, not tested):
 * - INSNL2 passes the directions TH in radians, while XNL_INIT expects
 *   degrees. This has no effect for the full circle (IGRD = 3) used here
 *   (see xnl4v5_init.h).
 * - There is one Xnl instance. INSNL2 initializes it each time a model
 *   definition file is read, so that with several grids (ww3_multi) the setup
 *   of the last grid is used for all grids, which is wrong if the spectral
 *   grids differ.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3snl2md.F90
 * (INSNL2, W3SNL2) by Hendrik L. Tolman and Gerbrant Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

#ifndef WW4_NL2_WW3_H
#define WW4_NL2_WW3_H

// Library
#include "xnl4v5.h"

// System
#include <span>

namespace ww4_nl2 {

// --- InitSettings -----------------------------------------------------------
/**
 * @brief WW3 settings for the initialization of the exact interactions.
 */
struct InitSettings {
  std::span<const float> radian_frequency; ///< Radian frequencies SIG(1:NK).
  std::span<const float> direction;        ///< Directions in radians TH.
  float tail_power = -5.0F;      ///< Power of the spectral tail (NLTAIL).
  float gravity = 0.0F;          ///< Acceleration of gravity (GRAV).
  std::span<const float> depths; ///< Depths of the grids (DPTHNL).
  int method = 0;                ///< Method of the Xnl library (IQTPE).
  int process = -1;              ///< Process number (IAPROC).
};

// --- init_insnl2 ------------------------------------------------------------
/**
 * @brief Initialization of the exact interactions (INSNL2).
 * @details Sets up the Xnl library for the WW3 spectral grid (full circle,
 * IGRD = 3) with xnl4v5::Xnl::init.
 * @param xnl The Xnl instance.
 * @param settings The WW3 settings.
 * @param config Entries of the configuration file xnl4v5.cfg.
 * @return The error code IERR of xnl4v5::Xnl::init (0 on success).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] int init_insnl2(xnl4v5::Xnl &xnl, const InitSettings &settings,
                              const xnl4v5::ConfigFile &config);

// --- compute_w3snl2 ---------------------------------------------------------
/**
 * @brief Exact nonlinear interactions for one spatial point (W3SNL2).
 * @details Converts the WW3 spectrum to the Xnl layout, computes the
 * transfer with xnl4v5::Xnl::compute, and converts the transfer and diagonal
 * term back. On an error, the source term and diagonal term are not set.
 * @param xnl The Xnl instance, initialized with init_insnl2.
 * @param action_density Action density A(ITH,IK) (size nth * nk).
 * @param group_velocity Group velocities CG (size nk).
 * @param depth Water depth in m.
 * @param radian_frequency Radian frequencies SIG(1:NK) (size nk).
 * @param direction Directions in radians TH (size nth).
 * @param method Method of the Xnl library (IQTPE).
 * @param process Process number (IAPROC).
 * @param[out] source_term Source term S(ITH,IK) (size nth * nk).
 * @param[out] diagonal_term Diagonal term D(ITH,IK) (size nth * nk).
 * @return The number of errors IERR of xnl4v5::Xnl::compute (0 on success).
 * @pre The sizes of the spans are consistent (nk frequencies, nth
 * directions).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] int
compute_w3snl2(xnl4v5::Xnl &xnl, std::span<const float> action_density,
               std::span<const float> group_velocity, float depth,
               std::span<const float> radian_frequency,
               std::span<const float> direction, int method, int process,
               std::span<float> source_term, std::span<float> diagonal_term);

} // namespace ww4_nl2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Adds an entry of the configuration file xnl4v5.cfg for the next
 * call of insnl2_cpp (INSNL2).
 * @param key The key (not null-terminated, trailing blanks are ignored).
 * @param key_length Length of key.
 * @param value The value.
 */
void nl2_config_entry_add_cpp(const char *key, int key_length,
                              float value) noexcept;

/**
 * @brief Initialization (INSNL2), bound in w3snl2md.F90 as
 * BIND(C, name="insnl2_cpp").
 * @param SIG Radian frequencies SIG(1:NK).
 * @param TH Directions in radians.
 * @param NK Number of frequencies.
 * @param NTH Number of directions.
 * @param NLTAIL Power of the spectral tail.
 * @param GRAV Acceleration of gravity.
 * @param DPTHNL Depths of the interaction grids.
 * @param NDPTHS Number of depths.
 * @param IQTPE Method of the Xnl library.
 * @param IAPROC Process number.
 * @param CFGFOUND 1 if the configuration file exists, otherwise 0.
 * @return The error code IERR (0 on success, 8 for an exception).
 */
int insnl2_cpp(const float *SIG, const float *TH, int NK, int NTH, float NLTAIL,
               float GRAV, const float *DPTHNL, int NDPTHS, int IQTPE,
               int IAPROC, int CFGFOUND) noexcept;

/**
 * @brief Source term for one spatial point (W3SNL2), bound in w3snl2md.F90
 * as BIND(C, name="w3snl2_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param DEPTH Water depth in m.
 * @param NTH Number of directions.
 * @param NK Number of frequencies.
 * @param SIG Radian frequencies SIG(1:NK).
 * @param TH Directions in radians (NTH).
 * @param IQTPE Method of the Xnl library.
 * @param IAPROC Process number.
 * @param[out] S Source term (NTH,NK), not set on an error.
 * @param[out] D Diagonal term (NTH,NK), not set on an error.
 * @return The number of errors IERR (0 on success, 1 for an exception).
 */
int w3snl2_cpp(const float *A, const float *CG, float DEPTH, int NTH, int NK,
               const float *SIG, const float *TH, int IQTPE, int IAPROC,
               float *S, float *D) noexcept;

/**
 * @brief Number of messages in the report of the Xnl library.
 * @return The number of messages.
 */
int nl2_message_count_cpp() noexcept;

/**
 * @brief Copies a message into blank-padded character buffers.
 * @param index 1-based index of the message.
 * @param[out] severity 1 warning, 2 error, 0 for an invalid index.
 * @param[out] name Name of the error.
 * @param name_length Length of the buffer name.
 * @param[out] text Message.
 * @param text_length Length of the buffer text.
 * @param[out] trace Trace of the Xnl routines.
 * @param trace_length Length of the buffer trace.
 * @return The number of additional lines of the message.
 */
int nl2_message_get_cpp(int index, int *severity, char *name, int name_length,
                        char *text, int text_length, char *trace,
                        int trace_length) noexcept;

/**
 * @brief Copies an additional line of a message into a blank-padded buffer.
 * @param index 1-based index of the message.
 * @param line_index 1-based index of the line.
 * @param[out] line The line (blank for invalid indices).
 * @param line_length Length of the buffer line.
 */
void nl2_message_line_get_cpp(int index, int line_index, char *line,
                              int line_length) noexcept;

/**
 * @brief Number of output lines in the report of the Xnl library.
 * @return The number of output lines.
 */
int nl2_output_count_cpp() noexcept;

/**
 * @brief Copies an output line into a blank-padded buffer.
 * @param index 1-based index of the line.
 * @param[out] line The line (blank for an invalid index).
 * @param line_length Length of the buffer line.
 * @return The channel of the line (1 log, 2 print, 3 screen), 0 for an
 * invalid index.
 */
int nl2_output_get_cpp(int index, char *line, int line_length) noexcept;

/**
 * @brief Removes all messages and output lines from the report.
 */
void nl2_report_clear_cpp() noexcept;

} // extern "C"

#endif // WW4_NL2_WW3_H
