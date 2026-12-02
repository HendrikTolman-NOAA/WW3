/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_report.h
 * @brief Declarations of the status report of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details The Xnl library does not write to any file or to the screen. All
 * its output is collected in a status report, which the calling routines read
 * and clear after each call of the library, and which they write where they
 * see fit. The report contains:
 * - Messages: the warnings and errors, each added when it occurs (by Q_ERROR
 *   in mod_xnl4v5.f90), with its name, message, additional lines and the
 *   trace of the Xnl routines. These replace the error file xnl4v5.err.
 * - Output lines: the lines that the Xnl library wrote to its log file
 *   (xnl4v5.log), print file (xnl4v5.prt) and the screen, each with its
 *   channel. The text is formatted as before; the switches LOGGING, PRINT
 *   and SCREEN (xnl4v5.cfg) still select which lines are added.
 *
 * In WAVEWATCH III, W3SNL2M (w3snl2md.F90) reads the report after XNL_INIT
 * (INSNL2) and XNL_MAIN (W3SNL2): it prints the messages to NDSE and stops
 * the model after an error, writes the log and print lines to the files
 * xnl4v5.log and xnl4v5.prt, and the screen lines to NDSO.
 *
 * Changes from the Fortran code: trailing blanks of the lines are removed;
 * the lines with the unit numbers of the files, the unconditional screen
 * output of terminating errors, and the explanation of errors from the file
 * xnl5_errors.txt (not distributed with WAVEWATCH III, so never used) are
 * removed. The settings TEST and TRACE are removed with their output (the
 * test file xnl4v5.tst and the trace of the routines), as the S and T switch
 * code of the converted WAVEWATCH III source terms.
 *
 * The Xnl library is kept as a separate library (namespace xnl4v5, CMake
 * target xnl4v5_lib). The report is a single report of the library,
 * protected by a mutex, as the Xnl library itself keeps its state in a
 * Fortran module; it becomes part of an Xnl instance with the C++ driver.
 * Implementations are in xnl4v5_report.cpp.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_REPORT_H
#define XNL4V5_REPORT_H

// System
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace xnl4v5 {

// --- Severity ---------------------------------------------------------------
/**
 * @brief Severity of a message.
 */
enum class Severity : std::uint8_t {
  kWarning = 1, ///< Warning or non-terminating error ('w' in Q_ERROR).
  kError = 2,   ///< Terminating error ('e' in Q_ERROR).
};

// --- Message ----------------------------------------------------------------
/**
 * @brief Warning or error of the Xnl library.
 */
struct Message {
  Severity severity = Severity::kError; ///< Severity.
  std::string name;                     ///< Name of the error (ERR_NAME).
  std::string text;                     ///< Message (ERR_MSG).
  std::vector<std::string> extra;       ///< Additional lines.
  std::string trace;                    ///< Trace of the Xnl routines.
};

// --- Channel ----------------------------------------------------------------
/**
 * @brief Channel of an output line (the former output file of the line).
 */
enum class Channel : std::uint8_t {
  kLog = 1,    ///< Logging (former xnl4v5.log, switch LOGGING).
  kPrint = 2,  ///< Print output (former xnl4v5.prt, switch PRINT).
  kScreen = 3, ///< Screen output (former unit 6, switch SCREEN).
};

// --- OutputLine -------------------------------------------------------------
/**
 * @brief Output line of the Xnl library.
 */
struct OutputLine {
  Channel channel = Channel::kPrint; ///< Channel.
  std::string text;                  ///< Text, without trailing blanks.
};

// --- add_message ------------------------------------------------------------
/**
 * @brief Adds a message to the report.
 * @param message The message.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void add_message(Message message);

// --- add_message_line -------------------------------------------------------
/**
 * @brief Adds an additional line to the last message of the report.
 * @param line The line (ignored if there are no messages).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void add_message_line(std::string_view line);

// --- message_count ----------------------------------------------------------
/**
 * @brief Number of messages in the report.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::size_t message_count();

// --- get_message ------------------------------------------------------------
/**
 * @brief Copy of a message of the report.
 * @param index 0-based index of the message.
 * @return The message, or no value for an index outside the report.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::optional<Message> get_message(std::size_t index);

// --- add_output_line --------------------------------------------------------
/**
 * @brief Adds an output line to the report.
 * @param channel Channel of the line.
 * @param text Text of the line (trailing blanks are removed by the caller).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void add_output_line(Channel channel, std::string_view text);

// --- output_line_count ------------------------------------------------------
/**
 * @brief Number of output lines in the report.
 * @return The number of output lines.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::size_t output_line_count();

// --- get_output_line --------------------------------------------------------
/**
 * @brief Copy of an output line of the report.
 * @param index 0-based index of the line.
 * @return The line, or no value for an index outside the report.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::optional<OutputLine> get_output_line(std::size_t index);

// --- clear_report -----------------------------------------------------------
/**
 * @brief Removes all messages and output lines from the report.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void clear_report();

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Adds a message to the report (Q_ERROR).
 * @param severity 1 warning, 2 error.
 * @param name Name of the error (not null-terminated).
 * @param name_length Length of name.
 * @param text Message (not null-terminated).
 * @param text_length Length of text.
 * @param trace Trace of the Xnl routines (not null-terminated).
 * @param trace_length Length of trace.
 */
void xnl_message_add_cpp(int severity, const char *name, int name_length,
                         const char *text, int text_length, const char *trace,
                         int trace_length) noexcept;

/**
 * @brief Adds an additional line to the last message.
 * @param line The line (not null-terminated).
 * @param line_length Length of line.
 */
void xnl_message_line_cpp(const char *line, int line_length) noexcept;

/**
 * @brief Number of messages in the report.
 * @return The number of messages.
 */
int xnl_message_count_cpp() noexcept;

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
int xnl_message_get_cpp(int index, int *severity, char *name, int name_length,
                        char *text, int text_length, char *trace,
                        int trace_length) noexcept;

/**
 * @brief Copies an additional line of a message into a blank-padded buffer.
 * @param index 1-based index of the message.
 * @param line_index 1-based index of the line.
 * @param[out] line The line (blank for invalid indices).
 * @param line_length Length of the buffer line.
 */
void xnl_message_line_get_cpp(int index, int line_index, char *line,
                              int line_length) noexcept;

/**
 * @brief Adds an output line to the report (Q_REPORT).
 * @param channel 1 log, 2 print, 3 screen (other values: print).
 * @param line The line (not null-terminated, trailing blanks are removed).
 * @param line_length Length of line.
 */
void xnl_output_add_cpp(int channel, const char *line,
                        int line_length) noexcept;

/**
 * @brief Number of output lines in the report.
 * @return The number of output lines.
 */
int xnl_output_count_cpp() noexcept;

/**
 * @brief Copies an output line into a blank-padded buffer.
 * @param index 1-based index of the line.
 * @param[out] line The line (blank for an invalid index).
 * @param line_length Length of the buffer line.
 * @return The channel of the line (1 log, 2 print, 3 screen), 0 for an
 * invalid index.
 */
int xnl_output_get_cpp(int index, char *line, int line_length) noexcept;

/**
 * @brief Removes all messages and output lines from the report.
 */
void xnl_report_clear_cpp() noexcept;

} // extern "C"

#endif // XNL4V5_REPORT_H
