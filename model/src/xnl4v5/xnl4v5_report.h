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
 * - Messages: the warnings and errors, each added when it occurs (by
 *   Xnl::error, the former Q_ERROR), with its name, message, additional lines
 *   and the trace of the Xnl routines. These replace the error file
 *   xnl4v5.err.
 * - Output lines: the lines that the Xnl library wrote to its log file
 *   (xnl4v5.log), print file (xnl4v5.prt) and the screen, each with its
 *   channel. The text is formatted as before (xnl4v5_format.h); the settings
 *   LOGGING, PRINT and SCREEN still select which lines are added. They are 0
 *   by default, which gives no output lines (since 2026-12-02 also no banner
 *   in the print output, see xnl4v5.h); the messages are always added.
 *
 * Each Xnl instance (xnl4v5.h) owns its report. In WAVEWATCH III, W3SNL2M
 * (w3snl2md.F90) reads the report of the library after XNL_INIT (INSNL2) and
 * XNL_MAIN (W3SNL2) through the C interface (xnl4v5_capi.h): it prints the
 * messages to NDSE and stops the model after an error, writes the log and
 * print lines to the files xnl4v5.log and xnl4v5.prt, and the screen lines
 * to NDSO.
 *
 * Changes from the Fortran code: trailing blanks of the texts are removed;
 * the lines with the unit numbers of the files, the unconditional screen
 * output of terminating errors, and the explanation of errors from the file
 * xnl5_errors.txt (not distributed with WAVEWATCH III, so never used) are
 * removed. The settings TEST and TRACE are removed with their output (the
 * test file xnl4v5.tst and the trace of the routines), as the S and T switch
 * code of the converted WAVEWATCH III source terms. The report is not
 * thread-safe, as the Xnl instance that owns it (the mutex of the former
 * single report of the library is removed).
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
#include <cstdint>
#include <span>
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
  kLog = 1,    ///< Logging (former xnl4v5.log, setting LOGGING).
  kPrint = 2,  ///< Print output (former xnl4v5.prt, setting PRINT).
  kScreen = 3, ///< Screen output (former unit 6, setting SCREEN).
};

// --- OutputLine -------------------------------------------------------------
/**
 * @brief Output line of the Xnl library.
 */
struct OutputLine {
  Channel channel = Channel::kPrint; ///< Channel.
  std::string text;                  ///< Text, without trailing blanks.
};

// --- trim_trailing ----------------------------------------------------------
/**
 * @brief Text without trailing blanks (Fortran TRIM).
 * @param text The text.
 * @return The view without trailing blanks.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::string_view trim_trailing(std::string_view text) noexcept;

// --- Report -----------------------------------------------------------------
/**
 * @brief Status report of an Xnl instance: messages and output lines.
 * @details All texts are stored without trailing blanks. Rule of Zero.
 */
class Report {
public:
  /**
   * @brief Adds a message.
   * @param severity Severity.
   * @param name Name of the error.
   * @param text Message.
   * @param trace Trace of the Xnl routines.
   */
  void add_message(Severity severity, std::string_view name,
                   std::string_view text, std::string_view trace);

  /**
   * @brief Adds an additional line to the last message.
   * @param line The line (ignored if there are no messages).
   */
  void add_message_line(std::string_view line);

  /**
   * @brief Adds an output line.
   * @param channel Channel of the line.
   * @param text Text of the line.
   */
  void add_line(Channel channel, std::string_view text);

  /**
   * @brief The messages, in the order of occurrence.
   * @return View of the messages.
   */
  [[nodiscard]] std::span<const Message> messages() const noexcept {
    return messages_;
  }

  /**
   * @brief The output lines, in the order of output.
   * @return View of the lines.
   */
  [[nodiscard]] std::span<const OutputLine> lines() const noexcept {
    return lines_;
  }

  /**
   * @brief Removes all messages and output lines.
   */
  void clear() noexcept;

private:
  std::vector<Message> messages_; ///< Messages in the order of occurrence.
  std::vector<OutputLine> lines_; ///< Output lines in the order of output.
};

} // namespace xnl4v5

#endif // XNL4V5_REPORT_H
