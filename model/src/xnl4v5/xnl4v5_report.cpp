/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_report.cpp
 * @brief Implementation of the status report of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details Implementation of the status report of the Xnl library (declarations
 * and contents in xnl4v5_report.h). The use of the report and the changes from
 * the Fortran code are described below.
 *
 * Each Xnl instance (xnl4v5.h) owns its report. In WAVEWATCH III, W3SNL2M
 * (w3snl2md.F90) reads the report of the library after XNL_INIT (INSNL2) and
 * XNL_MAIN (W3SNL2) through the C interface of NL2_ww3.h: it prints the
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
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5_report.h"

// System
#include <string>
#include <string_view>

namespace xnl4v5 {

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
std::string_view trim_trailing(std::string_view text) noexcept {
  while (!text.empty() && text.back() == ' ') {
    text.remove_suffix(1U);
  }
  return text;
}

// --- Report::add_message ----------------------------------------------------
/**
 * @brief Adds a message.
 * @param severity Severity.
 * @param name Name of the error.
 * @param text Message.
 * @param trace Trace of the Xnl routines.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void Report::add_message(const Severity severity, const std::string_view name,
                         const std::string_view text,
                         const std::string_view trace) {
  messages_.push_back(Message{
      .severity = severity,
      .name = std::string(trim_trailing(name)),
      .text = std::string(trim_trailing(text)),
      .extra = {},
      .trace = std::string(trim_trailing(trace)),
  });
}

// --- Report::add_message_line -----------------------------------------------
/**
 * @brief Adds an additional line to the last message.
 * @param line The line (ignored if there are no messages).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void Report::add_message_line(const std::string_view line) {
  if (!messages_.empty()) {
    messages_.back().extra.emplace_back(trim_trailing(line));
  }
}

// --- Report::add_line -------------------------------------------------------
/**
 * @brief Adds an output line.
 * @param channel Channel of the line.
 * @param text Text of the line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void Report::add_line(const Channel channel, const std::string_view text) {
  lines_.push_back(
      OutputLine{.channel = channel, .text = std::string(trim_trailing(text))});
}

// --- Report::clear ----------------------------------------------------------
/**
 * @brief Removes all messages and output lines.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void Report::clear() noexcept {
  messages_.clear();
  lines_.clear();
}

} // namespace xnl4v5
