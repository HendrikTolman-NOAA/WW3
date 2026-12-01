/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_messages.h
 * @brief Declarations of the message log of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details Declares the message log of the Xnl library (warnings and errors),
 * and its C-compatible interface. Each warning and error is added to the log
 * when it occurs (by Q_ERROR in mod_xnl4v5.f90), with its name, message,
 * additional lines and the trace of the Xnl routines. The host model reads
 * and clears the log after each call of the library: in WAVEWATCH III, INSNL2
 * after XNL_INIT and W3SNL2 after XNL_MAIN print the messages and stop the
 * model after an error. The Xnl library is kept as a separate library
 * (namespace xnl4v5, CMake target xnl4v5_lib). Implementations are in
 * xnl4v5_messages.cpp.
 *
 * This is the first part of the messages and logging of the Xnl library
 * (before the logging design of WAVEWATCH IV). The error file of the Xnl
 * library (xnl4v5.err) is still written by Q_ERROR as before. The log is a
 * single log of the library, protected by a mutex, as the Xnl library itself
 * keeps its state in a Fortran module.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */

#ifndef XNL4V5_MESSAGES_H
#define XNL4V5_MESSAGES_H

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

// --- add_message ------------------------------------------------------------
/**
 * @brief Adds a message to the log.
 * @param message The message.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void add_message(Message message);

// --- add_message_line -------------------------------------------------------
/**
 * @brief Adds an additional line to the last message of the log.
 * @param line The line (ignored if the log is empty).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void add_message_line(std::string_view line);

// --- message_count ----------------------------------------------------------
/**
 * @brief Number of messages in the log.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] std::size_t message_count();

// --- get_message ------------------------------------------------------------
/**
 * @brief Copy of a message of the log.
 * @param index 0-based index of the message.
 * @return The message, or no value for an index outside the log.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] std::optional<Message> get_message(std::size_t index);

// --- clear_messages ---------------------------------------------------------
/**
 * @brief Removes all messages from the log.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void clear_messages();

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Adds a message to the log (Q_ERROR).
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
 * @brief Number of messages in the log.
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
 * @brief Removes all messages from the log.
 */
void xnl_message_clear_cpp() noexcept;

} // extern "C"

#endif // XNL4V5_MESSAGES_H
