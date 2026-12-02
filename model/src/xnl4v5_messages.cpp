/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_messages.cpp
 * @brief Implementation of the message log of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details The log, its use and its C-compatible interface are described in
 * xnl4v5_messages.h. The C interfaces catch all exceptions (allocation
 * failures), since they are called from Fortran; a message that cannot be
 * stored is dropped.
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

// Local
#include "xnl4v5_messages.h"

// System
#include <algorithm>
#include <cstddef>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace xnl4v5 {

namespace {

// --- MessageLog -------------------------------------------------------------
/**
 * @brief The message log of the library, with its mutex.
 */
struct MessageLog {
  std::mutex mutex;              ///< Protects messages.
  std::vector<Message> messages; ///< Messages in the order of occurrence.
};

// --- message_log ------------------------------------------------------------
/**
 * @brief The single message log of the library.
 * @return The log.
 */
MessageLog &message_log() {
  static MessageLog log;
  return log;
}

} // namespace

// --- add_message ------------------------------------------------------------
/**
 * @brief Adds a message to the log.
 * @param message The message.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void add_message(Message message) {
  MessageLog &log = message_log();
  const std::scoped_lock lock(log.mutex);
  log.messages.push_back(std::move(message));
}

// --- add_message_line -------------------------------------------------------
/**
 * @brief Adds an additional line to the last message of the log.
 * @param line The line (ignored if the log is empty).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void add_message_line(const std::string_view line) {
  MessageLog &log = message_log();
  const std::scoped_lock lock(log.mutex);
  if (!log.messages.empty()) {
    log.messages.back().extra.emplace_back(line);
  }
}

// --- message_count ----------------------------------------------------------
/**
 * @brief Number of messages in the log.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
std::size_t message_count() {
  MessageLog &log = message_log();
  const std::scoped_lock lock(log.mutex);
  return log.messages.size();
}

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
std::optional<Message> get_message(const std::size_t index) {
  MessageLog &log = message_log();
  const std::scoped_lock lock(log.mutex);
  if (index >= log.messages.size()) {
    return std::nullopt;
  }
  return log.messages[index];
}

// --- clear_messages ---------------------------------------------------------
/**
 * @brief Removes all messages from the log.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void clear_messages() {
  MessageLog &log = message_log();
  const std::scoped_lock lock(log.mutex);
  log.messages.clear();
}

} // namespace xnl4v5

namespace {

// --- fortran_text -----------------------------------------------------------
/**
 * @brief View of a Fortran character argument without trailing blanks.
 * @param text Characters (not null-terminated, may be null for length 0).
 * @param length Number of characters.
 * @return The view, without trailing blanks (Fortran TRIM).
 */
std::string_view fortran_text(const char *const text,
                              const int length) noexcept {
  if (text == nullptr || length <= 0) {
    return {};
  }
  std::string_view view(text, static_cast<std::size_t>(length));
  while (!view.empty() && view.back() == ' ') {
    view.remove_suffix(1U);
  }
  return view;
}

// --- copy_padded ------------------------------------------------------------
/**
 * @brief Copies a text into a blank-padded Fortran character buffer.
 * @param text The text (truncated to the buffer).
 * @param buffer The buffer (may be null for length 0).
 * @param length Length of the buffer.
 */
void copy_padded(const std::string_view text, char *const buffer,
                 const int length) noexcept {
  if (buffer == nullptr || length <= 0) {
    return;
  }
  const std::span<char> target(buffer, static_cast<std::size_t>(length));
  std::ranges::fill(target, ' ');
  std::ranges::copy(text.substr(0, target.size()), target.begin());
}

} // namespace

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- xnl_message_add_cpp ----------------------------------------------------
/**
 * @brief Adds a message to the log (Q_ERROR).
 * @param severity 1 warning, 2 error.
 * @param name Name of the error (not null-terminated).
 * @param name_length Length of name.
 * @param text Message (not null-terminated).
 * @param text_length Length of text.
 * @param trace Trace of the Xnl routines (not null-terminated).
 * @param trace_length Length of trace.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void xnl_message_add_cpp(const int severity, const char *const name,
                         const int name_length, const char *const text,
                         const int text_length, const char *const trace,
                         const int trace_length) noexcept {
  try {
    xnl4v5::add_message(xnl4v5::Message{
        .severity = severity == 1 ? xnl4v5::Severity::kWarning
                                  : xnl4v5::Severity::kError,
        .name = std::string(fortran_text(name, name_length)),
        .text = std::string(fortran_text(text, text_length)),
        .extra = {},
        .trace = std::string(fortran_text(trace, trace_length)),
    });
  } catch (...) {
    // The message is dropped if it cannot be stored
    return;
  }
}

// --- xnl_message_line_cpp ---------------------------------------------------
/**
 * @brief Adds an additional line to the last message.
 * @param line The line (not null-terminated).
 * @param line_length Length of line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void xnl_message_line_cpp(const char *const line,
                          const int line_length) noexcept {
  try {
    xnl4v5::add_message_line(fortran_text(line, line_length));
  } catch (...) {
    // The line is dropped if it cannot be stored
    return;
  }
}

// --- xnl_message_count_cpp --------------------------------------------------
/**
 * @brief Number of messages in the log.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_message_count_cpp() noexcept {
  try {
    return static_cast<int>(xnl4v5::message_count());
  } catch (...) {
    return 0;
  }
}

// --- xnl_message_get_cpp ----------------------------------------------------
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
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_message_get_cpp(const int index, int *const severity, char *const name,
                        const int name_length, char *const text,
                        const int text_length, char *const trace,
                        const int trace_length) noexcept {
  *severity = 0;
  copy_padded({}, name, name_length);
  copy_padded({}, text, text_length);
  copy_padded({}, trace, trace_length);
  try {
    if (index < 1) {
      return 0;
    }
    const std::optional<xnl4v5::Message> message =
        xnl4v5::get_message(static_cast<std::size_t>(index - 1));
    if (!message) {
      return 0;
    }
    *severity = static_cast<int>(message->severity);
    copy_padded(message->name, name, name_length);
    copy_padded(message->text, text, text_length);
    copy_padded(message->trace, trace, trace_length);
    return static_cast<int>(message->extra.size());
  } catch (...) {
    return 0;
  }
}

// --- xnl_message_line_get_cpp -----------------------------------------------
/**
 * @brief Copies an additional line of a message into a blank-padded buffer.
 * @param index 1-based index of the message.
 * @param line_index 1-based index of the line.
 * @param[out] line The line (blank for invalid indices).
 * @param line_length Length of the buffer line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void xnl_message_line_get_cpp(const int index, const int line_index,
                              char *const line,
                              const int line_length) noexcept {
  copy_padded({}, line, line_length);
  try {
    if (index < 1 || line_index < 1) {
      return;
    }
    const std::optional<xnl4v5::Message> message =
        xnl4v5::get_message(static_cast<std::size_t>(index - 1));
    const auto line_number = static_cast<std::size_t>(line_index - 1);
    if (message && line_number < message->extra.size()) {
      copy_padded(message->extra[line_number], line, line_length);
    }
  } catch (...) {
    return;
  }
}

// --- xnl_message_clear_cpp --------------------------------------------------
/**
 * @brief Removes all messages from the log.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
void xnl_message_clear_cpp() noexcept {
  try {
    xnl4v5::clear_messages();
  } catch (...) {
    return;
  }
}

} // extern "C"
