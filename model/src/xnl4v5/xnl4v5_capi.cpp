/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_capi.cpp
 * @brief Implementation of the C interface of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details The interface and its single instance are described in
 * xnl4v5_capi.h. All functions catch exceptions (allocation failures), since
 * they are called from Fortran: xnl_init_cpp then returns 8, xnl_main_cpp
 * returns 1, and the error EXCEPTION is added to the report if possible.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

// Local
#include "xnl4v5_capi.h"
#include "xnl4v5.h"
#include "xnl4v5_report.h"

// System
#include <algorithm>
#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace {

// --- Library ----------------------------------------------------------------
/**
 * @brief The instance of the library and the pending configuration entries.
 */
struct Library {
  xnl4v5::Xnl xnl;           ///< The instance (former module m_xnldata).
  xnl4v5::ConfigFile config; ///< Entries for the next xnl_init_cpp.
};

// --- library ----------------------------------------------------------------
/**
 * @brief The single instance of the C interface.
 * @return The instance.
 */
Library &library() {
  static Library instance;
  return instance;
}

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
  return xnl4v5::trim_trailing(
      std::string_view(text, static_cast<std::size_t>(length)));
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

// --- array ------------------------------------------------------------------
/**
 * @brief View of a Fortran array argument.
 * @param data The values (may be null for size 0).
 * @param size Number of values.
 * @return The view (empty for a null pointer or a size below 1).
 */
template <typename T>
std::span<T> array(T *const data, const int size) noexcept {
  if (data == nullptr || size <= 0) {
    return {};
  }
  return std::span<T>(data, static_cast<std::size_t>(size));
}

// --- report_exception -------------------------------------------------------
/**
 * @brief Adds the error EXCEPTION to the report, if possible.
 * @param routine Name of the routine.
 */
void report_exception(const std::string_view routine) noexcept {
  try {
    library().xnl.report().add_message(xnl4v5::Severity::kError, "EXCEPTION",
                                       "Exception (allocation failure)",
                                       routine);
  } catch (...) {
    return;
  }
}

/// Return code of xnl_init_cpp for an exception.
constexpr int kInitException = 8;

} // namespace

// --- C-compatible ABI interfaces for host models ----------------------------
extern "C" {

// --- xnl_config_entry_add_cpp -----------------------------------------------
/**
 * @brief Adds an entry of the configuration file for the next xnl_init_cpp.
 * @param key The key (not null-terminated, trailing blanks are ignored).
 * @param key_length Length of key.
 * @param value The value.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void xnl_config_entry_add_cpp(const char *const key, const int key_length,
                              const float value) noexcept {
  try {
    library().config.entries.push_back(xnl4v5::ConfigEntry{
        .key = std::string(fortran_text(key, key_length)),
        .value = value,
    });
  } catch (...) {
    return;
  }
}

// --- xnl_init_cpp -----------------------------------------------------------
/**
 * @brief Initialization (XNL_INIT), see xnl4v5_capi.h.
 * @param sigma Radian frequencies.
 * @param dird Directions in degrees.
 * @param nsigma Number of frequencies.
 * @param ndir Number of directions.
 * @param pftail Power of the spectral tail of E(f).
 * @param x_grav Acceleration of gravity.
 * @param depth Depths of the interaction grids.
 * @param ndepth Number of depths.
 * @param iquad Method.
 * @param iqgrid Spectral grid.
 * @param iproc Process number.
 * @param config_found 1 if the configuration file exists.
 * @return The error code IERR of Xnl::init.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int xnl_init_cpp(const float *const sigma, const float *const dird,
                 const int nsigma, const int ndir, const float pftail,
                 const float x_grav, const float *const depth, const int ndepth,
                 const int iquad, const int iqgrid, const int iproc,
                 const int config_found) noexcept {
  try {
    Library &lib = library();
    lib.config.found = config_found != 0;
    xnl4v5::InitInput input{
        .sigma = array(sigma, nsigma),
        .direction_deg = array(dird, ndir),
        .tail_power = pftail,
        .gravity = x_grav,
        .depths = array(depth, ndepth),
        .iquad = iquad,
        .grid_type = iqgrid,
        .process = iproc,
        .config = std::move(lib.config),
    };
    lib.config = xnl4v5::ConfigFile{};
    return lib.xnl.init(input);
  } catch (...) {
    report_exception("xnl_init");
    return kInitException;
  }
}

// --- xnl_main_cpp -----------------------------------------------------------
/**
 * @brief Transfer and diagonal term (XNL_MAIN), see xnl4v5_capi.h.
 * @param aspec Action density spectrum (nsig, ndir).
 * @param sigma Radian frequencies.
 * @param angle Directions in radians.
 * @param nsig Number of frequencies.
 * @param ndir Number of directions.
 * @param depth Water depth.
 * @param iquad Method.
 * @param[out] xnl Transfer (nsig, ndir).
 * @param[out] diag Diagonal term (nsig, ndir).
 * @param iproc Process number.
 * @return The number of errors IERR of Xnl::compute.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int xnl_main_cpp(const float *const aspec, const float *const sigma,
                 const float *const angle, const int nsig, const int ndir,
                 const float depth, const int iquad, float *const xnl,
                 float *const diag, const int iproc) noexcept {
  try {
    const int num_values = nsig > 0 && ndir > 0 ? nsig * ndir : 0;
    return library().xnl.compute(
        array(aspec, num_values), array(sigma, nsig), array(angle, ndir), depth,
        iquad, iproc, array(xnl, num_values), array(diag, num_values));
  } catch (...) {
    report_exception("xnl_main");
    return 1;
  }
}

// --- xnl_message_count_cpp --------------------------------------------------
/**
 * @brief Number of messages in the report.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
int xnl_message_count_cpp() noexcept {
  return static_cast<int>(library().xnl.report().messages().size());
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
 * @date Last update: 2026-12-02
 */
int xnl_message_get_cpp(const int index, int *const severity, char *const name,
                        const int name_length, char *const text,
                        const int text_length, char *const trace,
                        const int trace_length) noexcept {
  *severity = 0;
  copy_padded({}, name, name_length);
  copy_padded({}, text, text_length);
  copy_padded({}, trace, trace_length);
  const std::span<const xnl4v5::Message> messages =
      library().xnl.report().messages();
  if (index < 1 || static_cast<std::size_t>(index) > messages.size()) {
    return 0;
  }
  const xnl4v5::Message &message =
      messages[static_cast<std::size_t>(index) - 1U];
  *severity = static_cast<int>(message.severity);
  copy_padded(message.name, name, name_length);
  copy_padded(message.text, text, text_length);
  copy_padded(message.trace, trace, trace_length);
  return static_cast<int>(message.extra.size());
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
 * @date Last update: 2026-12-02
 */
void xnl_message_line_get_cpp(const int index, const int line_index,
                              char *const line,
                              const int line_length) noexcept {
  copy_padded({}, line, line_length);
  const std::span<const xnl4v5::Message> messages =
      library().xnl.report().messages();
  if (index < 1 || line_index < 1 ||
      static_cast<std::size_t>(index) > messages.size()) {
    return;
  }
  const xnl4v5::Message &message =
      messages[static_cast<std::size_t>(index) - 1U];
  const auto line_number = static_cast<std::size_t>(line_index) - 1U;
  if (line_number < message.extra.size()) {
    copy_padded(message.extra[line_number], line, line_length);
  }
}

// --- xnl_output_count_cpp ---------------------------------------------------
/**
 * @brief Number of output lines in the report.
 * @return The number of output lines.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int xnl_output_count_cpp() noexcept {
  return static_cast<int>(library().xnl.report().lines().size());
}

// --- xnl_output_get_cpp -----------------------------------------------------
/**
 * @brief Copies an output line into a blank-padded buffer.
 * @param index 1-based index of the line.
 * @param[out] line The line (blank for an invalid index).
 * @param line_length Length of the buffer line.
 * @return The channel of the line (1 log, 2 print, 3 screen), 0 for an
 * invalid index.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int xnl_output_get_cpp(const int index, char *const line,
                       const int line_length) noexcept {
  copy_padded({}, line, line_length);
  const std::span<const xnl4v5::OutputLine> lines =
      library().xnl.report().lines();
  if (index < 1 || static_cast<std::size_t>(index) > lines.size()) {
    return 0;
  }
  const xnl4v5::OutputLine &output =
      lines[static_cast<std::size_t>(index) - 1U];
  copy_padded(output.text, line, line_length);
  return static_cast<int>(output.channel);
}

// --- xnl_report_clear_cpp ---------------------------------------------------
/**
 * @brief Removes all messages and output lines from the report.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-02
 */
void xnl_report_clear_cpp() noexcept { library().xnl.report().clear(); }

} // extern "C"
