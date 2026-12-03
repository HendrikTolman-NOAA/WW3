/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NL2_ww3.cpp
 * @brief Implementation of the interface routines of the exact nonlinear
 * interactions (NL2, WRT method of the Xnl library) for WAVEWATCH IV (WW4).
 * @details Implementation of the WAVEWATCH III (WW3) interface routines INSNL2
 * and W3SNL2 of w3snl2md.F90 and their C interface (declarations in NL2_ww3.h).
 * The routines, the conversion of the spectra and the single Xnl instance of
 * the C interface are described below. All C interfaces catch exceptions
 * (allocation failures), since they are called from Fortran: insnl2_cpp then
 * returns 8, w3snl2_cpp returns 1, and the error EXCEPTION is added to the
 * report if possible. The order of all floating point operations follows
 * w3snl2md.F90.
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
 *   (see xnl4v5_init.cpp).
 * - There is one Xnl instance. INSNL2 initializes it each time a model
 *   definition file is read, so that with several grids (ww3_multi) the setup
 *   of the last grid is used for all grids, which is wrong if the spectral
 *   grids differ.
 *
 * References (the method is implemented in the Xnl library, see
 * model/src/xnl4v5/, whose files give the same references):
 * - Hasselmann, K., 1962: On the non-linear energy transfer in a gravity wave
 *   spectrum, Part 1. General theory. J. Fluid Mech., 12, 481-500.
 * - Hasselmann, K., 1963: On the non-linear energy transfer in a gravity wave
 *   spectrum, Part 2. Conservation theory, wave-particle correspondence,
 *   irreversibility. J. Fluid Mech., 15, 273-281.
 * - Hasselmann, K., 1963: On the non-linear energy transfer in a gravity wave
 *   spectrum, Part 3. Evaluation of energy flux and sea-swell interactions
 *   for a Neuman spectrum. J. Fluid Mech., 15, 385-398.
 * - Webb, D. J., 1978: Non-linear transfers between sea waves. Deep-Sea
 *   Res., 25, 279-298.
 * - Herterich, K. and K. Hasselmann, 1980: A similarity relation for the
 *   nonlinear energy transfer in a finite-depth gravity-wave spectrum. J.
 *   Fluid Mech., 97, 215-224.
 * - Tracy, B. and D. T. Resio, 1982: Theory and calculation of the nonlinear
 *   energy transfer between sea waves in deep water. WES Report 11, US Army
 *   Corps of Engineers.
 * - Resio, D. T. and W. Perrie, 1991: A numerical study of nonlinear energy
 *   fluxes due to wave-wave interactions. Part 1: Methodology and basic
 *   results. J. Fluid Mech., 223, 603-629.
 * - Komen, G. J., L. Cavaleri, M. Donelan, K. Hasselmann, S. Hasselmann and
 *   P. A. E. M. Janssen, 1994: Dynamics and Modelling of Ocean Waves.
 *   Cambridge University Press (WAM depth scaling).
 * - van Vledder, G. Ph., 2000: Improved method for obtaining the integration
 *   space for the computation of nonlinear quadruplet wave-wave interaction.
 *   Proceedings of the 6th International Workshop on Wave Forecasting and
 *   Hindcasting, 418-431.
 * - van Vledder, G. Ph., 2002: Improved parameterizations of nonlinear four
 *   wave interactions for application in operational wave prediction models.
 *   Report 151a, Alkyon, The Netherlands.
 * - van Vledder, G. Ph., 2002: A subroutine version of the Webb/Resio/Tracy
 *   method for the computation of nonlinear quadruplet interactions in a
 *   wind-wave spectrum. Report 151b, Alkyon, The Netherlands.
 * - van Vledder, G. Ph., 2006: The WRT method for the computation of
 *   non-linear four-wave interactions in discrete spectral wave models.
 *   Coastal Eng., 53, 223-242.
 * - WAVEWATCH III Development Group, WAVEWATCH III user manual, section NL2.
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
 * @date Last update: 2026-12-03
 */

// Local
#include "NL2_ww3.h"

// Library
#include "xnl4v5.h"
#include "xnl4v5_report.h"

// System
#include <algorithm>
#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ww4_nl2 {

namespace {

/// Spectral grid of WW3 for the Xnl library: full circle (IGRD of INSNL2).
constexpr int kFullCircle = 3;

} // namespace

// --- init_insnl2 ------------------------------------------------------------
/**
 * @brief Initialization of the exact interactions (INSNL2).
 * @details Translation of section 3 of INSNL2: XNL_INIT is called with the
 * WW3 frequencies and directions, the tail power, the gravity, the depths of
 * the interaction grids, the method IQTPE, IGRD = 3 and the process number.
 * Possible bug (kept): the directions are in radians, XNL_INIT expects
 * degrees (no effect for IGRD = 3).
 * @param xnl The Xnl instance.
 * @param settings The WW3 settings.
 * @param config Entries of the configuration file xnl4v5.cfg.
 * @return The error code IERR of xnl4v5::Xnl::init (0 on success).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSNL2 (w3snl2md.F90) by Hendrik
 * L. Tolman and Gerbrant Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int init_insnl2(xnl4v5::Xnl &xnl, const InitSettings &settings,
                const xnl4v5::ConfigFile &config) {
  const xnl4v5::InitInput input{
      .sigma = settings.radian_frequency,
      .direction_deg = settings.direction, // possible bug (kept): radians
      .tail_power = settings.tail_power,
      .gravity = settings.gravity,
      .depths = settings.depths,
      .iquad = settings.method,
      .grid_type = kFullCircle,
      .process = settings.process,
      .config = config,
  };
  return xnl.init(input);
}

// --- compute_w3snl2 ---------------------------------------------------------
/**
 * @brief Exact nonlinear interactions for one spatial point (W3SNL2).
 * @details Translation of W3SNL2: the action density N(k,theta) = A(ITH,IK)
 * is converted to the action density A2(IK,ITH) = A(ITH,IK) / CG(IK) of the
 * Xnl library, XNL_MAIN computes the transfer S2 and the diagonal term D2,
 * and, without errors, S(ITH,IK) = S2(IK,ITH) * CG(IK) and D(ITH,IK) =
 * D2(IK,ITH).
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
 * @author Code Heritage: Converted from WW3 W3SNL2 (w3snl2md.F90) by Hendrik
 * L. Tolman and Gerbrant Ph. van Vledder.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int compute_w3snl2(xnl4v5::Xnl &xnl,
                   const std::span<const float> action_density,
                   const std::span<const float> group_velocity,
                   const float depth,
                   const std::span<const float> radian_frequency,
                   const std::span<const float> direction, const int method,
                   const int process, const std::span<float> source_term,
                   const std::span<float> diagonal_term) {
  const std::size_t nk = radian_frequency.size();
  const std::size_t nth = direction.size();

  // 1. Convert input spectrum (action sigma spectrum, reversed indices)
  std::vector<float> a2(nk * nth);
  for (std::size_t ik = 0; ik < nk; ++ik) {
    for (std::size_t ith = 0; ith < nth; ++ith) {
      a2[ik + (nk * ith)] =
          action_density[ith + (nth * ik)] / group_velocity[ik];
    }
  }

  // 2. Call exact interaction routines (XNL_MAIN)
  std::vector<float> s2(nk * nth);
  std::vector<float> d2(nk * nth);
  const int ierr = xnl.compute(a2, radian_frequency, direction, depth, method,
                               process, s2, d2);

  // 3. Pack results in proper format
  if (ierr == 0) {
    for (std::size_t ik = 0; ik < nk; ++ik) {
      for (std::size_t ith = 0; ith < nth; ++ith) {
        source_term[ith + (nth * ik)] =
            s2[ik + (nk * ith)] * group_velocity[ik];
        diagonal_term[ith + (nth * ik)] = d2[ik + (nk * ith)];
      }
    }
  }
  return ierr;
}

} // namespace ww4_nl2

namespace {

// --- Library ----------------------------------------------------------------
/**
 * @brief The Xnl instance of the C interface and the pending configuration.
 */
struct Library {
  xnl4v5::Xnl xnl;           ///< The instance (former module m_xnldata).
  xnl4v5::ConfigFile config; ///< Entries for the next insnl2_cpp.
};

// --- library ----------------------------------------------------------------
/**
 * @brief The single instance of the C interface (see file description).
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

/// Return code of insnl2_cpp for an exception (as xnl4v5::kInitMemory).
constexpr int kInitException = xnl4v5::kInitMemory;

} // namespace

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- nl2_config_entry_add_cpp -----------------------------------------------
/**
 * @brief Adds an entry of the configuration file for the next insnl2_cpp.
 * @param key The key (not null-terminated, trailing blanks are ignored).
 * @param key_length Length of key.
 * @param value The value.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void nl2_config_entry_add_cpp(const char *const key, const int key_length,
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

// --- insnl2_cpp -------------------------------------------------------------
/**
 * @brief Initialization (INSNL2), see file description.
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
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int insnl2_cpp(const float *const SIG, const float *const TH, const int NK,
               const int NTH, const float NLTAIL, const float GRAV,
               const float *const DPTHNL, const int NDPTHS, const int IQTPE,
               const int IAPROC, const int CFGFOUND) noexcept {
  try {
    Library &lib = library();
    xnl4v5::ConfigFile config = std::move(lib.config);
    lib.config = xnl4v5::ConfigFile{};
    config.found = CFGFOUND != 0;
    const ww4_nl2::InitSettings settings{
        .radian_frequency = array(SIG, NK),
        .direction = array(TH, NTH),
        .tail_power = NLTAIL,
        .gravity = GRAV,
        .depths = array(DPTHNL, NDPTHS),
        .method = IQTPE,
        .process = IAPROC,
    };
    return ww4_nl2::init_insnl2(lib.xnl, settings, config);
  } catch (...) {
    report_exception("insnl2");
    return kInitException;
  }
}

// --- w3snl2_cpp -------------------------------------------------------------
/**
 * @brief Source term for one spatial point (W3SNL2), see file description.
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
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int w3snl2_cpp(const float *const A, const float *const CG, const float DEPTH,
               const int NTH, const int NK, const float *const SIG,
               const float *const TH, const int IQTPE, const int IAPROC,
               float *const S, float *const D) noexcept {
  try {
    const int nspec = NTH > 0 && NK > 0 ? NTH * NK : 0;
    return ww4_nl2::compute_w3snl2(
        library().xnl, array(A, nspec), array(CG, NK), DEPTH, array(SIG, NK),
        array(TH, NTH), IQTPE, IAPROC, array(S, nspec), array(D, nspec));
  } catch (...) {
    report_exception("w3snl2");
    return 1;
  }
}

// --- nl2_message_count_cpp --------------------------------------------------
/**
 * @brief Number of messages in the report of the Xnl library.
 * @return The number of messages.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int nl2_message_count_cpp() noexcept {
  return static_cast<int>(library().xnl.report().messages().size());
}

// --- nl2_message_get_cpp ----------------------------------------------------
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
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int nl2_message_get_cpp(const int index, int *const severity, char *const name,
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

// --- nl2_message_line_get_cpp -----------------------------------------------
/**
 * @brief Copies an additional line of a message into a blank-padded buffer.
 * @param index 1-based index of the message.
 * @param line_index 1-based index of the line.
 * @param[out] line The line (blank for invalid indices).
 * @param line_length Length of the buffer line.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void nl2_message_line_get_cpp(const int index, const int line_index,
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

// --- nl2_output_count_cpp ---------------------------------------------------
/**
 * @brief Number of output lines in the report of the Xnl library.
 * @return The number of output lines.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int nl2_output_count_cpp() noexcept {
  return static_cast<int>(library().xnl.report().lines().size());
}

// --- nl2_output_get_cpp -----------------------------------------------------
/**
 * @brief Copies an output line into a blank-padded buffer.
 * @param index 1-based index of the line.
 * @param[out] line The line (blank for an invalid index).
 * @param line_length Length of the buffer line.
 * @return The channel of the line (1 log, 2 print, 3 screen), 0 for an
 * invalid index.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
int nl2_output_get_cpp(const int index, char *const line,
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

// --- nl2_report_clear_cpp ---------------------------------------------------
/**
 * @brief Removes all messages and output lines from the report.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
void nl2_report_clear_cpp() noexcept { library().xnl.report().clear(); }

} // extern "C"
