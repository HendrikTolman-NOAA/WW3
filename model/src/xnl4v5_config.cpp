/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_config.cpp
 * @brief Implementation of the configuration of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details Pure C++20 translation of the configuration of the Xnl library by
 * G. Ph. van Vledder (Q_SETCONFIG, Q_CHKCONFIG and the computation of KLOCUS
 * in XNL_INIT), with C-compatible interfaces called from mod_xnl4v5.f90.
 * Fifth stage of the translation of the Xnl library, which is kept as a
 * separate library (namespace xnl4v5, CMake target xnl4v5_lib). The
 * routines, the changes from the Fortran code, and the parts of the WW3 code
 * that are kept for review are described in xnl4v5_config.h. The possible
 * bugs that are kept are also marked with a "Possible bug" comment at the
 * corresponding lines of code below.
 *
 * Attribution: original Xnl library (GurboQuad version 5.03), 1999-2003,
 * Gerbrant Ph. van Vledder, ALKYON Hydraulic Consultancy & Research. No
 * separate copyright statement was included in the original source. The
 * author shared the code through WAVEWATCH III (WW3) before WW3 was licensed;
 * the history of the code is documented in the WW3 repository.
 *
 * The C++ code is a straight translation of the Fortran code, without further
 * development or refactoring of the method: the computations and their order
 * are unchanged, and the results are bitwise identical to those of the
 * Fortran code. The code is only organized in C++ functions and structures
 * as required by the C++ coding rules, and variables that were computed but
 * not used are omitted.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from the Xnl library by Gerbrant Ph. van
 * Vledder: mod_xnl4v5.f90 (Q_SETCONFIG, Q_CHKCONFIG and part of XNL_INIT),
 * as included in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */

// Local
#include "xnl4v5_config.h"

// System
#include <algorithm>
#include <array>
#include <climits>
#include <cstddef>
#include <span>
#include <string_view>
#include <vector>

namespace xnl4v5 {

namespace {

// --- Constants --------------------------------------------------------------
/// Name of the configuration errors (ERR_NAME of Q_ERROR).
constexpr std::string_view kConfigError = "CONFIG";

/// Upper limit of the power of the spectral tail.
constexpr float kMaximumTail = -1.0F;

/// Smallest preferred number of points on a locus.
constexpr int kMinimumNlocus = 6;

/// Range of the half width of a sector grid in degrees.
constexpr float kMinimumSector = 40.0F;
constexpr float kMaximumSector = 180.0F; ///< See kMinimumSector.

/// Default settings of Q_SETCONFIG.
constexpr int kDefaultNlocus = 30;
constexpr int kDefaultFacmax = 2;        ///< ID_FACMAX.
constexpr int kDefaultLocus = 2;         ///< IQ_LOCUS.
constexpr float kDefaultKrat = 2.5F;     ///< QF_KRAT.
constexpr float kDefaultDmax = 75.0F;    ///< QF_DMAX.
constexpr float kDefaultFrac = 0.1F;     ///< QF_FRAC.
constexpr float kDefaultSector = 120.0F; ///< Q_SECTOR.

/// Limits of int(rpar) that gfortran converts exactly (CVTTSS2SI).
constexpr float kIntLowerLimit = -2147483648.0F;
constexpr float kIntUpperLimit = 2147483648.0F; ///< See kIntLowerLimit.

// --- fortran_int ------------------------------------------------------------
/**
 * @brief Fortran INT of a real, as gfortran on x86-64.
 * @details Truncates toward zero. Values outside the range of int and NaN
 * give INT_MIN, as the CVTTSS2SI instruction used by gfortran.
 * @param value The value.
 * @return The truncated value.
 */
int fortran_int(const float value) noexcept {
  if (value >= kIntLowerLimit && value < kIntUpperLimit) {
    return static_cast<int>(value);
  }
  return INT_MIN;
}

// --- IntKey -----------------------------------------------------------------
/**
 * @brief Key of the configuration file for an integer setting.
 */
struct IntKey {
  std::string_view key;   ///< Key.
  int XnlConfig::*member; ///< Setting.
};

// --- RealKey ----------------------------------------------------------------
/**
 * @brief Key of the configuration file for a real setting.
 */
struct RealKey {
  std::string_view key;     ///< Key.
  float XnlConfig::*member; ///< Setting.
};

/// Real keys of Q_SETCONFIG. Possible bug: DEPTH and SECTOR are overwritten
/// before use. The depths that overwrite DEPTH come from WW3, where the
/// depths of namelist ANL2 are discarded (possible bug in w3gridmd.F90, see
/// xnl4v5_config.h).
constexpr std::array kRealKeys{
    RealKey{.key = "DEPTH", .member = &XnlConfig::q_depth},
    RealKey{.key = "DSTEP", .member = &XnlConfig::q_dstep},
    RealKey{.key = "F_DMAX", .member = &XnlConfig::qf_dmax},
    RealKey{.key = "F_KRAT", .member = &XnlConfig::qf_krat},
    RealKey{.key = "F_FRAC", .member = &XnlConfig::qf_frac},
    RealKey{.key = "FMIN", .member = &XnlConfig::fqmin},
    RealKey{.key = "FMAX", .member = &XnlConfig::fqmax},
    RealKey{.key = "SECTOR", .member = &XnlConfig::q_sector},
};

/// Integer keys of Q_SETCONFIG (int(rpar)), except GEOM. INTEG, INTERP, T13,
/// TRANSF and XDIA are removed.
constexpr std::array kIntKeys{
    IntKey{.key = "NLOCUS", .member = &XnlConfig::nlocus0},
    IntKey{.key = "COMPACT", .member = &XnlConfig::iq_compact},
    IntKey{.key = "COUPLING", .member = &XnlConfig::iq_cple},
    IntKey{.key = "DISPER", .member = &XnlConfig::iq_disp},
    IntKey{.key = "FILT", .member = &XnlConfig::iq_filt},
    IntKey{.key = "GAULEG", .member = &XnlConfig::iq_gauleg},
    IntKey{.key = "GRID", .member = &XnlConfig::iq_grid},
    IntKey{.key = "LOCUS", .member = &XnlConfig::iq_locus},
    IntKey{.key = "LOGGING", .member = &XnlConfig::iq_log},
    IntKey{.key = "LUMPING", .member = &XnlConfig::iq_lump},
    IntKey{.key = "MAKE", .member = &XnlConfig::iq_make},
    IntKey{.key = "MODIFY", .member = &XnlConfig::iq_mod},
    IntKey{.key = "PRINT", .member = &XnlConfig::iq_prt},
    IntKey{.key = "SCREEN", .member = &XnlConfig::iq_screen},
    IntKey{.key = "SEARCH", .member = &XnlConfig::iq_search},
    IntKey{.key = "SYM", .member = &XnlConfig::iq_sym},
    IntKey{.key = "TEST", .member = &XnlConfig::iq_test},
    IntKey{.key = "TRACE", .member = &XnlConfig::iq_trace},
};

// --- outside ----------------------------------------------------------------
/**
 * @brief Test value < lower .or. value > upper of Q_CHKCONFIG.
 * @param value The value.
 * @param lower Lower limit.
 * @param upper Upper limit.
 * @return True if the value is outside the range.
 */
constexpr bool outside(const int value, const int lower,
                       const int upper) noexcept {
  return value < lower || value > upper;
}

// --- error ------------------------------------------------------------------
/**
 * @brief Configuration error without an extra line.
 * @param text The message.
 * @return The message record.
 */
ConfigMessage error(const std::string_view text) noexcept {
  return ConfigMessage{
      .name = kConfigError,
      .text = text,
      .extra_kind = ExtraLine::kNone,
      .extra = {},
      .num_values = 0,
      .values = {},
  };
}

// --- error_values -----------------------------------------------------------
/**
 * @brief Configuration error with an extra line with values.
 * @param text The message.
 * @param label Label of the extra line.
 * @param values The values (one or two).
 * @return The message record.
 */
ConfigMessage error_values(const std::string_view text,
                           const std::string_view label,
                           const std::span<const int> values) noexcept {
  ConfigMessage message{
      .name = kConfigError,
      .text = text,
      .extra_kind = ExtraLine::kValues,
      .extra = label,
      .num_values = static_cast<int>(values.size()),
      .values = {},
  };
  std::ranges::copy(values, message.values.begin());
  return message;
}

// --- check_options ----------------------------------------------------------
/**
 * @brief Checks of the integer options (first part of Q_CHKCONFIG).
 * @param config The settings.
 * @param[in,out] messages The errors found.
 */
void check_options(const XnlConfig &config,
                   std::vector<ConfigMessage> &messages) {
  if (config.qf_tail > kMaximumTail) {
    messages.push_back(error("Incorrect power of spectral: qf_tail"));
  }
  // Possible bug: IQ_CPLE = 3 is accepted, but not supported by X_CPLE
  if (outside(config.iq_cple, 1, 3)) {
    messages.push_back(
        error("Invalid option for coupling coefficient iq_cple"));
  }
  if (outside(config.iq_compact, 0, 1)) {
    messages.push_back(error("iq_compact /= 0,1"));
  }
  if (outside(config.iq_filt, 0, 1)) {
    messages.push_back(error("iq_filt /= 0,1"));
  }
  if (config.iq_gauleg < 0) {
    messages.push_back(error("iq_gauleg <0"));
  }
  if (outside(config.iq_geom, 0, 1)) {
    messages.push_back(error("iq_geom /= 0,1"));
  }
  // The check of IQ_INTERP is removed with IQ_INTERP
  if (config.iq_disp > 1 && config.iq_geom == 1) {
    const std::array values{config.iq_disp, config.iq_geom};
    messages.push_back(error_values("Invalid combination of iq_disp & iq_geom",
                                    "iq_disp iq_geom:", values));
  }
  if (config.iq_lump > 0 && config.iq_gauleg > 0) {
    const std::array values{config.iq_lump, config.iq_gauleg};
    messages.push_back(
        error_values("Lumping and Gauss-Legendre interpolation not together",
                     "iq_lump iq_gauleg:", values));
  }
  if (outside(config.iq_dscale, 0, 1)) {
    messages.push_back(error("Incorrect value for IQ_DSCALE, (0,1)"));
  }
  if (outside(config.iq_disp, 1, 2)) {
    messages.push_back(error("Incorrect value for IQ_DISP [DISP],(1,2) "));
  }
  if (outside(config.iq_grid, 1, 3)) {
    messages.push_back(error("Incorrect value for IQ_GRID, (1,2,3)"));
  }
  // Bug fixed: the check of IQ_INTEG (which tested IQ_MAKE > 3) is removed
  // with IQ_INTEG
  if (config.iq_log < 0) {
    messages.push_back(error("Incorrect value for IQ_LOG, (>=0) "));
  }
  // Possible bug: IQ_LOCUS = 0 is accepted, but no locus is computed
  if (outside(config.iq_locus, 0, 3)) {
    messages.push_back(error("Incorrect specifier for locus method"));
  }
}

// --- check_grid_options -----------------------------------------------------
/**
 * @brief Checks of the options of the grid generation and output (second
 * part of Q_CHKCONFIG).
 * @param config The settings.
 * @param[in,out] messages The errors found.
 */
void check_grid_options(const XnlConfig &config,
                        std::vector<ConfigMessage> &messages) {
  if (config.iq_lump < 0) {
    const std::array values{config.iq_lump};
    messages.push_back(
        error_values("Invalid value for iq_lump", "iq_lump:", values));
  }
  if (outside(config.iq_make, 1, 3)) {
    const std::array values{config.iq_make};
    messages.push_back(
        error_values("Invalid value for iq_make", "iq_make:", values));
  }
  if (outside(config.iq_mod, 0, 1)) {
    messages.push_back(error("Incorrect value for IQ_MOD [MOD] (0,1)"));
  }
  // Possible bug: KLOCUS is set after this check (zero in the first call)
  if (config.iq_mod == 0 && config.klocus < config.nlocus0) {
    ConfigMessage message = error("klocus < nlocus0");
    message.extra_kind = ExtraLine::kText;
    message.extra = "Lumping or Gauss-Integration enabled when IMOD=0";
    messages.push_back(message);
  }
  if (config.iq_prt < 0) {
    messages.push_back(error("Incorrect value for IQ_PRT, (>=0) "));
  }
  if (outside(config.iq_sym, 0, 1)) {
    messages.push_back(error("Incorrect value of IQ_SYM /=[0,1]"));
  }
  if (config.iq_test < 0) {
    messages.push_back(error("Incorrect value for IQ_TEST, (>=0) "));
  }
  // The check of IQ_TRF is removed with IQ_TRF
}

// --- check_parameters -------------------------------------------------------
/**
 * @brief Checks of the parameters (last part of Q_CHKCONFIG).
 * @param config The settings.
 * @param[in,out] messages The errors found.
 */
void check_parameters(const XnlConfig &config,
                      std::vector<ConfigMessage> &messages) {
  if (config.fqmin < 0.0F) {
    messages.push_back(error("Incorrect value for FQMIN"));
  }
  if (config.fqmax < 0.0F) {
    messages.push_back(error("Incorrect value for FQMAX"));
  }
  if (config.fqmax <= config.fqmin) {
    messages.push_back(error("fmax <= fmin"));
  }
  // Possible bug: the messages state "< 0" for the test < 1, and NKQ for NAQ
  if (config.nkq < 1) {
    messages.push_back(error("Number of wave numbers NKQ < 0"));
  }
  if (config.naq < 1) {
    messages.push_back(error("Number of directions NKQ < 0"));
  }
  if (config.nlocus0 < kMinimumNlocus) {
    messages.push_back(
        error("Preferred number of points on locus NLOCUS0 < 6"));
  }
  if (config.q_sector < kMinimumSector || config.q_sector > kMaximumSector) {
    messages.push_back(error("Sector too small (<40) or too large (>180)"));
  }
}

} // namespace

// --- apply_default_settings -------------------------------------------------
/**
 * @brief Sets the default settings and the settings of IQUAD (Q_SETCONFIG).
 * @details Translation of the first part of Q_SETCONFIG of mod_xnl4v5.f90.
 * The general defaults are set first. For IQUAD = 1 (deep water), 2 (deep
 * water with WAM depth scaling) and 3 (finite depth), the dispersion
 * relation, coupling coefficient and depth scaling are set; geometric
 * scaling is always off. The defaults of IQ_INTERP, IQ_T13 and IQ_TRF are
 * removed with these settings.
 *
 * Kept as in the WW3 code (please review): for an invalid IQUAD, the
 * general defaults are set, and the error reported by Q_SETCONFIG states
 * "default settings", but the initialization stops. XNL_INIT checks IQUAD
 * before, so that this does not occur.
 * @param iquad Type of computation.
 * @param[in,out] config The settings.
 * @return False for an invalid IQUAD.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SETCONFIG by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
bool apply_default_settings(const int iquad, XnlConfig &config) noexcept {
  config.nlocus0 = kDefaultNlocus;
  config.id_facmax = kDefaultFacmax;
  config.iq_filt = 1;
  config.iq_gauleg = 0;
  config.iq_locus = kDefaultLocus;
  config.iq_lump = 0;
  config.iq_make = 1;
  config.iq_mod = 1;
  config.iq_compact = 1;
  config.iq_search = 0;
  config.iq_sym = 1;
  config.qf_krat = kDefaultKrat;
  config.qf_dmax = kDefaultDmax;
  config.qf_frac = kDefaultFrac;
  config.q_sector = kDefaultSector;

  switch (iquad) {
  case 1: // deep water
    config.iq_geom = 0;
    config.iq_dscale = 0;
    config.iq_disp = 1;
    config.iq_cple = 1;
    return true;
  case 2: // deep water with WAM depth scaling
    config.iq_geom = 0;
    config.iq_dscale = 1;
    config.iq_disp = 1;
    config.iq_cple = 1;
    return true;
  case 3: // finite depth
    config.iq_dscale = 0;
    config.iq_disp = 2;
    config.iq_geom = 0;
    config.iq_cple = 2;
    return true;
  default:
    // Possible bug: reported as "default settings", but the setup stops
    return false;
  }
}

// --- apply_config_entry -----------------------------------------------------
/**
 * @brief Applies one KEY value pair of the configuration file (Q_SETCONFIG).
 * @details Translation of the processing of a line of the configuration
 * file in Q_SETCONFIG of mod_xnl4v5.f90. Real settings take the value,
 * integer settings its truncation int(value). For GEOM = 1, geometric
 * scaling is disabled (IQ_GEOM = 0), and the caller writes the message.
 *
 * Kept as in the WW3 code (please review): unknown keys are ignored without
 * a message. This now also holds for the removed keys INTEG, INTERP, T13,
 * TRANSF and XDIA. The key DEPTH has no effect, since XNL_INIT overwrites
 * the depth with the depths from WW3; these are always the WW3 defaults,
 * because WW3 discards the depths of namelist ANL2 (possible bug in
 * w3gridmd.F90, see xnl4v5_config.h).
 * @param key The key in upper case, trailing blanks are ignored.
 * @param value The value as read.
 * @param[in,out] config The settings.
 * @return kGeometricScalingDisabled for GEOM = 1, otherwise kNone.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_SETCONFIG by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
ConfigNotice apply_config_entry(std::string_view key, const float value,
                                XnlConfig &config) noexcept {
  // Fortran TRIM: remove trailing blanks
  while (!key.empty() && key.back() == ' ') {
    key.remove_suffix(1U);
  }
  for (const RealKey &entry : kRealKeys) {
    if (key == entry.key) {
      config.*entry.member = value;
    }
  }
  for (const IntKey &entry : kIntKeys) {
    if (key == entry.key) {
      config.*entry.member = fortran_int(value);
    }
  }
  if (key == "GEOM") {
    config.iq_geom = fortran_int(value);
    if (config.iq_geom == 1) {
      config.iq_geom = 0;
      return ConfigNotice::kGeometricScalingDisabled;
    }
  }
  // Possible bug: unknown keys are ignored without a message
  return ConfigNotice::kNone;
}

// --- check_config -----------------------------------------------------------
/**
 * @brief Checks the settings (Q_CHKCONFIG).
 * @details Translation of Q_CHKCONFIG of mod_xnl4v5.f90. Each failed check
 * gives an error CONFIG with the message of the Fortran code, in the same
 * order. The checks of the removed settings IQ_INTERP, IQ_INTEG and IQ_TRF
 * are removed; this also removes the faulty test of IQ_MAKE > 3 in the check
 * of IQ_INTEG (bug fixed).
 *
 * Kept as in the WW3 code (please review): IQ_MOD = 0 is rejected if KLOCUS
 * < NLOCUS0, but KLOCUS is set only after this check (zero in the first
 * call); IQ_CPLE = 3 and IQ_LOCUS = 0 are accepted; the messages for NKQ and
 * NAQ state "< 0" for the test < 1, and name NKQ for NAQ.
 * @param config The settings.
 * @return The errors found, in the order of the Fortran checks.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl Q_CHKCONFIG by G. Ph. van
 * Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
std::vector<ConfigMessage> check_config(const XnlConfig &config) {
  std::vector<ConfigMessage> messages;
  check_options(config, messages);
  check_grid_options(config, messages);
  check_parameters(config, messages);
  return messages;
}

// --- compute_klocus ---------------------------------------------------------
/**
 * @brief Number of points on a locus in the QUAD arrays (KLOCUS, XNL_INIT).
 * @details Translation of the computation of KLOCUS in XNL_INIT of
 * mod_xnl4v5.f90.
 * @param config The settings.
 * @return NLOCUS0, limited by IQ_GAULEG and IQ_LUMP if these are active.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Translated from Xnl XNL_INIT by G. Ph. van Vledder.
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int compute_klocus(const XnlConfig &config) noexcept {
  int klocus = config.nlocus0;
  if (config.iq_gauleg > 0) {
    klocus = std::min(config.iq_gauleg, klocus);
  }
  if (config.iq_lump > 0) {
    klocus = std::min(config.iq_lump, klocus);
  }
  return klocus;
}

namespace {

// --- copy_padded ------------------------------------------------------------
/**
 * @brief Copies a text into a blank-padded character array.
 * @tparam Size Size of the array.
 * @param text The text (truncated to Size).
 * @param[out] target The array.
 */
template <std::size_t Size>
void copy_padded(const std::string_view text,
                 std::array<char, Size> &target) noexcept {
  target.fill(' ');
  std::ranges::copy(text.substr(0, Size), target.begin());
}

} // namespace

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- xnl_default_settings_cpp -----------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::apply_default_settings.
 * @param iquad Type of computation.
 * @param[in,out] config The settings (XNL_CONFIG).
 * @return 0, or 1 for an invalid IQUAD.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_default_settings_cpp(const int iquad,
                             XnlConfig *const config) noexcept {
  return xnl4v5::apply_default_settings(iquad, *config) ? 0 : 1;
}

// --- xnl_config_entry_cpp ---------------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::apply_config_entry.
 * @param key The key (not null-terminated).
 * @param key_length Length of key.
 * @param value The value.
 * @param[in,out] config The settings (XNL_CONFIG).
 * @return 0, or 1 if GEOM = 1 was changed to 0.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_config_entry_cpp(const char *const key, const int key_length,
                         const float value, XnlConfig *const config) noexcept {
  const std::string_view key_view(key, static_cast<std::size_t>(key_length));
  return xnl4v5::apply_config_entry(key_view, value, *config) ==
                 xnl4v5::ConfigNotice::kGeometricScalingDisabled
             ? 1
             : 0;
}

// --- xnl_check_config_cpp ---------------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::check_config.
 * @param config The settings (XNL_CONFIG).
 * @param[out] messages The messages (XNL_CONFIG_MESSAGE).
 * @param max_messages Size of messages.
 * @return The number of messages, at most max_messages.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_check_config_cpp(const XnlConfig *const config,
                         XnlConfigMessage *const messages,
                         const int max_messages) noexcept {
  try {
    const std::vector<xnl4v5::ConfigMessage> found =
        xnl4v5::check_config(*config);
    const std::size_t count =
        std::min(found.size(), static_cast<std::size_t>(max_messages));
    const std::span<XnlConfigMessage> target(messages, count);
    for (std::size_t i = 0; i < count; ++i) {
      XnlConfigMessage &out = target[i];
      xnl4v5::copy_padded(found[i].name, out.name);
      xnl4v5::copy_padded(found[i].text, out.text);
      xnl4v5::copy_padded(found[i].extra, out.extra);
      out.extra_kind = static_cast<int>(found[i].extra_kind);
      out.num_values = found[i].num_values;
      out.values = found[i].values;
    }
    return static_cast<int>(count);
  } catch (...) {
    return -1;
  }
}

// --- xnl_klocus_cpp ---------------------------------------------------------
/**
 * @brief Fortran interface to xnl4v5::compute_klocus.
 * @param config The settings (XNL_CONFIG).
 * @return KLOCUS.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
int xnl_klocus_cpp(const XnlConfig *const config) noexcept {
  return xnl4v5::compute_klocus(*config);
}

} // extern "C"
