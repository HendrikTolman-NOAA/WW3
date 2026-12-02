/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_config.h
 * @brief Declarations of the configuration of the Xnl library for the WRT
 * (exact) nonlinear four-wave interactions.
 * @details Declares the C++20 translation of the configuration of the Xnl
 * library by G. Ph. van Vledder (mod_xnl4v5.f90), used by WAVEWATCH III
 * (WW3) for the NL2 source term, and its C-compatible interface called from
 * Q_SETCONFIG, Q_CHKCONFIG and XNL_INIT in mod_xnl4v5.f90. The Xnl library
 * is kept as a separate library (namespace xnl4v5, CMake target
 * xnl4v5_lib). Implementations are in xnl4v5_config.cpp. The settings use
 * the Xnl Fortran names for easy cross-referencing with mod_xnl4v5.f90.
 *
 * This is the fifth stage of the translation of the Xnl library:
 * - The default settings and the settings that depend on IQUAD (Q_SETCONFIG,
 *   apply_default_settings).
 * - The settings of the configuration file xnl4v5.cfg, one KEY value pair
 *   per line (Q_SETCONFIG, apply_config_entry). The file itself is still read
 *   in Fortran (list-directed READ), since file input and output are kept
 *   outside of the computational code.
 * - The check of the settings (Q_CHKCONFIG, check_config). The messages are
 *   returned, and added to the status report (xnl4v5_report.h) by Q_ERROR
 *   in Fortran.
 * - The number of points on a locus in the QUAD arrays (KLOCUS, XNL_INIT,
 *   compute_klocus).
 * The summary of the settings (Q_SUMMARY) and the error and stack
 * administration (Q_ERROR, Q_STACK) remain in Fortran until the C++ driver;
 * their output is added to the status report (xnl4v5_report.h).
 *
 * Changes from the Fortran code:
 * - The settings IQ_INTEG, IQ_INTERP, IQ_T13, IQ_TRF and IQ_XDIA, which were
 *   never used in the computations, are removed with their keys (INTEG,
 *   INTERP, T13, TRANSF, XDIA) and checks. These keys are now ignored as
 *   unknown keys. IQ_INTERP was always 1 (bi-linear interpolation, the only
 *   method of the kernel). The value 1 is kept in the header of the BQF files.
 * - The settings IQ_TEST and IQ_TRACE are removed with their keys (TEST,
 *   TRACE), their check and their output (test file xnl4v5.tst, trace of the
 *   routines), as the S and T switch code of the converted WAVEWATCH III
 *   source terms. These keys are now ignored as unknown keys.
 * - Bug fixed: the check of IQ_INTEG tested IQ_MAKE > 3 instead of
 *   IQ_INTEG > 3, so that an invalid IQ_MAKE above 3 gave an extra error
 *   "Invalid value for iq_integ". This check is removed with IQ_INTEG.
 *
 * Kept as in the WW3 code (please review, see xnl4v5_config.cpp for
 * details):
 * - Q_CHKCONFIG rejects IQ_MOD = 0 if KLOCUS < NLOCUS0, but KLOCUS is set by
 *   XNL_INIT only after the check. In the first call of XNL_INIT, KLOCUS is
 *   still zero, so that IQ_MOD = 0 is always rejected.
 * - The keys DEPTH and SECTOR are read, but their values are overwritten
 *   before use (by the depths of XNL_INIT, and by the directions in Q_INIT).
 *   SECTOR is only checked.
 * - Possible bug in WW3 (w3gridmd.F90, READNL), outside the Xnl library: the
 *   depths of namelist ANL2 are copied to DPTHNL only if reading the namelist
 *   fails, so that the depths given by the user are discarded. The depths
 *   passed to XNL_INIT for IQTYPE = 3 are therefore always the WW3 defaults
 *   (NDEPTH depths, geometric from 640 m to 10 m). Together with the key
 *   DEPTH, which has no effect, the user cannot set the depths of the
 *   interaction grids. To be addressed in WAVEWATCH IV.
 * - The key SCREEN no longer produces output inside the computations that
 *   were translated to C++.
 * - Unknown keys are ignored without a message. GEOM = 1 is changed to 0
 *   (geometric scaling is disabled), with a message only for screen or print
 *   output.
 * - IQ_CPLE = 3 and IQ_LOCUS = 0 are accepted, although they are not
 *   supported (see xnl4v5_physics.h and xnl4v5_grid.h).
 * - The error for an invalid IQUAD states "default settings", but no
 *   defaults are used and the initialization stops. This error cannot occur
 *   from XNL_INIT, which checks IQUAD before.
 * - The message for an invalid number of directions names NKQ instead of NAQ,
 *   and both messages for the numbers of wavenumbers and directions state
 *   "< 0" for the test < 1.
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
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_CONFIG_H
#define XNL4V5_CONFIG_H

// System
#include <array>
#include <cstdint>
#include <string_view>
#include <vector>

// --- XnlConfig --------------------------------------------------------------
/**
 * @brief Settings of the Xnl library (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_CONFIG in mod_xnl4v5.f90. The member names are the Xnl Fortran names
 * of the settings. The values set by XNL_INIT before Q_SETCONFIG (output
 * levels, grid, depth, frequencies, spectral tail) are input.
 */
struct XnlConfig {
  int nlocus0;    ///< Preferred number of points on a locus (NLOCUS).
  int id_facmax;  ///< Factor for the depth search range (Q_SEARCHGRID).
  int iq_filt;    ///< Filtering of the integration space (FILT).
  int iq_gauleg;  ///< Number of Gauss-Legendre points, 0 off (GAULEG).
  int iq_locus;   ///< Method for the locus, 0 to 3 (LOCUS).
  int iq_lump;    ///< Number of lumped points, 0 off (LUMPING).
  int iq_make;    ///< Generation of the grid files, 1 to 3 (MAKE).
  int iq_mod;     ///< Redistribution of the locus points (MODIFY).
  int iq_compact; ///< Compaction of the loci (COMPACT).
  int iq_search;  ///< Search for the nearest grid (SEARCH).
  int iq_sym;     ///< Symmetry reduction (SYM).
  int iq_geom;    ///< Geometric scaling, always 0 (GEOM).
  int iq_dscale;  ///< WAM depth scaling (set by IQUAD).
  int iq_disp;    ///< Dispersion relation, 1 deep, 2 finite depth (DISPER).
  int iq_cple;    ///< Coupling coefficient (COUPLING).
  int iq_grid;    ///< Type of spectral grid, 1 to 3 (GRID).
  int iq_log;     ///< Level of logging output (LOGGING).
  int iq_prt;     ///< Level of print output (PRINT).
  int iq_screen;  ///< Level of screen output (SCREEN).
  int nkq;        ///< Number of wavenumbers (NKQ).
  int naq;        ///< Number of directions (NAQ).
  int klocus;     ///< Current value of KLOCUS (used in the check).
  float qf_krat;  ///< Maximum ratio of k1 and k3 in the filter (F_KRAT).
  float qf_dmax;  ///< Maximum direction difference in the filter (F_DMAX).
  float qf_frac;  ///< Fraction of the maximum density (F_FRAC).
  float q_sector; ///< Half width of a sector grid in degrees (SECTOR).
  float q_depth;  ///< Water depth (DEPTH, overwritten; see ANL2 note).
  float q_dstep;  ///< Depth step of the BQF file names (DSTEP).
  float fqmin;    ///< Lowest frequency in Hz (FMIN).
  float fqmax;    ///< Highest frequency in Hz (FMAX).
  float qf_tail;  ///< Power of the spectral tail (from XNL_INIT).
};

// --- XnlConfigMessage -------------------------------------------------------
/**
 * @brief Message of the configuration check (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_CONFIG_MESSAGE in mod_xnl4v5.f90. Texts are blank-padded, as Fortran
 * character variables. The message is reported with Q_ERROR('e', name,
 * text), followed by an additional line of the message for extra_kind 1
 * (format (1x,a,2i4) with extra and the num_values values) and 2 (format (a)
 * with extra).
 */
struct XnlConfigMessage {
  std::array<char, 16> name;  ///< Name of the error (ERR_NAME of Q_ERROR).
  std::array<char, 64> text;  ///< Message (ERR_MSG of Q_ERROR).
  std::array<char, 64> extra; ///< Label or text of the extra line.
  int extra_kind;             ///< 0 none, 1 label and values, 2 text.
  int num_values;             ///< Number of values of the extra line (0-2).
  std::array<int, 2> values;  ///< Values of the extra line.
};

namespace xnl4v5 {

// --- ConfigNotice -----------------------------------------------------------
/**
 * @brief Result of a configuration entry.
 */
enum class ConfigNotice : std::uint8_t {
  kNone = 0,                     ///< Entry applied, or key unknown.
  kGeometricScalingDisabled = 1, ///< GEOM = 1 was changed to 0.
};

// --- ExtraLine --------------------------------------------------------------
/**
 * @brief Kind of the extra line of a configuration message.
 */
enum class ExtraLine : std::uint8_t {
  kNone = 0,   ///< No extra line.
  kValues = 1, ///< Label and integer values, format (1x,a,2i4).
  kText = 2,   ///< Text, format (a).
};

// --- ConfigMessage ----------------------------------------------------------
/**
 * @brief Message of the configuration check.
 */
struct ConfigMessage {
  std::string_view name;                   ///< Name of the error.
  std::string_view text;                   ///< Message.
  ExtraLine extra_kind = ExtraLine::kNone; ///< Kind of the extra line.
  std::string_view extra;                  ///< Label or text of the extra line.
  int num_values = 0;                      ///< Number of values (0 to 2).
  std::array<int, 2> values{};             ///< Values of the extra line.
};

// --- apply_default_settings -------------------------------------------------
/**
 * @brief Sets the default settings and the settings of IQUAD (Q_SETCONFIG).
 * @param iquad Type of computation, 1 deep water, 2 deep water with WAM depth
 * scaling, 3 finite depth.
 * @param[in,out] config The settings.
 * @return False for an invalid IQUAD (only the general defaults are set).
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] bool apply_default_settings(int iquad,
                                          XnlConfig &config) noexcept;

// --- apply_config_entry -----------------------------------------------------
/**
 * @brief Applies one KEY value pair of the configuration file (Q_SETCONFIG).
 * @param key The key in upper case, trailing blanks are ignored.
 * @param value The value as read.
 * @param[in,out] config The settings.
 * @return kGeometricScalingDisabled for GEOM = 1, otherwise kNone.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] ConfigNotice apply_config_entry(std::string_view key, float value,
                                              XnlConfig &config) noexcept;

// --- check_config -----------------------------------------------------------
/**
 * @brief Checks the settings (Q_CHKCONFIG).
 * @param config The settings.
 * @return The errors found, in the order of the Fortran checks.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] std::vector<ConfigMessage> check_config(const XnlConfig &config);

// --- compute_klocus ---------------------------------------------------------
/**
 * @brief Number of points on a locus in the QUAD arrays (KLOCUS, XNL_INIT).
 * @param config The settings.
 * @return NLOCUS0, limited by IQ_GAULEG and IQ_LUMP if these are active.
 * @author Main Author(s): Gerbrant Ph. van Vledder (Xnl library), Aldgisl
 * (AI Persona) and Hendrik L. Tolman (C++ translation)
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-01
 * @date Last update: 2026-12-01
 */
[[nodiscard]] int compute_klocus(const XnlConfig &config) noexcept;

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to xnl4v5::apply_default_settings.
 * @param iquad Type of computation.
 * @param[in,out] config The settings (XNL_CONFIG).
 * @return 0, or 1 for an invalid IQUAD.
 */
int xnl_default_settings_cpp(int iquad, XnlConfig *config) noexcept;

/**
 * @brief Fortran interface to xnl4v5::apply_config_entry.
 * @param key The key (not null-terminated).
 * @param key_length Length of key.
 * @param value The value.
 * @param[in,out] config The settings (XNL_CONFIG).
 * @return 0, or 1 if GEOM = 1 was changed to 0.
 */
int xnl_config_entry_cpp(const char *key, int key_length, float value,
                         XnlConfig *config) noexcept;

/**
 * @brief Fortran interface to xnl4v5::check_config.
 * @param config The settings (XNL_CONFIG).
 * @param[out] messages The messages (XNL_CONFIG_MESSAGE).
 * @param max_messages Size of messages.
 * @return The number of messages, at most max_messages.
 */
int xnl_check_config_cpp(const XnlConfig *config, XnlConfigMessage *messages,
                         int max_messages) noexcept;

/**
 * @brief Fortran interface to xnl4v5::compute_klocus.
 * @param config The settings (XNL_CONFIG).
 * @return KLOCUS.
 */
int xnl_klocus_cpp(const XnlConfig *config) noexcept;

} // extern "C"

#endif // XNL4V5_CONFIG_H
