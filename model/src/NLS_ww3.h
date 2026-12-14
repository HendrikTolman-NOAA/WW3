/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file NLS_ww3.h
 * @brief Declarations of the high-frequency filter based on the nonlinear
 * interactions of an unresolved quadruplet (NLS) for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of W3SNLS (with EXPAND) and INSNLS of
 * the WAVEWATCH III (WW3) Fortran module w3snlsmd.F90 for one spatial point,
 * and their C-compatible interfaces called from that module. The spectrum
 * is the wave action density spectrum N(k,theta), stored as a 1-D array in
 * Fortran order. The method, the changes from the Fortran code, the possible
 * bugs that are kept and the references are described in NLS_ww3.cpp. The
 * structures and the extern "C" wrappers keep the WW3 Fortran names for easy
 * cross-referencing with w3snlsmd.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3snlsmd.F90
 * (W3SNLS, EXPAND, INSNLS) by H. L. Tolman.
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-14
 */

#pragma once

// System
#include <span>

// --- NlsSetup ---------------------------------------------------------------
/**
 * @brief Settings of the table of INSNLS (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * NLS_SETUP in w3snlsmd.F90. The member names are the WW3 Fortran names.
 */
struct NlsSetup {
  int nkd;     ///< Number of relative depths of the table (NKD).
  float a34;   ///< Relative offset of the quadruplet (CNLSA, a34).
  float xfr;   ///< Frequency increment factor (XFR).
  float dth;   ///< Directional increment in rad (DTH).
  float kdmin; ///< Smallest relative depth of the table (KDMIN).
  float kdmax; ///< Largest relative depth of the table (KDMAX).
  float abmax; ///< Largest value of a34, b3 and b4 (ABMAX).
  float grav;  ///< Acceleration of gravity (GRAV of CONSTANTS).
};

// --- NlsTableInfo -----------------------------------------------------------
/**
 * @brief Parameters of the table of INSNLS, and the values of the error
 * message (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * NLS_TABLE_INFO in w3snlsmd.F90.
 */
struct NlsTableInfo {
  float sitmin; ///< Smallest nondimensional radian frequency (SITMIN).
  float xsit;   ///< Increment factor of the table (XSIT).
  float a34;    ///< a34 of the error message.
  float b3;     ///< b3 of the error message.
  float b4;     ///< b4 of the error message.
};

// --- NlsGrid ----------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of W3SNLS (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * NLS_GRID in w3snlsmd.F90. The member names are the WW3 Fortran names.
 */
struct NlsGrid {
  int nfr;      ///< Number of frequencies (NK).
  int nth;      ///< Number of directions (NTH).
  int nkd;      ///< Number of relative depths of the table (NKD).
  float xfr;    ///< Frequency increment factor (XFR).
  float fachfa; ///< Factor of the tail per frequency (FACHFA).
  float dth;    ///< Directional increment in rad (DTH).
  float cnlsc;  ///< Proportionality constant C of Snl (CNLSC).
  float cnlsfm; ///< Largest relative change of the spectrum (CNLSFM).
  float cnlsc1; ///< Constant of the frequency filter (CNLSC1).
  float cnlsc2; ///< Constant of the frequency filter (CNLSC2).
  float cnlsc3; ///< Constant of the frequency filter (CNLSC3).
  float sitmin; ///< Smallest nondimensional radian frequency (SITMIN).
  float xsit;   ///< Increment factor of the table (XSIT).
  float grav;   ///< Acceleration of gravity (GRAV of CONSTANTS).
  float tpi;    ///< 2 pi (TPI of CONSTANTS).
  float tpi9;   ///< (2 pi)**9 as a Fortran parameter (TPI**9).
};

// --- NlsInput ---------------------------------------------------------------
/**
 * @brief Local input of W3SNLS (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * NLS_IN in w3snlsmd.F90.
 */
struct NlsInput {
  int want_snl; ///< Nonzero if the source term SNL is requested.
  int want_aa;  ///< Nonzero if the filtered spectrum AA is requested.
  float depth;  ///< Water depth (DEPTH).
  float uabs;   ///< Wind speed (UABS).
  float dt;     ///< Time step (DT).
};

namespace ww4_nls {

/// Status of compute_insnls: a34, b3 or b4 out of range (label 1001).
inline constexpr int kParameterOutOfRange = 1001;
/// Status of compute_insnls: a34 too small (zero or less, label 1002).
inline constexpr int kOffsetTooSmall = 1002;

// --- compute_insnls ---------------------------------------------------------
/**
 * @brief Table of the weights of the unresolved quadruplet for the relative
 * depths (INSNLS).
 * @pre snsst has 6 * setup.nkd values, as SNSST(6, NKD) in Fortran order.
 * @param setup Settings of the table.
 * @param[out] snsst The table SNSST.
 * @param[out] info SITMIN and XSIT, and the values of the error message.
 * @return 0, kOffsetTooSmall or kParameterOutOfRange.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-14
 */
[[nodiscard]] int compute_insnls(const NlsSetup &setup, std::span<float> snsst,
                                 NlsTableInfo &info) noexcept;

// --- compute_w3snls ---------------------------------------------------------
/**
 * @brief Nonlinear high-frequency filter of an unresolved quadruplet
 * (W3SNLS).
 * @pre a has nth * nfr values (A(ITH,IK)); cg and wn have nfr values;
 * extended_wn and extended_cg have the 2 values of the frequencies NFR+1 and
 * NFR+2; snsst has 6 * nkd values; snl and aa have nth * nfr values.
 * @param a Action density A(ith, ik).
 * @param cg Group velocities.
 * @param wn Wavenumbers.
 * @param extended_wn Wavenumbers of the frequencies NFR+1 and NFR+2.
 * @param extended_cg Group velocities of the frequencies NFR+1 and NFR+2.
 * @param snsst The table of INSNLS.
 * @param sig Radian frequencies SIG(1:NK).
 * @param grid Settings and constants.
 * @param input Depth, wind speed, time step and the requested results.
 * @param[out] snl Source term (set if input.want_snl is nonzero).
 * @param[out] aa Filtered spectrum (set if input.want_aa is nonzero).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-10
 * @date Last update: 2026-12-10
 */
void compute_w3snls(std::span<const float> a, std::span<const float> cg,
                    std::span<const float> wn,
                    std::span<const float> extended_wn,
                    std::span<const float> extended_cg,
                    std::span<const float> snsst, std::span<const float> sig,
                    const NlsGrid &grid, const NlsInput &input,
                    std::span<float> snl, std::span<float> aa);

} // namespace ww4_nls

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_nls::compute_insnls, bound in w3snlsmd.F90
 * as BIND(C, name="insnls_cpp").
 * @param SETUP Settings of the table (NLS_SETUP).
 * @param[out] SNSST The table SNSST(6, NKD).
 * @param[out] INFO SITMIN, XSIT and the values of the error message.
 * @return 0, 1002 if a34 is too small, or 1001 if a34, b3 or b4 is out of
 * range.
 */
int insnls_cpp(const NlsSetup *SETUP, float *SNSST,
               NlsTableInfo *INFO) noexcept;

/**
 * @brief Fortran interface to ww4_nls::compute_w3snls, bound in w3snlsmd.F90
 * as BIND(C, name="w3snls_cpp").
 * @param A Action density (NTH * NFR).
 * @param CG Group velocities (NFR).
 * @param WN Wavenumbers (NFR).
 * @param XWN Wavenumbers of the frequencies NFR+1 and NFR+2.
 * @param XCG Group velocities of the frequencies NFR+1 and NFR+2.
 * @param SNSST The table SNSST(6, NKD).
 * @param SIG Radian frequencies (NFR).
 * @param GRID Settings and constants (NLS_GRID).
 * @param INPUT Depth, wind speed, time step and requests (NLS_IN).
 * @param[out] SNL Source term (NTH * NFR).
 * @param[out] AA Filtered spectrum (NTH * NFR).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3snls_cpp(const float *A, const float *CG, const float *WN,
               const float *XWN, const float *XCG, const float *SNSST,
               const float *SIG, const NlsGrid *GRID, const NlsInput *INPUT,
               float *SNL, float *AA) noexcept;

} // extern "C"
