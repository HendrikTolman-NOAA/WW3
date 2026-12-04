/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_ww3.h
 * @brief Declarations of the single-point Ardhuin et al. (ST4) source term
 * routines for WAVEWATCH IV (WW4).
 * @details Declares the C++20 version of the ST4 dissipation W3SDS4 of the
 * WAVEWATCH III (WW3) Fortran module w3src4md.F90 for one spatial point, and
 * its C-compatible interface called from w3src4md.F90. This is the first
 * stage of the conversion of ST4; the other routines of w3src4md.F90 follow in
 * later stages. The spectra are wave action density spectra N(k,theta),
 * stored as 1-D arrays in Fortran order. The lookup tables computed by INSIN4
 * are passed in from the Fortran data structure of the grid. The method, the
 * changes from the Fortran code, the possible bugs that are kept and the
 * references are described in ST4_ww3.cpp. The structures and the extern "C"
 * wrapper keep the WW3 Fortran names (A, SSDSC, SATINDICES, ...) for easy
 * cross-referencing with w3src4md.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src4md.F90
 * (W3SDS4) by F. Ardhuin, F. Leckler and L. Romero.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

#ifndef WW4_ST4_WW3_H
#define WW4_ST4_WW3_H

// System
#include <array>
#include <span>

// --- St4SdsGrid -------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the ST4 dissipation (C
 * layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_SDS_GRID in w3src4md.F90. The member names are the WW3 Fortran names.
 */
struct St4SdsGrid {
  int nk;         ///< Number of wavenumbers (NK).
  int nth;        ///< Number of directions (NTH).
  int nspec;      ///< Number of spectral bins (NSPEC).
  int ik1;        ///< First frequency of the dissipation (IK1, IG1 switch).
  int nsat;       ///< First dimension of SATINDICES and SATWEIGHTS.
  int ldiktab;    ///< First dimension of IKTAB.
  int ldcumulw;   ///< First dimension of CUMULW.
  int ndtab;      ///< Number of depths of IKTAB (NDTAB).
  int nkhs;       ///< First dimension of DCKI and QBI (NKHS).
  int nkd;        ///< Second dimension of DCKI and QBI (NKD).
  int fac_kd2;    ///< Offset of the depth index of DCKI (FAC_KD2).
  int flogrd57;   ///< 1 if the whitecap coverage is output (FLOGRD(5,7)).
  int flogrd58;   ///< 1 if the foam thickness is output (FLOGRD(5,8)).
  float dth;      ///< Directional increment in rad (DTH).
  float xfr;      ///< Frequency increment factor (XFR).
  float ssdsbr;   ///< Saturation threshold (SSDSBR).
  float ssdsbt;   ///< Breaking threshold of Romero (SSDSBT).
  float ssdsp;    ///< Power of the saturation excess (SSDSP).
  float ssdsdth;  ///< Angular half width of the saturation (SSDSDTH).
  float ssdsbrf1; ///< Frequency ratio of the cumulative effect (SSDSBRF1).
  float aairgb;   ///< Constant of the air entrainment (AAIRGB).
  float aaircmin; ///< Frequency index of the air entrainment (AAIRCMIN).
  float fac_kd1;  ///< Factor of the depth index of DCKI (FAC_KD1).
  float khsmax;   ///< Largest kHs of DCKI and QBI (KHSMAX).
  float grav;     ///< Acceleration of gravity (GRAV of CONSTANTS).
  float dwat;     ///< Density of water (DWAT of CONSTANTS).
  float pi;       ///< Pi (PI of CONSTANTS).
  std::array<float, 21> ssdsc; ///< Dissipation settings SSDSC(1:21).
  std::array<float, 5> ssdsbm; ///< Miche factors SSDSBM(0:4).
};

namespace ww4_st4 {

// --- St4SdsTables -----------------------------------------------------------
/**
 * @brief Lookup tables of the dissipation (computed by INSIN4), in Fortran
 * order.
 */
struct St4SdsTables {
  std::span<const int> satindices;   ///< SATINDICES(nsat, nth).
  std::span<const float> satweights; ///< SATWEIGHTS(nsat, nth).
  std::span<const int> iktab;        ///< IKTAB(ldiktab, ndtab).
  std::span<const float> dcki;       ///< DCKI(nkhs, nkd).
  std::span<const float> qbi;        ///< QBI(nkhs, nkd).
  std::span<const float> cumulw;     ///< CUMULW(ldcumulw, nspec).
};

// --- St4Bins ----------------------------------------------------------------
/**
 * @brief Frequencies and directions of the spectral grid.
 */
struct St4Bins {
  std::span<const float> sig;  ///< Radian frequencies SIG(1:NK).
  std::span<const float> dden; ///< Integration factors DDEN(1:NK).
  std::span<const float> dsip; ///< Frequency bandwidths DSIP(1:NK).
  std::span<const float> ecos; ///< Cosine of the direction of each bin.
  std::span<const float> esin; ///< Sine of the direction of each bin.
};

// --- St4SdsInput ------------------------------------------------------------
/**
 * @brief Local conditions of W3SDS4.
 */
struct St4SdsInput {
  float ustar;   ///< Friction velocity (USTAR).
  float usdir;   ///< Direction of the wind stress (USDIR).
  float depth;   ///< Water depth (DEPTH).
  float dair;    ///< Air density (DAIR).
  float dlwmean; ///< Mean direction of the long waves (DLWMEAN).
};

// --- St4SdsOutput -----------------------------------------------------------
/**
 * @brief Outputs of W3SDS4.
 */
struct St4SdsOutput {
  std::span<float> srhs;     ///< Source term SRHS (size nspec).
  std::span<float> ddiag;    ///< Diagonal term DDIAG (size nspec).
  std::span<float> brlambda; ///< Breaking crest length BRLAMBDA (nspec).
  std::span<float> whitecap; ///< Whitecap parameters WHITECAP(1:4).
};

// --- compute_w3sds4 ---------------------------------------------------------
/**
 * @brief ST4 dissipation for one spatial point (W3SDS4).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param wavenumber Wavenumbers (size nk).
 * @param group_velocity Group velocities (size nk).
 * @param input Local conditions.
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies and directions.
 * @param tables Lookup tables of INSIN4.
 * @param[out] output Source term, diagonal term, breaking crest length and
 * whitecap parameters.
 * @return DIKCUMUL, the difference in frequency bands of the cumulative
 * effect (see ST4_ww3.cpp).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
int compute_w3sds4(std::span<const float> action_density,
                   std::span<const float> wavenumber,
                   std::span<const float> group_velocity,
                   const St4SdsInput &input, const St4SdsGrid &grid,
                   const St4Bins &bins, const St4SdsTables &tables,
                   const St4SdsOutput &output);

} // namespace ww4_st4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_st4::compute_w3sds4, bound in
 * w3src4md.F90 as BIND(C, name="w3sds4_cpp").
 * @param A Action density (NSPEC).
 * @param K Wavenumbers (NK).
 * @param CG Group velocities (NK).
 * @param USTAR Friction velocity.
 * @param USDIR Direction of the wind stress.
 * @param DEPTH Water depth.
 * @param DAIR Air density.
 * @param DLWMEAN Mean direction of the long waves.
 * @param GRID Dimensions, settings and constants (ST4_SDS_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param DSIP Frequency bandwidths DSIP(1:NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param SATINDICES Indices of the saturation (NSAT,NTH).
 * @param SATWEIGHTS Weights of the saturation (NSAT,NTH).
 * @param IKTAB Upper indices of the windows (LDIKTAB,NDTAB).
 * @param DCKI Tabulated dissipation (NKHS,NKD).
 * @param QBI Tabulated breaking probability (NKHS,NKD).
 * @param CUMULW Weights of the cumulative effect (LDCUMULW,NSPEC).
 * @param[out] SRHS Source term (NSPEC).
 * @param[out] DDIAG Diagonal term (NSPEC).
 * @param[out] BRLAMBDA Breaking crest length (NSPEC).
 * @param[out] WHITECAP Whitecap parameters (4).
 * @param[out] DIKCUMUL Difference in frequency bands of the cumulative
 * effect.
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3sds4_cpp(const float *A, const float *K, const float *CG, float USTAR,
               float USDIR, float DEPTH, float DAIR, float DLWMEAN,
               const St4SdsGrid *GRID, const float *SIG, const float *DDEN,
               const float *DSIP, const float *ECOS, const float *ESIN,
               const int *SATINDICES, const float *SATWEIGHTS, const int *IKTAB,
               const float *DCKI, const float *QBI, const float *CUMULW,
               float *SRHS, float *DDIAG, float *BRLAMBDA, float *WHITECAP,
               int *DIKCUMUL) noexcept;

} // extern "C"

#endif // WW4_ST4_WW3_H
