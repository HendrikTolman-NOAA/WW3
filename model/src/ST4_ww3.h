/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_ww3.h
 * @brief Declarations of the single-point Ardhuin et al. (ST4) source term
 * routines for WAVEWATCH IV (WW4).
 * @details Declares the C++20 versions of the ST4 mean parameters W3SPR4, the
 * wind input W3SIN4, the friction velocity CALC_USTAR and the dissipation
 * W3SDS4 of the WAVEWATCH III (WW3) Fortran module w3src4md.F90 for one
 * spatial point, and of the initialization INSIN4 with the tables of
 * TABU_STRESS, TABU_TAUHF and TABU_TAUHF2, and their C-compatible interfaces
 * called from w3src4md.F90. The tables are still stored and written by the
 * Fortran code; they move to the C++ code in a later stage. The
 * spectra are wave action density spectra N(k,theta), stored as 1-D arrays in
 * Fortran order. The lookup tables are passed in from the Fortran code. The
 * method, the changes from the Fortran code, the possible bugs that are kept
 * and the references are described in ST4_ww3.cpp. The structures and the
 * extern "C" wrappers keep the WW3 Fortran names (A, SSDSC, SATINDICES, ...)
 * for easy cross-referencing with w3src4md.F90.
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
 * (W3SPR4, W3SIN4, CALC_USTAR, W3SDS4, INSIN4, TABU_STRESS, TABU_TAUHF,
 * TABU_TAUHF2) by F. Ardhuin, H. L. Tolman, F. Leckler and L. Romero, and
 * w3dispmd.F90 (WAVNU2) by H. L. Tolman.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-04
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

// --- St4SinGrid -------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the ST4 wind input, mean
 * parameters and friction velocity (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_SIN_GRID in w3src4md.F90. The member names are the WW3 Fortran names.
 */
struct St4SinGrid {
  int nk;             ///< Number of wavenumbers (NK).
  int nth;            ///< Number of directions (NTH).
  int nspec;          ///< Number of spectral bins (NSPEC).
  int stab3;          ///< 1 with the STAB3 switch (gustiness).
  int flx5;           ///< 1 with the FLX5 switch (stress of the atmosphere).
  int iustar;         ///< Last u* index of TAUHFT and TAUHFT2 (IUSTAR).
  int ialpha;         ///< Last alpha index of TAUHFT and TAUHFT2 (IALPHA).
  int ilevtail;       ///< Last tail level index of TAUHFT2 (ILEVTAIL).
  int itaumax;        ///< Last stress index of TAUT (ITAUMAX).
  int jumax;          ///< Last wind speed index of TAUT (JUMAX).
  int sizefwtable;    ///< Last index of FWTABLE (SIZEFWTABLE).
  float dth;          ///< Directional increment in rad (DTH).
  float zzwnd;        ///< Height of the wind speed in m (ZZWND).
  float aalpha;       ///< Minimum Charnock coefficient (AALPHA).
  float bbeta;        ///< Wind input coefficient (BBETA).
  float zzalp;        ///< Wave age shift (ZZALP).
  float ttauwshelter; ///< Sheltering coefficient (TTAUWSHELTER).
  float ssinthp;      ///< Power of the cosine of the input (SSINTHP).
  float zz0rat;       ///< Ratio of the roughness for the swell (ZZ0RAT).
  float zz0max;       ///< Largest roughness length (ZZ0MAX).
  float delust;       ///< u* increment of TAUHFT (DELUST).
  float delalp;       ///< Alpha increment of TAUHFT (DELALP).
  float deltail;      ///< Tail level increment of TAUHFT2 (DELTAIL).
  float deltauw;      ///< Stress increment of TAUT (DELTAUW).
  float delu;         ///< Wind speed increment of TAUT (DELU).
  float tauwmax;      ///< Largest stress of TAUT (TAUWMAX).
  float delab;        ///< Increment of FWTABLE (DELAB of CONSTANTS).
  float abmin;        ///< First value of FWTABLE (ABMIN of CONSTANTS).
  float wwnmeanp;     ///< Power of the mean wavenumber (WWNMEANP).
  float wwnmeanptail; ///< Power of the mean frequency (WWNMEANPTAIL).
  float fte;          ///< Tail factor of the energy (FTE).
  float ftf;          ///< Tail factor of the mean frequency (FTF).
  float sstxftwn;     ///< Tail factor of the mean wavenumber (SSTXFTWN).
  float sstxftftail;  ///< Tail factor of FMEAN1 (SSTXFTFTAIL).
  float ssdsc12;      ///< Power of the long wave direction (SSDSC(12)).
  float grav;         ///< Acceleration of gravity (GRAV of CONSTANTS).
  float nu_air;       ///< Viscosity of air (NU_AIR of CONSTANTS).
  float kappa;        ///< von Karman constant (KAPPA of CONSTANTS).
  float tpi;          ///< 2 pi (TPI of CONSTANTS).
  float tpiinv;       ///< 1 / (2 pi) (TPIINV of CONSTANTS).
  std::array<float, 7> sswellf;    ///< Swell damping SSWELLF(1:7).
  std::array<float, 5> sintailpar; ///< Tail settings SINTAILPAR(1:5).
  std::array<float, 10> capchnk;   ///< Charnock settings CAPCHNK(1:10).
};

// --- St4MeanParameters ------------------------------------------------------
/**
 * @brief Results of W3SPR4 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_MEAN in w3src4md.F90.
 */
struct St4MeanParameters {
  float emean;   ///< Total energy (EMEAN).
  float fmean;   ///< Mean frequency (FMEAN).
  float fmean1;  ///< Mean frequency fm0,-1 (FMEAN1).
  float wnmean;  ///< Mean wavenumber (WNMEAN).
  float amax;    ///< Maximum of the action density (AMAX).
  float fmeanws; ///< Mean frequency of the wind sea (FMEANWS).
  float dlwmean; ///< Mean direction of the long waves (DLWMEAN).
  float ustar;   ///< Friction velocity (USTAR).
  float usdir;   ///< Direction of the friction velocity (USDIR).
  float cd;      ///< Drag coefficient (CD), not set with FLX5.
  float z0;      ///< Roughness length (Z0), not set with FLX5.
  float charn;   ///< Charnock coefficient (CHARN), not set with FLX5.
};

// --- St4Stress --------------------------------------------------------------
/**
 * @brief Wave-supported stresses of W3SIN4 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_STRESS in w3src4md.F90.
 */
struct St4Stress {
  float tauwx;  ///< Wave-supported stress, x component (TAUWX).
  float tauwy;  ///< Wave-supported stress, y component (TAUWY).
  float tauwnx; ///< Negative wave-supported stress, x component (TAUWNX).
  float tauwny; ///< Negative wave-supported stress, y component (TAUWNY).
};

// --- St4TabGrid -------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the initialization of ST4
 * (INSIN4 and the TABU routines, C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_TAB_GRID in w3src4md.F90. The member names are the WW3 Fortran names.
 */
struct St4TabGrid {
  int nk;         ///< Number of wavenumbers (NK).
  int nth;        ///< Number of directions (NTH).
  int nspec;      ///< Number of spectral bins (NSPEC).
  int nsat;       ///< First dimension of SATINDICES and SATWEIGHTS.
  int ldiktab;    ///< First dimension of IKTAB.
  int ndtab;      ///< Number of depths of IKTAB (NDTAB).
  int nkhs;       ///< First dimension of DCKI and QBI (NKHS).
  int nkd;        ///< Second dimension of DCKI and QBI (NKD).
  int nkhi;       ///< Number of kH steps of DCKI and QBI (NKHI).
  int fac_kd2;    ///< Offset of the depth index of DCKI (FAC_KD2).
  int ldcumulw;   ///< First dimension of CUMULW.
  int itaumax;    ///< Last stress index of TAUT (ITAUMAX).
  int jumax;      ///< Last wind speed index of TAUT (JUMAX).
  int iustar;     ///< Last u* index of TAUHFT and TAUHFT2 (IUSTAR).
  int ialpha;     ///< Last alpha index of TAUHFT and TAUHFT2 (IALPHA).
  int ilevtail;   ///< Last tail level index of TAUHFT2 (ILEVTAIL).
  float dth;      ///< Directional increment in rad (DTH).
  float xfr;      ///< Frequency increment factor (XFR).
  float ssdsdth;  ///< Angular half width of the saturation (SSDSDTH).
  float ssdscos;  ///< Power of the cosine of the saturation (SSDSCOS).
  float ssdsc3;   ///< Coefficient of the cumulative effect (SSDSC(3)).
  float ssdsbrf1; ///< Frequency ratio of the cumulative effect (SSDSBRF1).
  float ssdsbck;  ///< Coefficient of the breaking of T500 (SSDSBCK).
  float ssdsbint; ///< Half width of the windows of T500 (SSDSBINT).
  float ssdspbk;  ///< Power of the breaking probability (SSDSPBK).
  float ssdsabk;  ///< Coefficient of the breaking probability (SSDSABK).
  float ssdshck;  ///< Power of the depth of the dissipation (SSDSHCK).
  float fac_kd1;  ///< Factor of the depth index of DCKI (FAC_KD1).
  float khsmax;   ///< Largest kHs of DCKI and QBI (KHSMAX).
  float khmax;    ///< Largest kH of DCKI and QBI (KHMAX).
  float umax;     ///< Largest wind speed of TAUT (UMAX).
  float tauwmax;  ///< Largest square root of the stress of TAUT (TAUWMAX).
  float aalpha;   ///< Minimum Charnock coefficient (AALPHA).
  float bbeta;    ///< Wind input coefficient (BBETA).
  float zzalp;    ///< Wave age shift (ZZALP).
  float zz0max;   ///< Largest roughness length (ZZ0MAX).
  float zzwnd;    ///< Height of the wind speed in m (ZZWND).
  float grav;     ///< Acceleration of gravity (GRAV of CONSTANTS).
  float kappa;    ///< von Karman constant (KAPPA of CONSTANTS).
  float rade;     ///< Radians to degrees (RADE of CONSTANTS).
};

// --- St4TabIncrements -------------------------------------------------------
/**
 * @brief Increments of the stress tables (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST4_TAB_INCREMENTS in w3src4md.F90. Each TABU routine sets its own
 * increments and leaves the others unchanged.
 */
struct St4TabIncrements {
  float delu;    ///< Wind speed increment of TAUT (DELU).
  float deltauw; ///< Stress increment of TAUT (DELTAUW).
  float delust;  ///< u* increment of TAUHFT and TAUHFT2 (DELUST).
  float delalp;  ///< Alpha increment of TAUHFT and TAUHFT2 (DELALP).
  float deltail; ///< Tail level increment of TAUHFT2 (DELTAIL).
};

namespace ww4_st4 {

// --- St4SinTables -----------------------------------------------------------
/**
 * @brief Lookup tables of the wind input and the friction velocity, in
 * Fortran order (empty spans if not allocated).
 */
struct St4SinTables {
  std::span<const float> taut;    ///< TAUT(0:ITAUMAX, 0:JUMAX).
  std::span<const float> tauhft;  ///< TAUHFT(0:IUSTAR, 0:IALPHA).
  std::span<const float> tauhft2; ///< TAUHFT2(0:IUSTAR,0:IALPHA,0:ILEVTAIL).
  std::span<const float> fwtable; ///< FWTABLE(0:SIZEFWTABLE) of CONSTANTS.
};

// --- St4Ustar ---------------------------------------------------------------
/**
 * @brief Results of CALC_USTAR.
 */
struct St4Ustar {
  float ustar; ///< Friction velocity (USTAR).
  float z0;    ///< Roughness length (Z0).
  float charn; ///< Charnock coefficient (CHARN).
};

// --- compute_calc_ustar -----------------------------------------------------
/**
 * @brief Friction velocity, roughness length and Charnock coefficient for a
 * wind speed and wave-supported stress (CALC_USTAR).
 * @param windspeed Wind speed at ZZWND (WINDSPEED).
 * @param tauw Wave-supported stress (TAUW).
 * @param grid Settings and constants.
 * @param taut Table TAUT (used if SINTAILPAR(1) > 0.5).
 * @return The friction velocity, roughness length and Charnock coefficient.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4Ustar compute_calc_ustar(float windspeed, float tauw, const St4SinGrid &grid,
                            std::span<const float> taut) noexcept;

// --- St4SinBins -------------------------------------------------------------
/**
 * @brief Frequencies and directions of the spectral grid for the wind input
 * and the mean parameters.
 */
struct St4SinBins {
  std::span<const float> sig;   ///< Radian frequencies SIG(1:NK).
  std::span<const float> sig2;  ///< Radian frequency of each bin (SIG2).
  std::span<const float> dden;  ///< Integration factors DDEN(1:NK).
  std::span<const float> dden2; ///< Integration factors of each bin (DDEN2).
  std::span<const float> ecos;  ///< Cosine of the direction of each bin.
  std::span<const float> esin;  ///< Sine of the direction of each bin.
};

// --- St4Wind ----------------------------------------------------------------
/**
 * @brief Wind and wave-supported stress for W3SPR4.
 */
struct St4Wind {
  float u;     ///< Wind speed (U).
  float udir;  ///< Wind direction (UDIR).
  float tauwx; ///< Wave-supported stress, x component (TAUWX).
  float tauwy; ///< Wave-supported stress, y component (TAUWY).
  float ustar; ///< Friction velocity, input (USTAR).
  float usdir; ///< Direction of the friction velocity, input (USDIR).
};

// --- compute_w3spr4 ---------------------------------------------------------
/**
 * @brief Mean wave parameters and friction velocity for ST4 (W3SPR4).
 * @param action_density Action density A(ith, ik) (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param llws Wind sea flags LLWS, 0 or 1 (size nspec).
 * @param wind Wind, wave-supported stress and friction velocity.
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param taut Table TAUT (used if SINTAILPAR(1) > 0.5).
 * @param[in,out] mean Results; cd, z0 and charn are not changed with FLX5.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_w3spr4(std::span<const float> action_density,
                    std::span<const float> group_velocity,
                    std::span<const float> wavenumber,
                    std::span<const int> llws, const St4Wind &wind,
                    const St4SinGrid &grid, const St4SinBins &bins,
                    std::span<const float> taut,
                    St4MeanParameters &mean) noexcept;

// --- St4SinInput ------------------------------------------------------------
/**
 * @brief Local conditions of W3SIN4.
 */
struct St4SinInput {
  float u;     ///< Wind speed (U).
  float ustar; ///< Friction velocity (USTAR).
  float drat;  ///< Air/water density ratio (DRAT).
  float as;    ///< Air-sea temperature difference (AS).
  float usdir; ///< Direction of the friction velocity (USDIR).
  float z0;    ///< Roughness length (Z0).
};

// --- compute_w3sin4 ---------------------------------------------------------
/**
 * @brief ST4 wind input for one spatial point (W3SIN4).
 * @param action_density Action density (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumber of each spectral bin (size nspec).
 * @param input Local conditions.
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param tables Lookup tables.
 * @param[out] source_term Source term S (size nspec).
 * @param[out] diagonal_term Diagonal term D (size nspec).
 * @param[out] llws Wind sea flags LLWS, 0 or 1 (size nspec).
 * @return The wave-supported stresses.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4Stress compute_w3sin4(std::span<const float> action_density,
                         std::span<const float> group_velocity,
                         std::span<const float> wavenumber,
                         const St4SinInput &input, const St4SinGrid &grid,
                         const St4SinBins &bins, const St4SinTables &tables,
                         std::span<float> source_term,
                         std::span<float> diagonal_term, std::span<int> llws);

// --- compute_tabu_stress ----------------------------------------------------
/**
 * @brief Table of the friction velocity TAUT(TAUW, U10) (TABU_STRESS).
 * @param grid Settings and constants.
 * @param[out] taut TAUT(0:ITAUMAX, 0:JUMAX) in Fortran order.
 * @param[in,out] inc Increments; delu and deltauw are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_stress(const St4TabGrid &grid, std::span<float> taut,
                         St4TabIncrements &inc) noexcept;

// --- compute_tabu_tauhf -----------------------------------------------------
/**
 * @brief Table of the high-frequency wave-supported stress TAUHFT(u*,
 * alpha) (TABU_TAUHF).
 * @param sigmax Highest radian frequency of the model (SIGMAX).
 * @param grid Settings and constants.
 * @param[out] tauhft TAUHFT(0:IUSTAR, 0:IALPHA) in Fortran order.
 * @param[in,out] inc Increments; delust and delalp are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_tauhf(float sigmax, const St4TabGrid &grid,
                        std::span<float> tauhft,
                        St4TabIncrements &inc) noexcept;

// --- compute_tabu_tauhf2 ----------------------------------------------------
/**
 * @brief Tables of the high-frequency wave-supported stress TAUHFT(u*,
 * alpha) and TAUHFT2(u*, alpha, tail level) (TABU_TAUHF2).
 * @param sigmax Highest radian frequency of the model (SIGMAX).
 * @param grid Settings and constants.
 * @param compute False to set only the increments (tables read from file).
 * @param[out] tauhft TAUHFT(0:IUSTAR, 0:IALPHA) in Fortran order.
 * @param[out] tauhft2 TAUHFT2(0:IUSTAR, 0:IALPHA, 0:ILEVTAIL).
 * @param[in,out] inc Increments; delust, delalp and deltail are set.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
void compute_tabu_tauhf2(float sigmax, const St4TabGrid &grid, bool compute,
                         std::span<float> tauhft, std::span<float> tauhft2,
                         St4TabIncrements &inc) noexcept;

// --- St4InitBins ------------------------------------------------------------
/**
 * @brief Frequencies and directions of the spectral grid for INSIN4.
 */
struct St4InitBins {
  std::span<const float> sig;  ///< Radian frequencies SIG(1:NK).
  std::span<const float> th;   ///< Directions TH(1:NTH) in rad.
  std::span<const float> dsip; ///< Frequency bandwidths DSIP(1:NK).
  std::span<const float> ecos; ///< Cosine of the direction of each bin.
};

// --- St4InitTables ----------------------------------------------------------
/**
 * @brief Tables of the dissipation computed by INSIN4, in Fortran order
 * (allocated by the caller; DCKI and QBI are only used if SSDSBCK > 0 and
 * CUMULW only if SSDSC(3) < 0).
 */
struct St4InitTables {
  std::span<int> satindices;   ///< SATINDICES(nsat, nth).
  std::span<float> satweights; ///< SATWEIGHTS(nsat, nth).
  std::span<int> iktab;        ///< IKTAB(ldiktab, ndtab).
  std::span<float> dcki;       ///< DCKI(nkhs, nkd).
  std::span<float> qbi;        ///< QBI(nkhs, nkd).
  std::span<float> cumulw;     ///< CUMULW(ldcumulw, nspec).
};

// --- compute_insin4 ---------------------------------------------------------
/**
 * @brief Tables of the dissipation of ST4 (sections 2 and 3 of INSIN4).
 * @param grid Settings and constants.
 * @param bins Frequencies and directions.
 * @param[out] tables Tables to fill.
 * @return DIKCUMUL, the difference in frequency bands of the cumulative
 * effect (0 if SSDSC(3) >= 0).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
int compute_insin4(const St4TabGrid &grid, const St4InitBins &bins,
                   const St4InitTables &tables);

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

/**
 * @brief Fortran interface to ww4_st4::compute_calc_ustar, bound in
 * w3src4md.F90 as BIND(C, name="calc_ustar_cpp").
 * @param WINDSPEED Wind speed.
 * @param TAUW Wave-supported stress.
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param TAUT Table TAUT(0:ITAUMAX,0:JUMAX) (null if not allocated).
 * @param NTAUT Size of TAUT (0 if not allocated).
 * @param[out] USTAR Friction velocity.
 * @param[out] Z0 Roughness length.
 * @param[out] CHARN Charnock coefficient.
 */
void calc_ustar_cpp(float WINDSPEED, float TAUW, const St4SinGrid *GRID,
                    const float *TAUT, int NTAUT, float *USTAR, float *Z0,
                    float *CHARN) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_w3spr4, bound in
 * w3src4md.F90 as BIND(C, name="w3spr4_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param LLWS Wind sea flags, 0 or 1 (NSPEC).
 * @param U Wind speed.
 * @param UDIR Wind direction.
 * @param TAUWX Wave-supported stress, x component.
 * @param TAUWY Wave-supported stress, y component.
 * @param USTAR Friction velocity (input).
 * @param USDIR Direction of the friction velocity (input).
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param TAUT Table TAUT (null if not allocated).
 * @param NTAUT Size of TAUT (0 if not allocated).
 * @param[in,out] MEAN Results (ST4_MEAN).
 */
void w3spr4_cpp(const float *A, const float *CG, const float *WN,
                const int *LLWS, float U, float UDIR, float TAUWX, float TAUWY,
                float USTAR, float USDIR, const St4SinGrid *GRID,
                const float *SIG, const float *DDEN, const float *ECOS,
                const float *ESIN, const float *TAUT, int NTAUT,
                St4MeanParameters *MEAN) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_w3sin4, bound in
 * w3src4md.F90 as BIND(C, name="w3sin4_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param K Wavenumber of each spectral bin (NSPEC).
 * @param U Wind speed.
 * @param USTAR Friction velocity.
 * @param DRAT Air/water density ratio.
 * @param AS Air-sea temperature difference.
 * @param USDIR Direction of the friction velocity.
 * @param Z0 Roughness length.
 * @param GRID Settings and constants (ST4_SIN_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DDEN Integration factors (NK).
 * @param DDEN2 Integration factors of each bin (NSPEC).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param TAUHFT Table TAUHFT (null if not allocated).
 * @param NTAUHFT Size of TAUHFT (0 if not allocated).
 * @param TAUHFT2 Table TAUHFT2 (null if not allocated).
 * @param NTAUHFT2 Size of TAUHFT2 (0 if not allocated).
 * @param FWTABLE Friction factor table FWTABLE(0:SIZEFWTABLE).
 * @param[out] STRESS Wave-supported stresses (ST4_STRESS).
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @param[out] LLWS Wind sea flags, 0 or 1 (NSPEC).
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int w3sin4_cpp(const float *A, const float *CG, const float *K, float U,
               float USTAR, float DRAT, float AS, float USDIR, float Z0,
               const St4SinGrid *GRID, const float *SIG, const float *SIG2,
               const float *DDEN, const float *DDEN2, const float *ECOS,
               const float *ESIN, const float *TAUHFT, int NTAUHFT,
               const float *TAUHFT2, int NTAUHFT2, const float *FWTABLE,
               St4Stress *STRESS, float *S, float *D, int *LLWS) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_tabu_stress, bound in
 * w3src4md.F90 as BIND(C, name="tabu_stress_cpp").
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param[out] TAUT Table TAUT(0:ITAUMAX,0:JUMAX).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 */
void tabu_stress_cpp(const St4TabGrid *GRID, float *TAUT,
                     St4TabIncrements *INC) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_tabu_tauhf, bound in
 * w3src4md.F90 as BIND(C, name="tabu_tauhf_cpp").
 * @param SIGMAX Highest radian frequency of the model.
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param[out] TAUHFT Table TAUHFT(0:IUSTAR,0:IALPHA).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 */
void tabu_tauhf_cpp(float SIGMAX, const St4TabGrid *GRID, float *TAUHFT,
                    St4TabIncrements *INC) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_tabu_tauhf2, bound in
 * w3src4md.F90 as BIND(C, name="tabu_tauhf2_cpp").
 * @param SIGMAX Highest radian frequency of the model.
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param COMPUTE 1 to compute the tables, 0 to set only the increments.
 * @param[out] TAUHFT Table TAUHFT(0:IUSTAR,0:IALPHA).
 * @param[out] TAUHFT2 Table TAUHFT2(0:IUSTAR,0:IALPHA,0:ILEVTAIL).
 * @param[in,out] INC Increments (ST4_TAB_INCREMENTS).
 */
void tabu_tauhf2_cpp(float SIGMAX, const St4TabGrid *GRID, int COMPUTE,
                     float *TAUHFT, float *TAUHFT2,
                     St4TabIncrements *INC) noexcept;

/**
 * @brief Fortran interface to ww4_st4::compute_insin4, bound in
 * w3src4md.F90 as BIND(C, name="insin4_cpp").
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param TH Directions TH(1:NTH).
 * @param DSIP Frequency bandwidths DSIP(1:NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param[out] SATINDICES Indices of the saturation (NSAT,NTH).
 * @param[out] SATWEIGHTS Weights of the saturation (NSAT,NTH).
 * @param[out] IKTAB Upper indices of the windows (LDIKTAB,NDTAB).
 * @param[out] DCKI Tabulated dissipation (NKHS,NKD).
 * @param[out] QBI Tabulated breaking probability (NKHS,NKD).
 * @param[out] CUMULW Weights of the cumulative effect (LDCUMULW,NSPEC).
 * @param[out] DIKCUMUL Difference in frequency bands of the cumulative
 * effect.
 * @return 0 on success, 1 if the work arrays could not be allocated.
 */
int insin4_cpp(const St4TabGrid *GRID, const float *SIG, const float *TH,
               const float *DSIP, const float *ECOS, int *SATINDICES,
               float *SATWEIGHTS, int *IKTAB, float *DCKI, float *QBI,
               float *CUMULW, int *DIKCUMUL) noexcept;

} // extern "C"

#endif // WW4_ST4_WW3_H
