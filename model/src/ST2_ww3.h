/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST2_ww3.h
 * @brief Declarations of the single-point Tolman and Chalikov (ST2) source
 * term routines for WAVEWATCH IV (WW4).
 * @details Declares the C++20 ST2 routines for the mean wave parameters
 * (W3SPR2), wind input (W3SIN2), whitecapping dissipation (W3SDS2) and the
 * table of the wind-wave interaction parameter (INPTAB with W3BETA) of the
 * WAVEWATCH III (WW3) Fortran module w3src2md.F90, and their C-compatible
 * interfaces called from w3src2md.F90. The spectra are wave action density
 * spectra N(k,theta), stored as 1-D arrays in Fortran order. The table is
 * owned by the C++ code. The method, the spectrum layout, the changes from
 * the Fortran code, the possible bugs that are kept and the references are
 * described in ST2_ww3.cpp. The structures and the extern "C" wrappers keep
 * the WW3 Fortran names (A, CG, FPI, CDSA0, ...) for easy cross-referencing
 * with w3src2md.F90.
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
 * @author Code Heritage: Converted from WAVEWATCH III (WW3) w3src2md.F90
 * (W3SPR2, W3SIN2, W3SDS2, INPTAB, W3BETA) by Hendrik L. Tolman and D.
 * Chalikov.
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */

#ifndef WW4_ST2_WW3_H
#define WW4_ST2_WW3_H

// System
#include <span>
#include <vector>

// --- St2Grid ----------------------------------------------------------------
/**
 * @brief Dimensions, settings and constants of the ST2 source terms (C
 * layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST2_GRID in w3src2md.F90. The member names are the WW3 Fortran names.
 */
struct St2Grid {
  int nk;       ///< Number of wavenumbers (NK).
  int nth;      ///< Number of directions (NTH).
  int nspec;    ///< Number of spectral bins (NSPEC).
  float dth;    ///< Directional increment in rad (DTH).
  float xfr;    ///< Frequency increment factor (XFR).
  float fte;    ///< Tail factor of the energy (FTE).
  float ftf;    ///< Tail factor of the mean frequency (FTF).
  float ftwn;   ///< Tail factor of the mean wavenumber (FTWN).
  float fttr;   ///< Tail factor of the mean period (FTTR).
  float fpimin; ///< Smallest nondimensional input peak frequency (FPIMIN).
  float zwind;  ///< Height of the wind speed in m (ZWIND).
  float facti1; ///< Factor of the frequency index (FACTI1).
  float facti2; ///< Offset of the frequency index (FACTI2).
  float fswell; ///< Reduction factor of the negative input (FSWELL).
  float xfh;    ///< Factor of the mixing scale frequency (XFH).
  float xf1;    ///< Factor of the start of the filter (XF1).
  float xf2;    ///< Factor of the end of the filter (XF2).
  float sdsaln; ///< Normalization of Phillips' constant (SDSALN).
  float cdsa0;  ///< Constant a0 of the high-frequency dissipation (CDSA0).
  float cdsa1;  ///< Constant a1 of the high-frequency dissipation (CDSA1).
  float cdsa2;  ///< Constant a2 of the high-frequency dissipation (CDSA2).
  float cdsb0;  ///< Constant b0 of the low-frequency dissipation (CDSB0).
  float cdsb1;  ///< Constant b1 of the low-frequency dissipation (CDSB1).
  float cdsb2;  ///< Constant b2 of the low-frequency dissipation (CDSB2).
  float cdsb3;  ///< Constant b3 of the low-frequency dissipation (CDSB3).
  float grav;   ///< Acceleration of gravity (GRAV of CONSTANTS).
  float tpi;    ///< 2 pi (TPI of CONSTANTS).
  float tpiinv; ///< 1 / (2 pi) (TPIINV of CONSTANTS).
  float g2pi3i; ///< 1 / (g^2 (2 pi)^3) (G2PI3I of CONSTANTS).
  float g1pi1i; ///< 1 / (g 2 pi) (G1PI1I of CONSTANTS).
};

// --- St2MeanParameters ------------------------------------------------------
/**
 * @brief Mean wave parameters of W3SPR2 (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * ST2_MEAN in w3src2md.F90.
 */
struct St2MeanParameters {
  float emean;  ///< Total energy (variance) (EMEAN).
  float fmean;  ///< Mean frequency in Hz (FMEAN).
  float wnmean; ///< Mean wavenumber (WNMEAN).
  float amax;   ///< Maximum of the action density spectrum (AMAX).
  float fp;     ///< Peak frequency in Hz (FP).
};

namespace ww4_st2 {

// --- BetaTable --------------------------------------------------------------
/**
 * @brief Interpolation table of the wind-wave interaction parameter beta of
 * Chalikov and Belevich (BETATB of INPTAB).
 * @details Entry (isiga, idrag) holds beta for the nondimensional apparent
 * frequency isiga * dsiga (isiga from -kNrSiga to kNrSiga + 1) and the drag
 * coefficient idrag * ddrag (idrag from 1 to kNrDrag + 1).
 */
class BetaTable {
public:
  static constexpr int kNrSiga = 400; ///< Table dimension (NRSIGA).
  static constexpr int kNrDrag = 20;  ///< Table dimension (NRDRAG).

  /**
   * @brief Constructs the table with all entries zero.
   * @param dsiga Increment of the nondimensional frequency (DSIGA).
   * @param ddrag Increment of the drag coefficient (DDRAG).
   */
  BetaTable(float dsiga, float ddrag);

  /// @brief Increment of the nondimensional frequency (DSIGA).
  /// @return The increment.
  [[nodiscard]] float dsiga() const noexcept { return dsiga_; }
  /// @brief Increment of the drag coefficient (DDRAG).
  /// @return The increment.
  [[nodiscard]] float ddrag() const noexcept { return ddrag_; }

  /**
   * @brief Entry BETATB(isiga, idrag).
   * @param isiga Index of the nondimensional frequency (-kNrSiga to
   * kNrSiga + 1).
   * @param idrag Index of the drag coefficient (1 to kNrDrag + 1).
   * @return The entry.
   */
  [[nodiscard]] float at(int isiga, int idrag) const noexcept;

  /**
   * @brief Sets entry BETATB(isiga, idrag).
   * @param isiga Index of the nondimensional frequency.
   * @param idrag Index of the drag coefficient.
   * @param value The value.
   */
  void set(int isiga, int idrag, float value) noexcept;

private:
  float dsiga_;              ///< DSIGA.
  float ddrag_;              ///< DDRAG.
  std::vector<float> table_; ///< Entries, isiga fastest.
};

// --- compute_w3beta ---------------------------------------------------------
/**
 * @brief Wind-wave interaction parameter beta of Chalikov and Belevich
 * (W3BETA).
 * @param oma Nondimensional apparent frequency.
 * @param cl Drag coefficient at height l.
 * @return Beta, multiplied by the density ratio.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
float compute_w3beta(float oma, float cl) noexcept;

// --- compute_inptab ---------------------------------------------------------
/**
 * @brief Interpolation table of beta (INPTAB).
 * @return The table.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
BetaTable compute_inptab();

// --- beta_table -------------------------------------------------------------
/**
 * @brief The table of beta used by the C interface, computed by
 * compute_inptab at the first call.
 * @return The table.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
const BetaTable &beta_table();

// --- compute_w3spr2 ---------------------------------------------------------
/**
 * @brief Mean wave parameters for the ST2 source terms (W3SPR2).
 * @param action_density Action density A(ith, ik) (size nth * nk).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param input_peak_frequency Input peak frequency in rad/s (FPI).
 * @param friction_velocity Friction velocity (USTAR).
 * @param grid Dimensions, settings and constants.
 * @param radian_frequency Radian frequencies SIG(1:NK) (size nk).
 * @param dden Integration factors DDEN (size nk).
 * @param[out] alfa Phillips' constant ALFA (size nk).
 * @return The mean parameters.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
St2MeanParameters compute_w3spr2(std::span<const float> action_density,
                                 std::span<const float> group_velocity,
                                 std::span<const float> wavenumber,
                                 float input_peak_frequency,
                                 float friction_velocity, const St2Grid &grid,
                                 std::span<const float> radian_frequency,
                                 std::span<const float> dden,
                                 std::span<float> alfa) noexcept;

// --- St2Wind ----------------------------------------------------------------
/**
 * @brief Wind at the reference height for W3SIN2.
 */
struct St2Wind {
  float speed;     ///< Wind speed U.
  float direction; ///< Direction UDIR in rad.
  float drag;      ///< Drag coefficient CD at ZWIND.
  float z0;        ///< Roughness length Z0.
};

// --- St2Bins ----------------------------------------------------------------
/**
 * @brief Radian frequencies and directions of the spectral bins.
 */
struct St2Bins {
  std::span<const float> sig;  ///< Radian frequencies SIG(1:NK).
  std::span<const float> sig2; ///< Radian frequency of each bin (SIG2).
  std::span<const float> dden; ///< Integration factors DDEN (NK).
  std::span<const float> ecos; ///< Cosine of the direction of each bin.
  std::span<const float> esin; ///< Sine of the direction of each bin.
};

// --- compute_w3sin2 ---------------------------------------------------------
/**
 * @brief Wind input source term (W3SIN2).
 * @param action_density Action density (size nspec).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumber of each spectral bin (size nspec).
 * @param wind Wind speed, direction, drag coefficient and roughness length.
 * @param grid Dimensions, settings and constants.
 * @param bins Frequencies and directions of the spectral bins.
 * @param table Interpolation table of beta.
 * @param[out] source_term Source term (size nspec).
 * @param[out] diagonal_term Diagonal term (size nspec).
 * @return The input peak frequency FPI in rad/s.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
float compute_w3sin2(std::span<const float> action_density,
                     std::span<const float> group_velocity,
                     std::span<const float> wavenumber, const St2Wind &wind,
                     const St2Grid &grid, const St2Bins &bins,
                     const BetaTable &table, std::span<float> source_term,
                     std::span<float> diagonal_term);

// --- compute_w3sds2 ---------------------------------------------------------
/**
 * @brief Whitecapping dissipation source term (W3SDS2).
 * @param action_density Action density A(ith, ik) (size nth * nk).
 * @param group_velocity Group velocities (size nk).
 * @param wavenumber Wavenumbers (size nk).
 * @param input_peak_frequency Input peak frequency in rad/s (FPI).
 * @param friction_velocity Friction velocity (USTAR).
 * @param alfa Phillips' constant (size nk).
 * @param grid Dimensions, settings and constants.
 * @param radian_frequency Radian frequencies SIG(1:NK+1) (size nk + 1).
 * @param dden Integration factors DDEN (size nk).
 * @param[out] source_term Source term (size nth * nk).
 * @param[out] diagonal_term Diagonal term (size nth * nk).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-03
 * @date Last update: 2026-12-03
 */
void compute_w3sds2(std::span<const float> action_density,
                    std::span<const float> group_velocity,
                    std::span<const float> wavenumber,
                    float input_peak_frequency, float friction_velocity,
                    std::span<const float> alfa, const St2Grid &grid,
                    std::span<const float> radian_frequency,
                    std::span<const float> dden, std::span<float> source_term,
                    std::span<float> diagonal_term);

} // namespace ww4_st2

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_st2::beta_table (INPTAB), bound in
 * w3src2md.F90 as BIND(C, name="inptab_cpp").
 * @return 0 on success, 1 if the table could not be allocated.
 */
int inptab_cpp() noexcept;

/**
 * @brief Fortran interface to ww4_st2::compute_w3spr2, bound in
 * w3src2md.F90 as BIND(C, name="w3spr2_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param WN Wavenumbers (NK).
 * @param FPI Input peak frequency.
 * @param USTAR Friction velocity.
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param DDEN Integration factors (NK).
 * @param[out] MEAN Mean parameters (ST2_MEAN).
 * @param[out] ALFA Phillips' constant (NK).
 */
void w3spr2_cpp(const float *A, const float *CG, const float *WN, float FPI,
                float USTAR, const St2Grid *GRID, const float *SIG,
                const float *DDEN, St2MeanParameters *MEAN,
                float *ALFA) noexcept;

/**
 * @brief Fortran interface to ww4_st2::compute_w3sin2, bound in
 * w3src2md.F90 as BIND(C, name="w3sin2_cpp").
 * @param A Action density (NSPEC).
 * @param CG Group velocities (NK).
 * @param K Wavenumber of each spectral bin (NSPEC).
 * @param U Wind speed.
 * @param UDIR Wind direction in rad.
 * @param CD Drag coefficient.
 * @param Z0 Roughness length.
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK).
 * @param SIG2 Radian frequency of each bin (NSPEC).
 * @param DDEN Integration factors (NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param ESIN Sine of the direction of each bin (NSPEC).
 * @param[out] FPI Input peak frequency.
 * @param[out] S Source term (NSPEC).
 * @param[out] D Diagonal term (NSPEC).
 * @return 0 on success, 1 if the table or the work array could not be
 * allocated.
 */
int w3sin2_cpp(const float *A, const float *CG, const float *K, float U,
               float UDIR, float CD, float Z0, const St2Grid *GRID,
               const float *SIG, const float *SIG2, const float *DDEN,
               const float *ECOS, const float *ESIN, float *FPI, float *S,
               float *D) noexcept;

/**
 * @brief Fortran interface to ww4_st2::compute_w3sds2, bound in
 * w3src2md.F90 as BIND(C, name="w3sds2_cpp").
 * @param A Action density A(NTH,NK).
 * @param CG Group velocities (NK).
 * @param K Wavenumbers (NK).
 * @param FPI Input peak frequency.
 * @param USTAR Friction velocity.
 * @param ALFA Phillips' constant (NK).
 * @param GRID Dimensions, settings and constants (ST2_GRID).
 * @param SIG Radian frequencies SIG(1:NK+1).
 * @param DDEN Integration factors (NK).
 * @param[out] S Source term (NTH,NK).
 * @param[out] D Diagonal term (NTH,NK).
 * @return 0 on success, 1 if the work array could not be allocated.
 */
int w3sds2_cpp(const float *A, const float *CG, const float *K, float FPI,
               float USTAR, const float *ALFA, const St2Grid *GRID,
               const float *SIG, const float *DDEN, float *S,
               float *D) noexcept;

} // extern "C"

#endif // WW4_ST2_WW3_H
