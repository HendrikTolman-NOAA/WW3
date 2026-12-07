/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_tables_ww3.h
 * @brief Declarations of the lookup tables of the Ardhuin et al. (ST4) source
 * terms for WAVEWATCH IV (WW4), with their table file.
 * @details The tables of ST4 (TAUT, TAUHFT and TAUHFT2 of the wind input and
 * the friction velocity, SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI and CUMULW
 * of the dissipation, with DIKCUMUL and the increments of the stress tables)
 * are owned by the C++ code, for a single grid (WW4 has no multi-grid
 * approach). They are built when the model definition file is read or
 * written (INSIN4 in w3src4md.F90): all tables are read from the NetCDF-4
 * table file st4tab.nc if it exists and was made with the same dimensions,
 * settings and spectral grid (stored in the file), otherwise they are
 * computed and the file is written. The file contents, the validity check
 * and the changes from the Fortran code are described in ST4_tables_ww3.cpp.
 * The computations are in ST4_ww3.cpp.
 *
 * Without NetCDF (CMake option NETCDF off, macro ST4_HAVE_NETCDF not
 * defined), all tables are computed each time and no file is written.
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
 * @author Code Heritage: Replaces the table storage of w3src4md.F90 (TAUT,
 * TAUHFT, TAUHFT2), w3gdatmd.F90 (SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI,
 * CUMULW), the tables in the model definition file (w3iogrmd.F90) and the
 * file ST4TABUHF2.bin of TABU_TAUHF2 (w3src4md.F90) by F. Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */

#ifndef WW4_ST4_TABLES_WW3_H
#define WW4_ST4_TABLES_WW3_H

// Local
#include "ST4_ww3.h"

// System
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace ww4_st4 {

// --- St4TableFileStatus -----------------------------------------------------
/**
 * @brief Result of the reading or writing of a table file.
 */
enum class St4TableFileStatus : std::uint8_t {
  kValid = 0,      ///< File valid and read, or written.
  kMissing = 1,    ///< File does not exist.
  kMismatch = 2,   ///< File valid, but for other dimensions or settings.
  kUnreadable = 3, ///< File corrupt or inconsistent, or write error.
  kNoNetcdf = 4,   ///< Library built without NetCDF.
};

// --- St4TableFileResult -----------------------------------------------------
/**
 * @brief Status and explanation of a table file operation.
 */
struct St4TableFileResult {
  St4TableFileStatus status = St4TableFileStatus::kValid; ///< The status.
  std::string reason; ///< Explanation for a status other than kValid.
};

// --- St4TableSettings -------------------------------------------------------
/**
 * @brief Dimensions, settings and spectral grid that determine the tables
 * (all stored in the table file).
 * @details TAUT and TAUHFT are used for stress, TAUHFT2 for stress and
 * shelter.
 */
struct St4TableSettings {
  St4TabGrid grid{};       ///< Dimensions, settings and constants.
  float sigmax{};          ///< Highest radian frequency SIG(NK) (SIGMAX).
  bool stress{};           ///< Tables of the stress used (SINTAILPAR(1) > 0.5).
  bool shelter{};          ///< Table TAUHFT2 used (also TTAUWSHELTER > 0).
  std::vector<float> sig;  ///< Radian frequencies SIG(1:NK).
  std::vector<float> th;   ///< Directions TH(1:NTH) in rad.
  std::vector<float> dsip; ///< Frequency bandwidths DSIP(1:NK).
  std::vector<float> ecos; ///< Cosine of the direction of each bin (NSPEC).
};

// --- St4Tables --------------------------------------------------------------
/**
 * @brief Lookup tables of ST4 (single grid), in Fortran order.
 * @details TAUT and TAUHFT are empty unless settings.stress, TAUHFT2 is empty
 * unless settings.shelter. The other tables always have the dimensions of
 * the former Fortran arrays (DCKI and QBI zero unless grid.ssdsbck > 0,
 * CUMULW zero unless grid.ssdsc3 < 0).
 */
struct St4Tables {
  St4TableSettings settings{};   ///< Settings of the tables.
  St4TabIncrements inc{};        ///< Increments of TAUT, TAUHFT and TAUHFT2.
  int dikcumul{};                ///< DIKCUMUL of INSIN4.
  std::vector<float> taut;       ///< TAUT(0:ITAUMAX, 0:JUMAX).
  std::vector<float> tauhft;     ///< TAUHFT(0:IUSTAR, 0:IALPHA).
  std::vector<float> tauhft2;    ///< TAUHFT2(0:IUSTAR, 0:IALPHA, 0:ILEVTAIL).
  std::vector<int> satindices;   ///< SATINDICES(nsat, nth).
  std::vector<float> satweights; ///< SATWEIGHTS(nsat, nth).
  std::vector<int> iktab;        ///< IKTAB(ldiktab, ndtab).
  std::vector<float> dcki;       ///< DCKI(nkhs, nkd).
  std::vector<float> qbi;        ///< QBI(nkhs, nkd).
  std::vector<float> cumulw;     ///< CUMULW(ldcumulw, nspec).
};

// --- St4TableReport ---------------------------------------------------------
/**
 * @brief Results of the table file operations of build_tables.
 */
struct St4TableReport {
  St4TableFileResult read;  ///< Result of the reading.
  St4TableFileResult write; ///< Result of the writing (if written).
  bool written{};           ///< True if the writing was attempted.
};

// --- settings_difference ----------------------------------------------------
/**
 * @brief First difference between two sets of settings.
 * @details All dimensions, settings, flags and the spectral grid are
 * compared; the real values bitwise.
 * @param a The first settings.
 * @param b The second settings.
 * @return Name of the first setting that differs, empty if all are equal.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] std::string settings_difference(const St4TableSettings &a,
                                              const St4TableSettings &b);

// --- read_table_file --------------------------------------------------------
/**
 * @brief Checks and reads all tables of a table file.
 * @param path File name.
 * @param[in,out] tables The tables; settings are used for the check, and all
 * tables, DIKCUMUL and the increments are set if the file is valid.
 * @return kValid if read, otherwise the status (tables unchanged).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
[[nodiscard]] St4TableFileResult read_table_file(std::string_view path,
                                                 St4Tables &tables);

// --- write_table_file -------------------------------------------------------
/**
 * @brief Writes all tables, with their settings, to a table file.
 * @param path File name.
 * @param tables The tables.
 * @return kValid if written, kUnreadable for an error, kNoNetcdf.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
[[nodiscard]] St4TableFileResult write_table_file(std::string_view path,
                                                  const St4Tables &tables);

// --- build_tables -----------------------------------------------------------
/**
 * @brief Builds the tables (INSIN4 and the TABU routines).
 * @param settings Settings of the tables, with the spectral grid.
 * @param path Name of the table file.
 * @param[out] report Results of the file operations.
 * @return The tables.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
[[nodiscard]] std::unique_ptr<St4Tables>
build_tables(const St4TableSettings &settings, std::string_view path,
             St4TableReport &report);

// --- store_tables -----------------------------------------------------------
/**
 * @brief Stores the tables, replacing earlier tables (single grid).
 * @details If the earlier tables have other settings, more than one grid is
 * used with ST4, which the single set of tables does not support; this is
 * recorded (tables_conflict).
 * @pre No computation uses the tables during the call.
 * @param tables The tables.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
void store_tables(std::unique_ptr<St4Tables> tables);

// --- find_tables ------------------------------------------------------------
/**
 * @brief The stored tables.
 * @return The tables, or nullptr if not stored.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
[[nodiscard]] const St4Tables *find_tables() noexcept;

// --- tables_conflict --------------------------------------------------------
/**
 * @brief True if tables with different settings were stored (more than one
 * grid with ST4, not supported).
 * @return The flag (stays set).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
[[nodiscard]] bool tables_conflict() noexcept;

} // namespace ww4_st4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to ww4_st4::build_tables and
 * ww4_st4::store_tables, bound in w3src4md.F90 as
 * BIND(C, name="st4_tables_init_cpp").
 * @param GRID Settings and constants (ST4_TAB_GRID).
 * @param SIGMAX Highest radian frequency SIG(NK).
 * @param STRESS 1 if SINTAILPAR(1) > 0.5.
 * @param SHELTER 1 if TTAUWSHELTER > 0.
 * @param SIG Radian frequencies SIG(1:NK).
 * @param TH Directions TH(1:NTH).
 * @param DSIP Frequency bandwidths DSIP(1:NK).
 * @param ECOS Cosine of the direction of each bin (NSPEC).
 * @param FNAME Name of the table file (not null terminated).
 * @param LFNAME Length of FNAME.
 * @param[out] RSTATUS Status of the reading (St4TableFileStatus).
 * @param[out] WSTATUS Status of the writing (St4TableFileStatus), -1 if not
 * written.
 * @param[out] REASON Explanation of the statuses, blank padded.
 * @param LREASON Length of REASON.
 * @return 0 on success, 1 if the tables could not be allocated.
 */
int st4_tables_init_cpp(const St4TabGrid *GRID, float SIGMAX, int STRESS,
                        int SHELTER, const float *SIG, const float *TH,
                        const float *DSIP, const float *ECOS, const char *FNAME,
                        int LFNAME, int *RSTATUS, int *WSTATUS, char *REASON,
                        int LREASON) noexcept;

} // extern "C"

#endif // WW4_ST4_TABLES_WW3_H
