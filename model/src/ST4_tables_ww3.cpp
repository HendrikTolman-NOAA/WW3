/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file ST4_tables_ww3.cpp
 * @brief Implementation of the lookup tables of the Ardhuin et al. (ST4)
 * source terms for WAVEWATCH IV (WW4), with their table file.
 * @details Fourth stage of the conversion of ST4 (declarations in
 * ST4_tables_ww3.h): the C++ code owns the tables of ST4, for a single grid
 * (WW4 has no multi-grid approach), and stores the expensive tables in a
 * separate table file, as the grid files of the Xnl library (NL2,
 * xnl4v5_io.cpp). The computations of the tables (INSIN4 and the TABU
 * routines) are in ST4_ww3.cpp.
 *
 * Building the tables (build_tables, called by INSIN4 of w3src4md.F90 each
 * time W3IOGR reads or writes the model definition file):
 * - The expensive tables are TAUT and TAUHFT (used for SINTAILPAR(1) > 0.5),
 *   TAUHFT2 (also TTAUWSHELTER > 0), and DCKI and QBI (SSDSBCK > 0). They are
 *   read from the table file if it is valid for the settings; otherwise they
 *   are computed and the file is written. If none of them is used, there is
 *   no table file.
 * - The cheap tables SATINDICES, SATWEIGHTS, IKTAB and CUMULW, DIKCUMUL and
 *   the increments of the stress tables (DELU, DELTAUW, DELUST, DELALP,
 *   DELTAIL) are computed each time.
 * - One set of tables is stored, for a single grid; W3SDS4, W3SIN4, W3SPR4
 *   and CALC_USTAR use these tables. The set is replaced each time the model
 *   definition file is read or written; this must not happen during a
 *   computation with the tables (W3IOGR is not called in parallel regions).
 *
 * File name: FNMPRE//'st4tab.nc' (set by W3IOGR), next to the model
 * definition file.
 *
 * Single grid (since 07-Dec-2026, WW4 will not include the multi-grid
 * approach of WW3): with several grids (ww3_multi, also input grids), each
 * read of a model definition file replaces the tables and rewrites the
 * table file for its settings, so that all grids use the tables of the grid
 * read last. The C interfaces of ST4_ww3.cpp stop the program for grids with
 * other dimensions of the tables (NK, NTH, and the dimensions of the stress
 * tables) or other flags (SINTAILPAR(1), TTAUWSHELTER), but grids with the
 * same dimensions and other settings silently use the wrong tables. This
 * does not cover all WW3 capabilities: the Fortran code had SATINDICES,
 * SATWEIGHTS, IKTAB, DCKI, QBI and CUMULW for each grid (TAUT, TAUHFT and
 * TAUHFT2 were shared, see below).
 *
 * File contents (NetCDF-4, format version 1):
 * - Global attributes: title, source, format_version, the flags stress,
 *   shelter and breaking (0 or 1), and all settings that determine the
 *   tables: itaumax, jumax, iustar, ialpha, ilevtail, nkhs, nkd, nkhi,
 *   fac_kd2 (integers), and sigmax, umax, tauwmax, aalpha, bbeta, zzalp,
 *   zz0max, zzwnd, kappa, grav, fac_kd1, khsmax, khmax, ssdsbck, ssdshck,
 *   ssdsabk, ssdspbk (floats).
 * - With stress: taut(taut_u10, taut_tauw) and tauhft(alpha, ustar); with
 *   shelter also tauhft2(level, alpha, ustar); with breaking dcki(kd, khs)
 *   and qbi(kd, khs). The NetCDF dimensions are listed slowest first, so
 *   that the variables have the Fortran order of TAUT(0:ITAUMAX,0:JUMAX),
 *   TAUHFT(0:IUSTAR,0:IALPHA), TAUHFT2(0:IUSTAR,0:IALPHA,0:ILEVTAIL),
 *   DCKI(NKHS,NKD) and QBI(NKHS,NKD). The variables are compressed (deflate
 *   level 1 with shuffle, lossless).
 *
 * Validity check of an existing file: the format version and the flags must
 * be equal, and the settings of the tables that are used must be bitwise
 * equal (stress: itaumax, jumax, iustar, ialpha, sigmax, umax, tauwmax,
 * aalpha, bbeta, zzalp, zz0max, zzwnd, kappa, grav; shelter: also ilevtail;
 * breaking: nkhs, nkd, nkhi, fac_kd2, fac_kd1, khsmax, khmax, ssdsbck,
 * ssdshck, ssdsabk, ssdspbk, grav). The constants of the computations in
 * ST4_ww3.cpp are not stored; a change of these needs a new format version.
 * A missing file, a file that cannot be read or has variables with other
 * sizes (unreadable), and a valid file for other settings (mismatch) all
 * lead to new tables and a new file. Files are written to a temporary name
 * that is unique for the process and then renamed, so that an interrupted
 * write does not leave a corrupt file. The status and the reason are
 * returned to the Fortran code (INSIN4), which writes the messages; the
 * library writes no output.
 *
 * Changes from the Fortran code:
 * - The tables are no longer stored in the model definition file (the
 *   version VERGRD of w3iogrmd.F90 is changed), and the file ST4TABUHF2.bin
 *   of TABU_TAUHF2 is replaced by the table file. The arrays TAUT, TAUHFT,
 *   TAUHFT2, the increments and DIKCUMUL of w3src4md.F90, and SATINDICES,
 *   SATWEIGHTS, IKTAB, DCKI, QBI and CUMULW of w3gdatmd.F90 are removed, as
 *   are the Fortran routines TABU_STRESS, TABU_TAUHF and TABU_TAUHF2.
 * - The tables are the same as before: they are computed by the same code
 *   (ST4_ww3.cpp), or read from a file with the values of this code.
 * - The increments are computed from the settings each time
 *   (compute_tab_increments, the same expressions as the TABU routines);
 *   DELTAIL is also set without sheltering, where it is not used.
 * - Without NetCDF, all tables are computed each time W3IOGR reads the
 *   model definition file (as INSIN4 did for SINTAILPAR(1) > 0.5, except
 *   for TAUT, TAUHFT and TAUHFT2).
 *
 * Possible bug of the Fortran code that is kept for a single grid: TAUT,
 * TAUHFT, TAUHFT2 and the increments were module variables shared by all
 * grids. With several grids (ww3_multi), the model definition file of each
 * grid overwrote them, so that the tables of the grid read last were used by
 * all grids, also with another highest frequency SIG(NK), AALPHA, BBETA,
 * ZZALP, TTAUWSHELTER or SINTAILPAR(1). This now applies to all tables (see
 * single grid above).
 *
 * Possible bugs of the Fortran code that no longer apply (documented
 * 04-Dec-2026, the results do not change):
 * - TABU_TAUHF2 accepted a truncated file ST4TABUHF2.bin and did not close
 *   unit 993 for some mismatches; its check did not include ZZ0MAX or the
 *   flags.
 * - INSIN4 allocated DCKI and QBI again, which detached them from the data
 *   structure of the grid (the values were the same).
 * - W3SDS4 stored DIKCUMUL in a module variable at each call (a write to
 *   shared data in the per-point computation); the module variable is
 *   removed.
 * - When the model definition file was read, the tables of INSIN4 were read
 *   and then computed again (for SINTAILPAR(1) > 0.5).
 *
 * Not handled (please review): with MPI, each process builds the tables.
 * If the file is missing or invalid, each process computes the
 * tables and writes the file (the unique temporary names and the rename keep
 * the file valid, but the work is repeated). The table file is normally
 * written by ww3_grid, before the parallel run.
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

// Local
#include "ST4_tables_ww3.h"
#include "ST4_ww3.h"

// Library
#ifdef ST4_HAVE_NETCDF
#include <netcdf.h>
#endif

// System
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <new>
#include <random>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace ww4_st4 {

namespace {

// --- fail -------------------------------------------------------------------
/**
 * @brief Result with a status other than kValid.
 * @param status The status.
 * @param reason The explanation.
 * @return The result.
 */
St4TableFileResult fail(const St4TableFileStatus status, std::string reason) {
  return St4TableFileResult{.status = status, .reason = std::move(reason)};
}

// --- TableSizes -------------------------------------------------------------
/**
 * @brief Sizes of the tables of a grid.
 */
struct TableSizes {
  std::size_t taut;    ///< Size of TAUT.
  std::size_t tauhft;  ///< Size of TAUHFT.
  std::size_t tauhft2; ///< Size of TAUHFT2.
  std::size_t sat;     ///< Size of SATINDICES and SATWEIGHTS.
  std::size_t iktab;   ///< Size of IKTAB.
  std::size_t dcki;    ///< Size of DCKI and QBI.
  std::size_t cumulw;  ///< Size of CUMULW.
};

// --- table_sizes ------------------------------------------------------------
/**
 * @brief Sizes of the tables for the dimensions of the settings.
 * @param g Dimensions.
 * @return The sizes.
 */
TableSizes table_sizes(const St4TabGrid &g) noexcept {
  const auto n = [](const int value) {
    return static_cast<std::size_t>(value);
  };
  const std::size_t nuva = (n(g.iustar) + 1) * (n(g.ialpha) + 1);
  return TableSizes{
      .taut = (n(g.itaumax) + 1) * (n(g.jumax) + 1),
      .tauhft = nuva,
      .tauhft2 = nuva * (n(g.ilevtail) + 1),
      .sat = n(g.nsat) * n(g.nth),
      .iktab = n(g.ldiktab) * n(g.ndtab),
      .dcki = n(g.nkhs) * n(g.nkd),
      .cumulw = n(g.ldcumulw) * n(g.nspec),
  };
}

// --- uses_breaking ----------------------------------------------------------
/**
 * @brief True if DCKI and QBI are computed (SSDSBCK > 0).
 * @param settings Settings of the tables.
 * @return The flag.
 */
bool uses_breaking(const St4TableSettings &settings) noexcept {
  return settings.grid.ssdsbck > 0;
}

#ifdef ST4_HAVE_NETCDF

// --- Constants --------------------------------------------------------------
/// Version of the file format.
constexpr int kFormatVersion = 1;

/// Tables of the file that depend on a setting.
enum class Group : std::uint8_t {
  kStress,           ///< TAUT and TAUHFT.
  kShelter,          ///< TAUHFT2.
  kBreaking,         ///< DCKI and QBI.
  kStressOrBreaking, ///< All tables.
};

// --- NcFile -----------------------------------------------------------------
/**
 * @brief Owner of an open NetCDF file id (closes the file).
 * @details Not copyable or movable (Rule of Five).
 */
class NcFile {
public:
  /**
   * @brief Takes ownership of an open file id.
   * @param id The file id.
   */
  explicit NcFile(const int id) noexcept : id_(id) {}
  NcFile(const NcFile &) = delete;
  NcFile &operator=(const NcFile &) = delete;
  NcFile(NcFile &&) = delete;
  NcFile &operator=(NcFile &&) = delete;
  /// Closes the file if still open.
  ~NcFile() {
    if (id_ >= 0) {
      (void)nc_close(id_);
    }
  }
  /**
   * @brief Closes the file.
   * @return The NetCDF status.
   */
  int close() noexcept {
    const int status = nc_close(id_);
    id_ = -1;
    return status;
  }
  /**
   * @brief The file id.
   * @return The id.
   */
  [[nodiscard]] int id() const noexcept { return id_; }

private:
  int id_; ///< File id, -1 after closing.
};

// --- nc_text ----------------------------------------------------------------
/**
 * @brief Explanation of a NetCDF error.
 * @param what The operation.
 * @param status The NetCDF status.
 * @return The explanation.
 */
std::string nc_text(const std::string_view what, const int status) {
  return std::string(what) + ": " + nc_strerror(status);
}

// --- IntField ---------------------------------------------------------------
/**
 * @brief Integer setting stored as an attribute.
 */
struct IntField {
  const char *name;        ///< Attribute name.
  int St4TabGrid::*member; ///< Setting.
  Group group;             ///< Tables that depend on the setting.
};

/// Integer settings of the tables.
constexpr std::array kIntFields{
    IntField{
        .name = "itaumax",
        .member = &St4TabGrid::itaumax,
        .group = Group::kStress,
    },
    IntField{
        .name = "jumax",
        .member = &St4TabGrid::jumax,
        .group = Group::kStress,
    },
    IntField{
        .name = "iustar",
        .member = &St4TabGrid::iustar,
        .group = Group::kStress,
    },
    IntField{
        .name = "ialpha",
        .member = &St4TabGrid::ialpha,
        .group = Group::kStress,
    },
    IntField{
        .name = "ilevtail",
        .member = &St4TabGrid::ilevtail,
        .group = Group::kShelter,
    },
    IntField{
        .name = "nkhs",
        .member = &St4TabGrid::nkhs,
        .group = Group::kBreaking,
    },
    IntField{
        .name = "nkd",
        .member = &St4TabGrid::nkd,
        .group = Group::kBreaking,
    },
    IntField{
        .name = "nkhi",
        .member = &St4TabGrid::nkhi,
        .group = Group::kBreaking,
    },
    IntField{
        .name = "fac_kd2",
        .member = &St4TabGrid::fac_kd2,
        .group = Group::kBreaking,
    },
};

// --- FloatField -------------------------------------------------------------
/**
 * @brief Real setting stored as an attribute.
 */
struct FloatField {
  const char *name;          ///< Attribute name.
  float St4TabGrid::*member; ///< Setting.
  Group group;               ///< Tables that depend on the setting.
};

/// Real settings of the tables (SIGMAX is stored separately).
constexpr std::array kFloatFields{
    FloatField{
        .name = "umax",
        .member = &St4TabGrid::umax,
        .group = Group::kStress,
    },
    FloatField{
        .name = "tauwmax",
        .member = &St4TabGrid::tauwmax,
        .group = Group::kStress,
    },
    FloatField{
        .name = "aalpha",
        .member = &St4TabGrid::aalpha,
        .group = Group::kStress,
    },
    FloatField{
        .name = "bbeta",
        .member = &St4TabGrid::bbeta,
        .group = Group::kStress,
    },
    FloatField{
        .name = "zzalp",
        .member = &St4TabGrid::zzalp,
        .group = Group::kStress,
    },
    FloatField{
        .name = "zz0max",
        .member = &St4TabGrid::zz0max,
        .group = Group::kStress,
    },
    FloatField{
        .name = "zzwnd",
        .member = &St4TabGrid::zzwnd,
        .group = Group::kStress,
    },
    FloatField{
        .name = "kappa",
        .member = &St4TabGrid::kappa,
        .group = Group::kStress,
    },
    FloatField{
        .name = "grav",
        .member = &St4TabGrid::grav,
        .group = Group::kStressOrBreaking,
    },
    FloatField{
        .name = "fac_kd1",
        .member = &St4TabGrid::fac_kd1,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "khsmax",
        .member = &St4TabGrid::khsmax,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "khmax",
        .member = &St4TabGrid::khmax,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "ssdsbck",
        .member = &St4TabGrid::ssdsbck,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "ssdshck",
        .member = &St4TabGrid::ssdshck,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "ssdsabk",
        .member = &St4TabGrid::ssdsabk,
        .group = Group::kBreaking,
    },
    FloatField{
        .name = "ssdspbk",
        .member = &St4TabGrid::ssdspbk,
        .group = Group::kBreaking,
    },
};

// --- Flags ------------------------------------------------------------------
/**
 * @brief Tables of the file for the settings.
 */
struct Flags {
  bool stress;   ///< TAUT and TAUHFT.
  bool shelter;  ///< TAUHFT2.
  bool breaking; ///< DCKI and QBI.
};

// --- file_flags -------------------------------------------------------------
/**
 * @brief Tables of the file for the settings.
 * @param settings Settings of the tables.
 * @return The flags.
 */
Flags file_flags(const St4TableSettings &settings) noexcept {
  return Flags{
      .stress = settings.stress,
      .shelter = settings.stress && settings.shelter,
      .breaking = uses_breaking(settings),
  };
}

// --- checked ----------------------------------------------------------------
/**
 * @brief True if a setting of the group is checked for the flags.
 * @param group The group.
 * @param flags The tables of the file.
 * @return The flag.
 */
bool checked(const Group group, const Flags &flags) noexcept {
  switch (group) {
  case Group::kStress:
    return flags.stress;
  case Group::kShelter:
    return flags.shelter;
  case Group::kBreaking:
    return flags.breaking;
  case Group::kStressOrBreaking:
    return flags.stress || flags.breaking;
  }
  return true;
}

// --- check_int --------------------------------------------------------------
/**
 * @brief Checks an integer attribute of an open table file.
 * @param ncid The file id.
 * @param name Attribute name.
 * @param expected The current value.
 * @return kValid, kMismatch or kUnreadable.
 */
St4TableFileResult check_int(const int ncid, const char *const name,
                             const int expected) {
  int value = 0;
  const int status = nc_get_att_int(ncid, NC_GLOBAL, name, &value);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  if (value != expected) {
    return fail(St4TableFileStatus::kMismatch,
                std::string(name) + ": file " + std::to_string(value) +
                    ", expected " + std::to_string(expected));
  }
  return {};
}

// --- check_float ------------------------------------------------------------
/**
 * @brief Checks a real attribute of an open table file (bitwise, the same
 * settings give the same tables).
 * @param ncid The file id.
 * @param name Attribute name.
 * @param expected The current value.
 * @return kValid, kMismatch or kUnreadable.
 */
St4TableFileResult check_float(const int ncid, const char *const name,
                               const float expected) {
  float value = 0.0F;
  const int status = nc_get_att_float(ncid, NC_GLOBAL, name, &value);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  if (std::bit_cast<std::uint32_t>(value) !=
      std::bit_cast<std::uint32_t>(expected)) {
    return fail(St4TableFileStatus::kMismatch, std::string(name) + " differs");
  }
  return {};
}

// --- check_open_file --------------------------------------------------------
/**
 * @brief Checks the attributes of an open table file: the format version,
 * the flags and the settings of the tables that are used.
 * @param ncid The file id.
 * @param settings The current settings.
 * @return kValid, kMismatch or kUnreadable.
 */
St4TableFileResult check_open_file(const int ncid,
                                   const St4TableSettings &settings) {
  St4TableFileResult result = check_int(ncid, "format_version", kFormatVersion);
  const Flags flags = file_flags(settings);
  for (const auto &[name, flag] : {
           std::pair{"stress", flags.stress},
           std::pair{"shelter", flags.shelter},
           std::pair{"breaking", flags.breaking},
       }) {
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
    result = check_int(ncid, name, flag ? 1 : 0);
  }
  for (const IntField &field : kIntFields) {
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
    if (checked(field.group, flags)) {
      result = check_int(ncid, field.name, settings.grid.*field.member);
    }
  }
  if (result.status == St4TableFileStatus::kValid && flags.stress) {
    result = check_float(ncid, "sigmax", settings.sigmax);
  }
  for (const FloatField &field : kFloatFields) {
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
    if (checked(field.group, flags)) {
      result = check_float(ncid, field.name, settings.grid.*field.member);
    }
  }
  return result;
}

// --- read_variable ----------------------------------------------------------
/**
 * @brief Reads a real variable with a given total size.
 * @param ncid The file id.
 * @param name Variable name.
 * @param size Expected number of values.
 * @param[out] values The values.
 * @return kValid or kUnreadable.
 */
St4TableFileResult read_variable(const int ncid, const char *const name,
                                 const std::size_t size,
                                 std::vector<float> &values) {
  int varid = 0;
  int ndims = 0;
  int status = nc_inq_varid(ncid, name, &varid);
  if (status == NC_NOERR) {
    status = nc_inq_varndims(ncid, varid, &ndims);
  }
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  std::vector<int> dimids(static_cast<std::size_t>(std::max(ndims, 0)));
  status = nc_inq_vardimid(ncid, varid, dimids.data());
  std::size_t total = 1;
  for (const int dimid : dimids) {
    std::size_t length = 0;
    if (status == NC_NOERR) {
      status = nc_inq_dimlen(ncid, dimid, &length);
    }
    total *= length;
  }
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  if (ndims < 1 || total != size) {
    return fail(St4TableFileStatus::kUnreadable,
                std::string(name) + ": inconsistent size");
  }
  values.assign(size, 0.0F);
  status = nc_get_var_float(ncid, varid, values.data());
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  return {};
}

// --- FileVariable -----------------------------------------------------------
/**
 * @brief A table of the file with its dimensions (slowest first).
 */
struct FileVariable {
  const char *name;                        ///< Variable name.
  std::vector<const char *> dims;          ///< Dimension names.
  std::vector<std::size_t> lengths;        ///< Dimension lengths.
  std::vector<float> St4Tables::*values{}; ///< The table.
};

// --- file_variables ---------------------------------------------------------
/**
 * @brief The tables of the file for a table set.
 * @param tables The table set.
 * @return The variables, in the order of the file.
 */
std::vector<FileVariable> file_variables(const St4Tables &tables) {
  const St4TabGrid &g = tables.settings.grid;
  const Flags flags = file_flags(tables.settings);
  const auto n = [](const int value) {
    return static_cast<std::size_t>(value);
  };
  std::vector<FileVariable> vars;
  if (flags.stress) {
    vars.push_back(FileVariable{
        .name = "taut",
        .dims = {"taut_u10", "taut_tauw"},
        .lengths = {n(g.jumax) + 1, n(g.itaumax) + 1},
        .values = &St4Tables::taut,
    });
    vars.push_back(FileVariable{
        .name = "tauhft",
        .dims = {"alpha", "ustar"},
        .lengths = {n(g.ialpha) + 1, n(g.iustar) + 1},
        .values = &St4Tables::tauhft,
    });
  }
  if (flags.shelter) {
    vars.push_back(FileVariable{
        .name = "tauhft2",
        .dims = {"level", "alpha", "ustar"},
        .lengths = {n(g.ilevtail) + 1, n(g.ialpha) + 1, n(g.iustar) + 1},
        .values = &St4Tables::tauhft2,
    });
  }
  if (flags.breaking) {
    for (const auto &[name, values] : {
             std::pair{"dcki", &St4Tables::dcki},
             std::pair{"qbi", &St4Tables::qbi},
         }) {
      vars.push_back(FileVariable{
          .name = name,
          .dims = {"kd", "khs"},
          .lengths = {n(g.nkd), n(g.nkhs)},
          .values = values,
      });
    }
  }
  return vars;
}

// --- define_file ------------------------------------------------------------
/**
 * @brief Defines the dimensions, variables and attributes of a table file.
 * @param ncid The file id.
 * @param tables The table set.
 * @param vars The variables.
 * @param[out] varids Ids of the variables.
 * @return The NetCDF status of the first failure, or NC_NOERR.
 */
int define_file(const int ncid, const St4Tables &tables,
                const std::vector<FileVariable> &vars,
                std::vector<int> &varids) {
  int status = NC_NOERR;
  const auto check = [&status](const int result) {
    if (status == NC_NOERR) {
      status = result;
    }
  };
  std::vector<std::pair<std::string_view, int>> defined;
  const auto dimension = [&](const char *const name, const std::size_t length) {
    const auto found =
        std::ranges::find(defined, std::string_view(name),
                          &std::pair<std::string_view, int>::first);
    if (found != defined.end()) {
      return found->second;
    }
    int dimid = 0;
    check(nc_def_dim(ncid, name, length, &dimid));
    defined.emplace_back(name, dimid);
    return dimid;
  };
  varids.clear();
  for (const FileVariable &var : vars) {
    std::vector<int> dimids;
    dimids.reserve(var.dims.size());
    for (std::size_t i = 0; i < var.dims.size(); ++i) {
      dimids.push_back(dimension(var.dims[i], var.lengths[i]));
    }
    int varid = 0;
    check(nc_def_var(ncid, var.name, NC_FLOAT, static_cast<int>(dimids.size()),
                     dimids.data(), &varid));
    check(nc_def_var_deflate(ncid, varid, 1, 1, 1));
    varids.push_back(varid);
  }

  constexpr std::string_view title =
      "Lookup tables of the ST4 source terms (WAVEWATCH IV)";
  constexpr std::string_view source =
      "ST4_tables_ww3.cpp (WAVEWATCH IV), tables of INSIN4 and the TABU "
      "routines of w3src4md.F90 by F. Ardhuin";
  check(nc_put_att_text(ncid, NC_GLOBAL, "title", title.size(), title.data()));
  check(
      nc_put_att_text(ncid, NC_GLOBAL, "source", source.size(), source.data()));
  check(nc_put_att_int(ncid, NC_GLOBAL, "format_version", NC_INT, 1,
                       &kFormatVersion));
  const Flags flags = file_flags(tables.settings);
  for (const auto &[name, flag] : {
           std::pair{"stress", flags.stress},
           std::pair{"shelter", flags.shelter},
           std::pair{"breaking", flags.breaking},
       }) {
    const int value = flag ? 1 : 0;
    check(nc_put_att_int(ncid, NC_GLOBAL, name, NC_INT, 1, &value));
  }
  const St4TabGrid &g = tables.settings.grid;
  for (const IntField &field : kIntFields) {
    check(nc_put_att_int(ncid, NC_GLOBAL, field.name, NC_INT, 1,
                         &(g.*field.member)));
  }
  check(nc_put_att_float(ncid, NC_GLOBAL, "sigmax", NC_FLOAT, 1,
                         &tables.settings.sigmax));
  for (const FloatField &field : kFloatFields) {
    check(nc_put_att_float(ncid, NC_GLOBAL, field.name, NC_FLOAT, 1,
                           &(g.*field.member)));
  }
  check(nc_enddef(ncid));
  return status;
}

// --- temporary_name ---------------------------------------------------------
/**
 * @brief Temporary file name that is unique for the process.
 * @param target The file name.
 * @return target + ".tmp" + a random hexadecimal number (from the clock if
 * no random device is available).
 */
std::string temporary_name(const std::string &target) {
  std::uint64_t value = 0;
  try {
    std::random_device device;
    value = (static_cast<std::uint64_t>(device()) << 32U) ^ device();
  } catch (...) {
    value = static_cast<std::uint64_t>(
        std::chrono::steady_clock::now().time_since_epoch().count());
  }
  std::ostringstream name;
  name << target << ".tmp" << std::hex << value;
  return name.str();
}

#endif // ST4_HAVE_NETCDF

// --- stored_tables ----------------------------------------------------------
/**
 * @brief The stored tables (single grid).
 * @return The owner of the tables (empty before the first build).
 */
std::unique_ptr<St4Tables> &stored_tables() {
  static std::unique_ptr<St4Tables> tables;
  return tables;
}

} // namespace

// --- read_table_file --------------------------------------------------------
/**
 * @brief Checks and reads the expensive tables of a table file.
 * @details All variables are read before the table set is changed.
 * @param path File name.
 * @param[in,out] tables The table set.
 * @return kValid if read, otherwise the status (tables unchanged).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4TableFileResult read_table_file(const std::string_view path,
                                   St4Tables &tables) {
#ifdef ST4_HAVE_NETCDF
  const std::string name(path);
  std::error_code error;
  if (!std::filesystem::exists(name, error)) {
    return fail(St4TableFileStatus::kMissing, "file not found");
  }
  int id = -1;
  const int status = nc_open(name.c_str(), NC_NOWRITE, &id);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("open", status));
  }
  NcFile file(id);
  St4TableFileResult result = check_open_file(file.id(), tables.settings);
  if (result.status != St4TableFileStatus::kValid) {
    return result;
  }
  const std::vector<FileVariable> vars = file_variables(tables);
  std::vector<std::vector<float>> values(vars.size());
  for (std::size_t i = 0; i < vars.size(); ++i) {
    std::size_t size = 1;
    for (const std::size_t length : vars[i].lengths) {
      size *= length;
    }
    result = read_variable(file.id(), vars[i].name, size, values[i]);
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
  }
  // The table set is changed only after all variables are read
  for (std::size_t i = 0; i < vars.size(); ++i) {
    tables.*vars[i].values = std::move(values[i]);
  }
  return {};
#else
  (void)path;
  (void)tables;
  return fail(St4TableFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

// --- write_table_file -------------------------------------------------------
/**
 * @brief Writes the expensive tables to a table file.
 * @details The file is written to a temporary name that is unique for the
 * process and renamed to path when it is complete; the temporary file is
 * removed after an error.
 * @param path File name.
 * @param tables The table set.
 * @return kValid if written, kUnreadable for an error, kNoNetcdf.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-04
 */
St4TableFileResult write_table_file(const std::string_view path,
                                    const St4Tables &tables) {
#ifdef ST4_HAVE_NETCDF
  const std::string target(path);
  const std::string temporary = temporary_name(target);
  int id = -1;
  int status = nc_create(temporary.c_str(), NC_NETCDF4, &id);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("create", status));
  }
  NcFile file(id);
  const auto failed = [&file, &temporary](const std::string_view what,
                                          const int code) {
    (void)file.close();
    (void)std::remove(temporary.c_str());
    return fail(St4TableFileStatus::kUnreadable, nc_text(what, code));
  };
  const std::vector<FileVariable> vars = file_variables(tables);
  std::vector<int> varids;
  status = define_file(file.id(), tables, vars, varids);
  if (status != NC_NOERR) {
    return failed("define", status);
  }
  for (std::size_t i = 0; i < vars.size(); ++i) {
    status =
        nc_put_var_float(file.id(), varids[i], (tables.*vars[i].values).data());
    if (status != NC_NOERR) {
      return failed(vars[i].name, status);
    }
  }
  status = file.close();
  if (status != NC_NOERR) {
    (void)std::remove(temporary.c_str());
    return fail(St4TableFileStatus::kUnreadable, nc_text("close", status));
  }
  if (std::rename(temporary.c_str(), target.c_str()) != 0) {
    (void)std::remove(temporary.c_str());
    return fail(St4TableFileStatus::kUnreadable,
                "rename of the temporary file");
  }
  return {};
#else
  (void)path;
  (void)tables;
  return fail(St4TableFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

// --- build_tables -----------------------------------------------------------
/**
 * @brief Builds the tables (INSIN4 and the TABU routines).
 * @details The expensive tables are read from the table file if it is valid,
 * otherwise computed (TABU_STRESS, TABU_TAUHF, TABU_TAUHF2 and the DCKI and
 * QBI of INSIN4) and written to the file. The cheap tables of INSIN4 and the
 * increments are computed.
 * @param settings Settings of the tables.
 * @param bins Frequencies and directions.
 * @param path Name of the table file.
 * @param[out] report Results of the file operations.
 * @return The tables.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Converted from WW3 INSIN4 (w3src4md.F90) by F.
 * Ardhuin.
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
std::unique_ptr<St4Tables> build_tables(const St4TableSettings &settings,
                                        const St4InitBins &bins,
                                        const std::string_view path,
                                        St4TableReport &report) {
  auto tables = std::make_unique<St4Tables>();
  St4Tables &t = *tables;
  t.settings = settings;
  t.settings.shelter = settings.stress && settings.shelter;
  const St4TabGrid &g = t.settings.grid;
  const TableSizes sizes = table_sizes(g);
  const bool breaking = uses_breaking(t.settings);
  report = St4TableReport{};

  // Expensive tables from the table file, if used and valid
  if (t.settings.stress || breaking) {
    report.read = read_table_file(path, t);
  } else {
    report.read = fail(St4TableFileStatus::kNotNeeded, "");
  }
  const bool from_file = report.read.status == St4TableFileStatus::kValid;

  // 1. Stress tables (former TABU routines of INSIN4)
  if (t.settings.stress && !from_file) {
    St4TabIncrements inc{};
    t.taut.assign(sizes.taut, 0.0F);
    t.tauhft.assign(sizes.tauhft, 0.0F);
    compute_tabu_stress(g, t.taut, inc);
    compute_tabu_tauhf(t.settings.sigmax, g, t.tauhft, inc);
    if (t.settings.shelter) {
      t.tauhft2.assign(sizes.tauhft2, 0.0F);
      compute_tabu_tauhf2(t.settings.sigmax, g, true, t.tauhft, t.tauhft2, inc);
    }
  }
  t.inc = compute_tab_increments(g);

  // 2.-3. Tables of the dissipation; DCKI and QBI only if not read
  t.satindices.assign(sizes.sat, 0);
  t.satweights.assign(sizes.sat, 0.0F);
  t.iktab.assign(sizes.iktab, 0);
  t.cumulw.assign(sizes.cumulw, 0.0F);
  if (!(from_file && breaking)) {
    t.dcki.assign(sizes.dcki, 0.0F);
    t.qbi.assign(sizes.dcki, 0.0F);
  }
  const St4InitTables views{
      .satindices = t.satindices,
      .satweights = t.satweights,
      .iktab = t.iktab,
      .dcki = t.dcki,
      .qbi = t.qbi,
      .cumulw = t.cumulw,
  };
  t.dikcumul = compute_insin4(g, bins, views, !from_file);

  // New table file if the tables were computed
  const St4TableFileStatus read = report.read.status;
  if (!from_file && read != St4TableFileStatus::kNotNeeded &&
      read != St4TableFileStatus::kNoNetcdf) {
    report.write = write_table_file(path, t);
    report.written = true;
  }
  return tables;
}

// --- store_tables -----------------------------------------------------------
/**
 * @brief Stores the tables, replacing earlier tables (single grid).
 * @pre No computation uses the tables during the call.
 * @param tables The tables.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
void store_tables(std::unique_ptr<St4Tables> tables) noexcept {
  stored_tables() = std::move(tables);
}

// --- find_tables ------------------------------------------------------------
/**
 * @brief The stored tables.
 * @return The tables, or nullptr if not stored.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
const St4Tables *find_tables() noexcept { return stored_tables().get(); }

} // namespace ww4_st4

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

// --- st4_tables_init_cpp ----------------------------------------------------
/**
 * @brief Fortran interface to ww4_st4::build_tables and
 * ww4_st4::store_tables.
 * @details Bound in w3src4md.F90 as BIND(C, name="st4_tables_init_cpp"). The
 * trailing blanks of the Fortran file name are removed. The explanation is
 * "read: <reason>" and/or "write: <reason>", truncated to LREASON and blank
 * padded.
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
 * @param[out] WSTATUS Status of the writing, -1 if not written.
 * @param[out] REASON Explanation of the statuses, blank padded.
 * @param LREASON Length of REASON.
 * @return 0 on success, 1 if the tables could not be allocated.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
int st4_tables_init_cpp(const St4TabGrid *const GRID, const float SIGMAX,
                        const int STRESS, const int SHELTER,
                        const float *const SIG, const float *const TH,
                        const float *const DSIP, const float *const ECOS,
                        const char *const FNAME, const int LFNAME,
                        int *const RSTATUS, int *const WSTATUS,
                        char *const REASON, const int LREASON) noexcept {
  const std::span<char> reason_out(
      REASON, static_cast<std::size_t>(std::max(0, LREASON)));
  std::ranges::fill(reason_out, ' ');
  *RSTATUS = static_cast<int>(ww4_st4::St4TableFileStatus::kNotNeeded);
  *WSTATUS = -1;
  try {
    const St4TabGrid &grid = *GRID;
    const auto nk = static_cast<std::size_t>(grid.nk);
    const auto nth = static_cast<std::size_t>(grid.nth);
    const auto nspec = static_cast<std::size_t>(grid.nspec);
    const ww4_st4::St4TableSettings settings{
        .grid = grid,
        .sigmax = SIGMAX,
        .stress = STRESS != 0,
        .shelter = SHELTER != 0,
    };
    const ww4_st4::St4InitBins bins{
        .sig = std::span<const float>(SIG, nk),
        .th = std::span<const float>(TH, nth),
        .dsip = std::span<const float>(DSIP, nk),
        .ecos = std::span<const float>(ECOS, nspec),
    };
    std::string_view path(FNAME, static_cast<std::size_t>(std::max(0, LFNAME)));
    const std::size_t last = path.find_last_not_of(' ');
    path = last == std::string_view::npos ? std::string_view{}
                                          : path.substr(0, last + 1);
    ww4_st4::St4TableReport report;
    auto tables = ww4_st4::build_tables(settings, bins, path, report);
    ww4_st4::store_tables(std::move(tables));
    *RSTATUS = static_cast<int>(report.read.status);
    std::string reason;
    if (!report.read.reason.empty()) {
      reason = "read: " + report.read.reason;
    }
    if (report.written) {
      *WSTATUS = static_cast<int>(report.write.status);
      if (!report.write.reason.empty()) {
        reason +=
            (reason.empty() ? "" : "; ") + ("write: " + report.write.reason);
      }
    }
    std::ranges::copy(std::string_view(reason).substr(
                          0, std::min(reason.size(), reason_out.size())),
                      reason_out.begin());
    return 0;
  } catch (...) {
    return 1;
  }
}

} // extern "C"
