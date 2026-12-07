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
 * (WW4 has no multi-grid approach), and stores all tables in a separate
 * table file, as the grid files of the Xnl library (NL2, xnl4v5_io.cpp). The
 * computations of the tables (INSIN4 and the TABU routines) are in
 * ST4_ww3.cpp.
 *
 * Building the tables (build_tables, called by INSIN4 of w3src4md.F90 each
 * time W3IOGR reads or writes the model definition file):
 * - All tables (TAUT and TAUHFT for SINTAILPAR(1) > 0.5, TAUHFT2 also for
 *   TTAUWSHELTER > 0, and SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI, CUMULW,
 *   DIKCUMUL and the increments of the stress tables DELU, DELTAUW, DELUST,
 *   DELALP, DELTAIL) are read from the table file if it was made with the
 *   same dimensions, settings and spectral grid. Otherwise all tables are
 *   computed and the file is written.
 * - One set of tables is stored, for a single grid; W3SDS4, W3SIN4, W3SPR4
 *   and CALC_USTAR use these tables. The set is replaced each time the model
 *   definition file is read or written; this must not happen during a
 *   computation with the tables (W3IOGR is not called in parallel regions).
 *
 * File name: FNMPRE//'st4tab.nc' (set by W3IOGR), next to the model
 * definition file.
 *
 * File contents (NetCDF-4, format version 2):
 * - Global attributes: title, source, format_version, the flags stress and
 *   shelter (0 or 1), all dimensions and settings of the tables (the members
 *   of St4TabGrid with their names: nk, nth, nspec, nsat, ldiktab, ndtab,
 *   nkhs, nkd, nkhi, fac_kd2, ldcumulw, itaumax, jumax, iustar, ialpha,
 *   ilevtail as integers, dth, xfr, ssdsdth, ssdscos, ssdsc3, ssdsbrf1,
 *   ssdsbck, ssdsbint, ssdspbk, ssdsabk, ssdshck, fac_kd1, khsmax, khmax,
 *   umax, tauwmax, aalpha, bbeta, zzalp, zz0max, zzwnd, grav, kappa, rade as
 *   floats) and sigmax.
 * - The spectral grid: sig(nk), th(nth), dsip(nk) and ecos(nspec).
 * - The tables, with the NetCDF dimensions listed slowest first, so that the
 *   variables have the Fortran order of the former Fortran arrays:
 *   satindices(nth, nsat) and iktab(ndtab, ldiktab) (integers),
 *   satweights(nth, nsat), dcki(kd, khs), qbi(kd, khs), cumulw(nspec,
 *   ldcumulw), and with stress taut(taut_u10, taut_tauw) and tauhft(alpha,
 *   ustar), with shelter also tauhft2(level, alpha, ustar).
 * - The scalars dikcumul (integer) and the increments delu, deltauw,
 *   delust, delalp and deltail.
 * - The tables are compressed (deflate level 1 with shuffle, lossless); the
 *   tables that are not used by the settings (DCKI and QBI for SSDSBCK <= 0,
 *   CUMULW for SSDSC(3) >= 0) are zero and take little space.
 *
 * Validity check of an existing file: the format version, the flags, all
 * dimensions and settings and the spectral grid must be equal (the real
 * values bitwise), and all variables must have the sizes of the dimensions.
 * The constants of the computations in ST4_ww3.cpp are not stored; a change
 * of these needs a new format version. A missing file, a file that cannot be
 * read or has variables with other sizes (unreadable), and a valid file for
 * other dimensions or settings (mismatch) all lead to new tables and a new
 * file. Files are written to a temporary name that is unique for the process
 * and then renamed, so that an interrupted write does not leave a corrupt
 * file. The status and the reason are returned to the Fortran code (INSIN4),
 * which writes the messages; the library writes no output.
 *
 * Single grid (since 07-Dec-2026, WW4 will not include the multi-grid
 * approach of WW3): with several grids (ww3_multi, also input grids), each
 * read of a model definition file replaces the tables and rewrites the
 * table file for its settings. If tables with other settings are replaced
 * (more than one grid with ST4 and other settings), store_tables records
 * this, and the C interfaces of ST4_ww3.cpp return an error, so that the
 * Fortran code stops instead of using the tables of another grid. Programs
 * that read several model definition files but do not compute ST4 source
 * terms are not affected; grids with the same settings share the tables.
 * This does not cover all WW3 capabilities: the Fortran code had SATINDICES,
 * SATWEIGHTS, IKTAB, DCKI, QBI and CUMULW for each grid (TAUT, TAUHFT and
 * TAUHFT2 were shared, see below).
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
 * - The increments are computed from the settings (compute_tab_increments,
 *   the same expressions as the TABU routines); DELTAIL is also set without
 *   sheltering, where it is not used.
 * - Without NetCDF, all tables are computed each time W3IOGR reads the
 *   model definition file (as INSIN4 did for SINTAILPAR(1) > 0.5, except
 *   for TAUT, TAUHFT and TAUHFT2).
 *
 * Possible bug of the Fortran code (documented 04-Dec-2026): TAUT, TAUHFT,
 * TAUHFT2 and the increments were module variables shared by all grids. With
 * several grids (ww3_multi), the model definition file of each grid
 * overwrote them, so that the tables of the grid read last were used by all
 * grids, also with another highest frequency SIG(NK), AALPHA, BBETA, ZZALP,
 * TTAUWSHELTER or SINTAILPAR(1). With the single set of tables, such runs
 * now stop (see single grid above).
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
 * If the file is missing or invalid, each process computes the tables and
 * writes the file (the unique temporary names and the rename keep the file
 * valid, but the work is repeated). The table file is normally written by
 * ww3_grid, before the parallel run.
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

// --- to_size ----------------------------------------------------------------
/**
 * @brief A dimension as a size.
 * @param value The dimension.
 * @return The size (0 for a negative dimension).
 */
constexpr std::size_t to_size(const int value) noexcept {
  return value > 0 ? static_cast<std::size_t>(value) : 0U;
}

// --- IntField ---------------------------------------------------------------
/**
 * @brief Integer member of St4TabGrid with its attribute name.
 */
struct IntField {
  const char *name;        ///< Attribute name.
  int St4TabGrid::*member; ///< Member.
};

/// Integer dimensions of the tables (all integer members of St4TabGrid).
constexpr std::array kIntFields{
    IntField{.name = "nk", .member = &St4TabGrid::nk},
    IntField{.name = "nth", .member = &St4TabGrid::nth},
    IntField{.name = "nspec", .member = &St4TabGrid::nspec},
    IntField{.name = "nsat", .member = &St4TabGrid::nsat},
    IntField{.name = "ldiktab", .member = &St4TabGrid::ldiktab},
    IntField{.name = "ndtab", .member = &St4TabGrid::ndtab},
    IntField{.name = "nkhs", .member = &St4TabGrid::nkhs},
    IntField{.name = "nkd", .member = &St4TabGrid::nkd},
    IntField{.name = "nkhi", .member = &St4TabGrid::nkhi},
    IntField{.name = "fac_kd2", .member = &St4TabGrid::fac_kd2},
    IntField{.name = "ldcumulw", .member = &St4TabGrid::ldcumulw},
    IntField{.name = "itaumax", .member = &St4TabGrid::itaumax},
    IntField{.name = "jumax", .member = &St4TabGrid::jumax},
    IntField{.name = "iustar", .member = &St4TabGrid::iustar},
    IntField{.name = "ialpha", .member = &St4TabGrid::ialpha},
    IntField{.name = "ilevtail", .member = &St4TabGrid::ilevtail},
};

// --- FloatField -------------------------------------------------------------
/**
 * @brief Real member of St4TabGrid with its attribute name.
 */
struct FloatField {
  const char *name;          ///< Attribute name.
  float St4TabGrid::*member; ///< Member.
};

/// Real settings of the tables (all real members of St4TabGrid).
constexpr std::array kFloatFields{
    FloatField{.name = "dth", .member = &St4TabGrid::dth},
    FloatField{.name = "xfr", .member = &St4TabGrid::xfr},
    FloatField{.name = "ssdsdth", .member = &St4TabGrid::ssdsdth},
    FloatField{.name = "ssdscos", .member = &St4TabGrid::ssdscos},
    FloatField{.name = "ssdsc3", .member = &St4TabGrid::ssdsc3},
    FloatField{.name = "ssdsbrf1", .member = &St4TabGrid::ssdsbrf1},
    FloatField{.name = "ssdsbck", .member = &St4TabGrid::ssdsbck},
    FloatField{.name = "ssdsbint", .member = &St4TabGrid::ssdsbint},
    FloatField{.name = "ssdspbk", .member = &St4TabGrid::ssdspbk},
    FloatField{.name = "ssdsabk", .member = &St4TabGrid::ssdsabk},
    FloatField{.name = "ssdshck", .member = &St4TabGrid::ssdshck},
    FloatField{.name = "fac_kd1", .member = &St4TabGrid::fac_kd1},
    FloatField{.name = "khsmax", .member = &St4TabGrid::khsmax},
    FloatField{.name = "khmax", .member = &St4TabGrid::khmax},
    FloatField{.name = "umax", .member = &St4TabGrid::umax},
    FloatField{.name = "tauwmax", .member = &St4TabGrid::tauwmax},
    FloatField{.name = "aalpha", .member = &St4TabGrid::aalpha},
    FloatField{.name = "bbeta", .member = &St4TabGrid::bbeta},
    FloatField{.name = "zzalp", .member = &St4TabGrid::zzalp},
    FloatField{.name = "zz0max", .member = &St4TabGrid::zz0max},
    FloatField{.name = "zzwnd", .member = &St4TabGrid::zzwnd},
    FloatField{.name = "grav", .member = &St4TabGrid::grav},
    FloatField{.name = "kappa", .member = &St4TabGrid::kappa},
    FloatField{.name = "rade", .member = &St4TabGrid::rade},
};

static_assert(kIntFields.size() == 16 && kFloatFields.size() == 24,
              "all members of St4TabGrid are stored in the table file");

// --- same_bits --------------------------------------------------------------
/**
 * @brief Bitwise equality of real values.
 * @param a The first value.
 * @param b The second value.
 * @return True if the bits are equal.
 */
bool same_bits(const float a, const float b) noexcept {
  return std::bit_cast<std::uint32_t>(a) == std::bit_cast<std::uint32_t>(b);
}

// --- SpectralField ----------------------------------------------------------
/**
 * @brief Array of the spectral grid with its variable name.
 */
struct SpectralField {
  const char *name;                             ///< Variable name.
  std::vector<float> St4TableSettings::*member; ///< Member.
  int St4TabGrid::*length;                      ///< Dimension.
  const char *dimension;                        ///< Dimension name.
};

/// Arrays of the spectral grid stored in the table file.
constexpr std::array kSpectralFields{
    SpectralField{
        .name = "sig",
        .member = &St4TableSettings::sig,
        .length = &St4TabGrid::nk,
        .dimension = "nk",
    },
    SpectralField{
        .name = "th",
        .member = &St4TableSettings::th,
        .length = &St4TabGrid::nth,
        .dimension = "nth",
    },
    SpectralField{
        .name = "dsip",
        .member = &St4TableSettings::dsip,
        .length = &St4TabGrid::nk,
        .dimension = "nk",
    },
    SpectralField{
        .name = "ecos",
        .member = &St4TableSettings::ecos,
        .length = &St4TabGrid::nspec,
        .dimension = "nspec",
    },
};

// --- scalar_difference ------------------------------------------------------
/**
 * @brief First difference of the flags, dimensions and settings.
 * @param a The first settings.
 * @param b The second settings.
 * @return Name of the first setting that differs, empty if all are equal.
 */
std::string scalar_difference(const St4TableSettings &a,
                              const St4TableSettings &b) {
  if (a.stress != b.stress) {
    return "stress";
  }
  if ((a.stress && a.shelter) != (b.stress && b.shelter)) {
    return "shelter";
  }
  for (const IntField &field : kIntFields) {
    if (a.grid.*field.member != b.grid.*field.member) {
      return field.name;
    }
  }
  if (!same_bits(a.sigmax, b.sigmax)) {
    return "sigmax";
  }
  for (const FloatField &field : kFloatFields) {
    if (!same_bits(a.grid.*field.member, b.grid.*field.member)) {
      return field.name;
    }
  }
  return {};
}

// --- spectral_difference ----------------------------------------------------
/**
 * @brief First difference of the spectral grid.
 * @param a The first settings.
 * @param b The second settings.
 * @return Name of the first array that differs, empty if all are equal.
 */
std::string spectral_difference(const St4TableSettings &a,
                                const St4TableSettings &b) {
  for (const SpectralField &field : kSpectralFields) {
    if (!std::ranges::equal(a.*field.member, b.*field.member, same_bits)) {
      return field.name;
    }
  }
  return {};
}

// --- TableSizes -------------------------------------------------------------
/**
 * @brief Sizes of the tables.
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
  const std::size_t nuva = (to_size(g.iustar) + 1) * (to_size(g.ialpha) + 1);
  return TableSizes{
      .taut = (to_size(g.itaumax) + 1) * (to_size(g.jumax) + 1),
      .tauhft = nuva,
      .tauhft2 = nuva * (to_size(g.ilevtail) + 1),
      .sat = to_size(g.nsat) * to_size(g.nth),
      .iktab = to_size(g.ldiktab) * to_size(g.ndtab),
      .dcki = to_size(g.nkhs) * to_size(g.nkd),
      .cumulw = to_size(g.ldcumulw) * to_size(g.nspec),
  };
}

#ifdef ST4_HAVE_NETCDF

// --- Constants --------------------------------------------------------------
/// Version of the file format.
constexpr int kFormatVersion = 2;

/// Names of the increments, in the order of St4TabIncrements.
constexpr std::array<const char *, 5> kIncrementNames{
    "delu", "deltauw", "delust", "delalp", "deltail",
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

// --- increments -------------------------------------------------------------
/**
 * @brief The increments in the order of kIncrementNames.
 * @param inc The increments.
 * @return Pointers to the members.
 */
std::array<float *, 5> increments(St4TabIncrements &inc) noexcept {
  return {&inc.delu, &inc.deltauw, &inc.delust, &inc.delalp, &inc.deltail};
}

// --- TableVariable ----------------------------------------------------------
/**
 * @brief A table of the file with its dimensions (slowest first).
 */
struct TableVariable {
  const char *name;                        ///< Variable name.
  const char *long_name;                   ///< Description.
  std::vector<const char *> dims;          ///< Dimension names.
  std::vector<std::size_t> lengths;        ///< Dimension lengths.
  std::vector<float> St4Tables::*reals{};  ///< Real table, or null.
  std::vector<int> St4Tables::*integers{}; ///< Integer table, or null.
  /**
   * @brief Number of values.
   * @return The product of the dimension lengths.
   */
  [[nodiscard]] std::size_t total() const {
    std::size_t n = 1;
    for (const std::size_t length : lengths) {
      n *= length;
    }
    return n;
  }
};

// --- table_variables --------------------------------------------------------
/**
 * @brief The tables of the file for the settings.
 * @param settings The settings.
 * @return The variables, in the order of the file.
 */
std::vector<TableVariable> table_variables(const St4TableSettings &settings) {
  const St4TabGrid &g = settings.grid;
  std::vector<TableVariable> vars{
      TableVariable{
          .name = "satindices",
          .long_name = "Indices of the saturation (SATINDICES)",
          .dims = {"nth", "nsat"},
          .lengths = {to_size(g.nth), to_size(g.nsat)},
          .integers = &St4Tables::satindices,
      },
      TableVariable{
          .name = "satweights",
          .long_name = "Weights of the saturation (SATWEIGHTS)",
          .dims = {"nth", "nsat"},
          .lengths = {to_size(g.nth), to_size(g.nsat)},
          .reals = &St4Tables::satweights,
      },
      TableVariable{
          .name = "iktab",
          .long_name = "Upper indices of the windows (IKTAB)",
          .dims = {"ndtab", "ldiktab"},
          .lengths = {to_size(g.ndtab), to_size(g.ldiktab)},
          .integers = &St4Tables::iktab,
      },
      TableVariable{
          .name = "dcki",
          .long_name = "Tabulated dissipation (DCKI)",
          .dims = {"kd", "khs"},
          .lengths = {to_size(g.nkd), to_size(g.nkhs)},
          .reals = &St4Tables::dcki,
      },
      TableVariable{
          .name = "qbi",
          .long_name = "Tabulated breaking probability (QBI)",
          .dims = {"kd", "khs"},
          .lengths = {to_size(g.nkd), to_size(g.nkhs)},
          .reals = &St4Tables::qbi,
      },
      TableVariable{
          .name = "cumulw",
          .long_name = "Weights of the cumulative effect (CUMULW)",
          .dims = {"nspec", "ldcumulw"},
          .lengths = {to_size(g.nspec), to_size(g.ldcumulw)},
          .reals = &St4Tables::cumulw,
      },
  };
  if (settings.stress) {
    vars.push_back(TableVariable{
        .name = "taut",
        .long_name = "Friction velocity (TAUT)",
        .dims = {"taut_u10", "taut_tauw"},
        .lengths = {to_size(g.jumax) + 1, to_size(g.itaumax) + 1},
        .reals = &St4Tables::taut,
    });
    vars.push_back(TableVariable{
        .name = "tauhft",
        .long_name = "High-frequency wave-supported stress (TAUHFT)",
        .dims = {"alpha", "ustar"},
        .lengths = {to_size(g.ialpha) + 1, to_size(g.iustar) + 1},
        .reals = &St4Tables::tauhft,
    });
  }
  if (settings.stress && settings.shelter) {
    vars.push_back(TableVariable{
        .name = "tauhft2",
        .long_name = "High-frequency wave-supported stress with sheltering "
                     "(TAUHFT2)",
        .dims = {"level", "alpha", "ustar"},
        .lengths =
            {
                to_size(g.ilevtail) + 1,
                to_size(g.ialpha) + 1,
                to_size(g.iustar) + 1,
            },
        .reals = &St4Tables::tauhft2,
    });
  }
  return vars;
}

// --- variable_size ----------------------------------------------------------
/**
 * @brief Number of values of a variable, from its dimensions.
 * @param ncid The file id.
 * @param name Variable name.
 * @param[out] varid The variable id.
 * @param[out] total The number of values.
 * @return The NetCDF status.
 */
int variable_size(const int ncid, const char *const name, int &varid,
                  std::size_t &total) {
  int ndims = 0;
  int status = nc_inq_varid(ncid, name, &varid);
  if (status == NC_NOERR) {
    status = nc_inq_varndims(ncid, varid, &ndims);
  }
  if (status != NC_NOERR) {
    return status;
  }
  std::vector<int> dimids(to_size(ndims));
  if (ndims > 0) {
    status = nc_inq_vardimid(ncid, varid, dimids.data());
  }
  total = 1;
  for (const int dimid : dimids) {
    std::size_t length = 0;
    if (status == NC_NOERR) {
      status = nc_inq_dimlen(ncid, dimid, &length);
    }
    total *= length;
  }
  return status;
}

// --- read_reals -------------------------------------------------------------
/**
 * @brief Reads a real variable with a given number of values.
 * @param ncid The file id.
 * @param name Variable name.
 * @param expected Expected number of values.
 * @param[out] values The values.
 * @return kValid or kUnreadable.
 */
St4TableFileResult read_reals(const int ncid, const char *const name,
                              const std::size_t expected,
                              std::vector<float> &values) {
  int varid = 0;
  std::size_t total = 0;
  int status = variable_size(ncid, name, varid, total);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  if (total != expected) {
    return fail(St4TableFileStatus::kUnreadable,
                std::string(name) + ": inconsistent size");
  }
  values.assign(expected, 0.0F);
  status = nc_get_var_float(ncid, varid, values.data());
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  return {};
}

// --- read_integers ----------------------------------------------------------
/**
 * @brief Reads an integer variable with a given number of values.
 * @param ncid The file id.
 * @param name Variable name.
 * @param expected Expected number of values.
 * @param[out] values The values.
 * @return kValid or kUnreadable.
 */
St4TableFileResult read_integers(const int ncid, const char *const name,
                                 const std::size_t expected,
                                 std::vector<int> &values) {
  int varid = 0;
  std::size_t total = 0;
  int status = variable_size(ncid, name, varid, total);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  if (total != expected) {
    return fail(St4TableFileStatus::kUnreadable,
                std::string(name) + ": inconsistent size");
  }
  values.assign(expected, 0);
  status = nc_get_var_int(ncid, varid, values.data());
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
  }
  return {};
}

// --- read_settings ----------------------------------------------------------
/**
 * @brief Reads the format version, the flags, the dimensions and the
 * settings of an open table file.
 * @param ncid The file id.
 * @param[out] stored The stored settings (without the spectral grid).
 * @return kValid, kMismatch (format version) or kUnreadable.
 */
St4TableFileResult read_settings(const int ncid, St4TableSettings &stored) {
  int value = 0;
  int status = nc_get_att_int(ncid, NC_GLOBAL, "format_version", &value);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable,
                nc_text("format_version", status));
  }
  if (value != kFormatVersion) {
    return fail(St4TableFileStatus::kMismatch,
                "format_version " + std::to_string(value));
  }
  for (const auto &[name, flag] : {
           std::pair{"stress", &stored.stress},
           std::pair{"shelter", &stored.shelter},
       }) {
    status = nc_get_att_int(ncid, NC_GLOBAL, name, &value);
    if (status != NC_NOERR) {
      return fail(St4TableFileStatus::kUnreadable, nc_text(name, status));
    }
    *flag = value != 0;
  }
  for (const IntField &field : kIntFields) {
    status = nc_get_att_int(ncid, NC_GLOBAL, field.name,
                            &(stored.grid.*field.member));
    if (status != NC_NOERR) {
      return fail(St4TableFileStatus::kUnreadable, nc_text(field.name, status));
    }
  }
  status = nc_get_att_float(ncid, NC_GLOBAL, "sigmax", &stored.sigmax);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("sigmax", status));
  }
  for (const FloatField &field : kFloatFields) {
    status = nc_get_att_float(ncid, NC_GLOBAL, field.name,
                              &(stored.grid.*field.member));
    if (status != NC_NOERR) {
      return fail(St4TableFileStatus::kUnreadable, nc_text(field.name, status));
    }
  }
  return {};
}

// --- check_open_file --------------------------------------------------------
/**
 * @brief Checks the settings and the spectral grid of an open table file.
 * @param ncid The file id.
 * @param settings The current settings.
 * @return kValid, kMismatch or kUnreadable.
 */
St4TableFileResult check_open_file(const int ncid,
                                   const St4TableSettings &settings) {
  St4TableSettings stored{};
  St4TableFileResult result = read_settings(ncid, stored);
  if (result.status != St4TableFileStatus::kValid) {
    return result;
  }
  std::string differs = scalar_difference(stored, settings);
  if (!differs.empty()) {
    return fail(St4TableFileStatus::kMismatch, differs + " differs");
  }
  // The dimensions are equal: the arrays have the current sizes
  for (const SpectralField &field : kSpectralFields) {
    result = read_reals(ncid, field.name, (settings.*field.member).size(),
                        stored.*field.member);
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
  }
  differs = spectral_difference(stored, settings);
  if (!differs.empty()) {
    return fail(St4TableFileStatus::kMismatch, differs + " differs");
  }
  return {};
}

// --- define_file ------------------------------------------------------------
/**
 * @brief Defines the dimensions, variables and attributes of a table file.
 * @param ncid The file id.
 * @param tables The tables.
 * @param vars The table variables.
 * @param[out] varids Ids of the spectral arrays, the table variables,
 * dikcumul and the increments (in this order).
 * @return The NetCDF status of the first failure, or NC_NOERR.
 */
int define_file(const int ncid, const St4Tables &tables,
                const std::vector<TableVariable> &vars,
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
  const auto text = [&](const int varid, const char *const name,
                        const std::string_view value) {
    check(nc_put_att_text(ncid, varid, name, value.size(), value.data()));
  };
  const St4TableSettings &s = tables.settings;
  varids.clear();
  for (const SpectralField &field : kSpectralFields) {
    const int dimid = dimension(field.dimension, to_size(s.grid.*field.length));
    int varid = 0;
    check(nc_def_var(ncid, field.name, NC_FLOAT, 1, &dimid, &varid));
    varids.push_back(varid);
  }
  text(varids[0], "long_name", "Radian frequencies (SIG)");
  text(varids[0], "units", "rad s-1");
  text(varids[1], "long_name", "Directions (TH)");
  text(varids[1], "units", "rad");
  text(varids[2], "long_name", "Frequency bandwidths (DSIP)");
  text(varids[2], "units", "rad s-1");
  text(varids[3], "long_name", "Cosine of the direction of each bin (ECOS)");
  for (const TableVariable &var : vars) {
    std::vector<int> dimids;
    dimids.reserve(var.dims.size());
    for (std::size_t i = 0; i < var.dims.size(); ++i) {
      dimids.push_back(dimension(var.dims[i], var.lengths[i]));
    }
    int varid = 0;
    check(nc_def_var(ncid, var.name, var.reals != nullptr ? NC_FLOAT : NC_INT,
                     static_cast<int>(dimids.size()), dimids.data(), &varid));
    check(nc_def_var_deflate(ncid, varid, 1, 1, 1));
    text(varid, "long_name", var.long_name);
    varids.push_back(varid);
  }
  int varid = 0;
  check(nc_def_var(ncid, "dikcumul", NC_INT, 0, nullptr, &varid));
  text(varid, "long_name",
       "Difference in frequency bands of the cumulative effect (DIKCUMUL)");
  varids.push_back(varid);
  for (const char *const name : kIncrementNames) {
    check(nc_def_var(ncid, name, NC_FLOAT, 0, nullptr, &varid));
    text(varid, "long_name", "Increment of the stress tables");
    varids.push_back(varid);
  }

  text(NC_GLOBAL, "title",
       "Lookup tables of the ST4 source terms (WAVEWATCH IV)");
  text(NC_GLOBAL, "source",
       "ST4_tables_ww3.cpp (WAVEWATCH IV), tables of INSIN4 and the TABU "
       "routines of w3src4md.F90 by F. Ardhuin");
  check(nc_put_att_int(ncid, NC_GLOBAL, "format_version", NC_INT, 1,
                       &kFormatVersion));
  const int stress = s.stress ? 1 : 0;
  const int shelter = (s.stress && s.shelter) ? 1 : 0;
  check(nc_put_att_int(ncid, NC_GLOBAL, "stress", NC_INT, 1, &stress));
  check(nc_put_att_int(ncid, NC_GLOBAL, "shelter", NC_INT, 1, &shelter));
  for (const IntField &field : kIntFields) {
    check(nc_put_att_int(ncid, NC_GLOBAL, field.name, NC_INT, 1,
                         &(s.grid.*field.member)));
  }
  check(nc_put_att_float(ncid, NC_GLOBAL, "sigmax", NC_FLOAT, 1, &s.sigmax));
  for (const FloatField &field : kFloatFields) {
    check(nc_put_att_float(ncid, NC_GLOBAL, field.name, NC_FLOAT, 1,
                           &(s.grid.*field.member)));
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

// --- conflict ---------------------------------------------------------------
/**
 * @brief Flag of tables replaced by tables with other settings.
 * @return The flag.
 */
bool &conflict() {
  static bool flag = false;
  return flag;
}

} // namespace

// --- settings_difference ----------------------------------------------------
/**
 * @brief First difference between two sets of settings.
 * @param a The first settings.
 * @param b The second settings.
 * @return Name of the first setting that differs, empty if all are equal.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
std::string settings_difference(const St4TableSettings &a,
                                const St4TableSettings &b) {
  std::string differs = scalar_difference(a, b);
  if (differs.empty()) {
    differs = spectral_difference(a, b);
  }
  return differs;
}

// --- read_table_file --------------------------------------------------------
/**
 * @brief Checks and reads all tables of a table file.
 * @details All variables are read before the tables are changed.
 * @param path File name.
 * @param[in,out] tables The tables.
 * @return kValid if read, otherwise the status (tables unchanged).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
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
  int status = nc_open(name.c_str(), NC_NOWRITE, &id);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("open", status));
  }
  NcFile file(id);
  const int ncid = file.id();
  St4TableFileResult result = check_open_file(ncid, tables.settings);
  if (result.status != St4TableFileStatus::kValid) {
    return result;
  }
  St4Tables read{};
  for (const TableVariable &var : table_variables(tables.settings)) {
    result =
        var.reals != nullptr
            ? read_reals(ncid, var.name, var.total(), read.*var.reals)
            : read_integers(ncid, var.name, var.total(), read.*var.integers);
    if (result.status != St4TableFileStatus::kValid) {
      return result;
    }
  }
  int varid = 0;
  status = nc_inq_varid(ncid, "dikcumul", &varid);
  if (status == NC_NOERR) {
    status = nc_get_var_int(ncid, varid, &read.dikcumul);
  }
  const std::array<float *, 5> inc = increments(read.inc);
  for (std::size_t i = 0; i < inc.size() && status == NC_NOERR; ++i) {
    status = nc_inq_varid(ncid, std::span(kIncrementNames)[i], &varid);
    if (status == NC_NOERR) {
      status = nc_get_var_float(ncid, varid, std::span(inc)[i]);
    }
  }
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("scalars", status));
  }
  // The tables are changed only after all variables are read
  read.settings = std::move(tables.settings);
  tables = std::move(read);
  return {};
#else
  (void)path;
  (void)tables;
  return fail(St4TableFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

// --- write_table_file -------------------------------------------------------
/**
 * @brief Writes all tables, with their settings, to a table file.
 * @details The file is written to a temporary name that is unique for the
 * process and renamed to path when it is complete; the temporary file is
 * removed after an error.
 * @param path File name.
 * @param tables The tables.
 * @return kValid if written, kUnreadable for an error, kNoNetcdf.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
St4TableFileResult write_table_file(const std::string_view path,
                                    const St4Tables &tables) {
#ifdef ST4_HAVE_NETCDF
  const std::vector<TableVariable> vars = table_variables(tables.settings);
  for (const SpectralField &field : kSpectralFields) {
    if ((tables.settings.*field.member).size() !=
        to_size(tables.settings.grid.*field.length)) {
      return fail(St4TableFileStatus::kUnreadable,
                  std::string(field.name) + ": inconsistent size");
    }
  }
  for (const TableVariable &var : vars) {
    const std::size_t n = var.reals != nullptr ? (tables.*var.reals).size()
                                               : (tables.*var.integers).size();
    if (n != var.total()) {
      return fail(St4TableFileStatus::kUnreadable,
                  std::string(var.name) + ": inconsistent size");
    }
  }
  const std::string target(path);
  const std::string temporary = temporary_name(target);
  int id = -1;
  int status = nc_create(temporary.c_str(), NC_NETCDF4, &id);
  if (status != NC_NOERR) {
    return fail(St4TableFileStatus::kUnreadable, nc_text("create", status));
  }
  NcFile file(id);
  const int ncid = file.id();
  const auto failed = [&file, &temporary](const std::string_view what,
                                          const int code) {
    (void)file.close();
    (void)std::remove(temporary.c_str());
    return fail(St4TableFileStatus::kUnreadable, nc_text(what, code));
  };
  std::vector<int> varids;
  status = define_file(ncid, tables, vars, varids);
  if (status != NC_NOERR) {
    return failed("define", status);
  }
  std::size_t next = 0;
  for (const SpectralField &field : kSpectralFields) {
    status = nc_put_var_float(ncid, varids[next++],
                              (tables.settings.*field.member).data());
    if (status != NC_NOERR) {
      return failed(field.name, status);
    }
  }
  for (const TableVariable &var : vars) {
    status =
        var.reals != nullptr
            ? nc_put_var_float(ncid, varids[next++], (tables.*var.reals).data())
            : nc_put_var_int(ncid, varids[next++],
                             (tables.*var.integers).data());
    if (status != NC_NOERR) {
      return failed(var.name, status);
    }
  }
  status = nc_put_var_int(ncid, varids[next++], &tables.dikcumul);
  St4TabIncrements inc = tables.inc;
  for (float *const value : increments(inc)) {
    if (status == NC_NOERR) {
      status = nc_put_var_float(ncid, varids[next++], value);
    }
  }
  if (status != NC_NOERR) {
    return failed("scalars", status);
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
 * @details All tables are read from the table file if it is valid for the
 * settings; otherwise all tables are computed (TABU_STRESS, TABU_TAUHF,
 * TABU_TAUHF2, INSIN4 and the increments) and written to the file.
 * @param settings Settings of the tables, with the spectral grid.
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
                                        const std::string_view path,
                                        St4TableReport &report) {
  auto tables = std::make_unique<St4Tables>();
  St4Tables &t = *tables;
  t.settings = settings;
  t.settings.shelter = settings.stress && settings.shelter;
  report = St4TableReport{};

  // All tables from the table file, if valid
  report.read = read_table_file(path, t);
  if (report.read.status == St4TableFileStatus::kValid) {
    return tables;
  }

  // 1. Stress tables (former TABU routines of INSIN4)
  const St4TableSettings &s = t.settings;
  const St4TabGrid &g = s.grid;
  const TableSizes sizes = table_sizes(g);
  if (s.stress) {
    St4TabIncrements inc{};
    t.taut.assign(sizes.taut, 0.0F);
    t.tauhft.assign(sizes.tauhft, 0.0F);
    compute_tabu_stress(g, t.taut, inc);
    compute_tabu_tauhf(s.sigmax, g, t.tauhft, inc);
    if (s.shelter) {
      t.tauhft2.assign(sizes.tauhft2, 0.0F);
      compute_tabu_tauhf2(s.sigmax, g, true, t.tauhft, t.tauhft2, inc);
    }
  }
  t.inc = compute_tab_increments(g);

  // 2.-3. Tables of the dissipation
  t.satindices.assign(sizes.sat, 0);
  t.satweights.assign(sizes.sat, 0.0F);
  t.iktab.assign(sizes.iktab, 0);
  t.dcki.assign(sizes.dcki, 0.0F);
  t.qbi.assign(sizes.dcki, 0.0F);
  t.cumulw.assign(sizes.cumulw, 0.0F);
  const St4InitBins bins{
      .sig = s.sig,
      .th = s.th,
      .dsip = s.dsip,
      .ecos = s.ecos,
  };
  const St4InitTables views{
      .satindices = t.satindices,
      .satweights = t.satweights,
      .iktab = t.iktab,
      .dcki = t.dcki,
      .qbi = t.qbi,
      .cumulw = t.cumulw,
  };
  t.dikcumul = compute_insin4(g, bins, views);

  // New table file
  if (report.read.status != St4TableFileStatus::kNoNetcdf) {
    report.write = write_table_file(path, t);
    report.written = true;
  }
  return tables;
}

// --- store_tables -----------------------------------------------------------
/**
 * @brief Stores the tables, replacing earlier tables (single grid).
 * @details Replacing tables with other settings sets the conflict flag
 * (more than one grid with ST4, see the file description).
 * @pre No computation uses the tables during the call.
 * @param tables The tables.
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-04
 * @date Last update: 2026-12-07
 */
void store_tables(std::unique_ptr<St4Tables> tables) {
  std::unique_ptr<St4Tables> &stored = stored_tables();
  if (stored != nullptr && tables != nullptr &&
      !settings_difference(stored->settings, tables->settings).empty()) {
    conflict() = true;
  }
  stored = std::move(tables);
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

// --- tables_conflict --------------------------------------------------------
/**
 * @brief True if tables with different settings were stored.
 * @return The flag (stays set).
 * @author Main Author(s): Aldgisl (AI Persona), Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-07
 * @date Last update: 2026-12-07
 */
bool tables_conflict() noexcept { return conflict(); }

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
  const std::span<char> reason_out(REASON, ww4_st4::to_size(LREASON));
  std::ranges::fill(reason_out, ' ');
  *RSTATUS = static_cast<int>(ww4_st4::St4TableFileStatus::kUnreadable);
  *WSTATUS = -1;
  try {
    const St4TabGrid &grid = *GRID;
    const std::span<const float> sig(SIG, ww4_st4::to_size(grid.nk));
    const std::span<const float> th(TH, ww4_st4::to_size(grid.nth));
    const std::span<const float> dsip(DSIP, ww4_st4::to_size(grid.nk));
    const std::span<const float> ecos(ECOS, ww4_st4::to_size(grid.nspec));
    const ww4_st4::St4TableSettings settings{
        .grid = grid,
        .sigmax = SIGMAX,
        .stress = STRESS != 0,
        .shelter = SHELTER != 0,
        .sig = std::vector<float>(sig.begin(), sig.end()),
        .th = std::vector<float>(th.begin(), th.end()),
        .dsip = std::vector<float>(dsip.begin(), dsip.end()),
        .ecos = std::vector<float>(ecos.begin(), ecos.end()),
    };
    std::string_view path(FNAME, ww4_st4::to_size(LFNAME));
    const std::size_t last = path.find_last_not_of(' ');
    path = last == std::string_view::npos ? std::string_view{}
                                          : path.substr(0, last + 1);
    ww4_st4::St4TableReport report;
    auto tables = ww4_st4::build_tables(settings, path, report);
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
