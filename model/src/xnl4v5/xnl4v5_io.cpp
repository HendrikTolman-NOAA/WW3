/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_io.cpp
 * @brief Implementation of the grid files (NetCDF-4) of the Xnl library for
 * the WRT (exact) nonlinear four-wave interactions.
 * @details Implementation of the grid files quadNNNNN_bqf.nc (declarations in
 * xnl4v5_io.h). The file format and the validity check are described below; the
 * functions are called by the class Xnl (xnl4v5_control.cpp, former Q_CTRGRID
 * and Q_MAKEGRID). The NetCDF C API is used through a small RAII wrapper of the
 * file id. All NetCDF calls are checked; any failure after a successful open
 * makes the file unreadable (check, read) or gives a write error.
 *
 * File contents (format version 1):
 * - Global attributes: title, source, format_version, xnl_version, and all
 *   settings that determine the grid: nkq, naq, nlocus0, klocus, mkq, maq,
 *   iq_grid, iq_geom, iq_disp, iq_cple, iq_locus, iq_lump, iq_gauleg, iq_mod,
 *   iq_compact, iq_sym (integers), q_grav and qk_tail (floats).
 * - Variables of the spectral grid: sigma(nk) (radian frequencies), direction
 *   (na) (degrees) and depth (scalar, m).
 * - The interaction grid as a contiguous ragged array: num_points(ma, mk) is
 *   QUAD_NLOC (-1 for combinations that are not computed), and the points of
 *   all loci with num_points > 0 are stored one after the other along the
 *   dimension point, in the Fortran order of the entries (mk fastest): grid
 *   indices k2_index, a2_index, k4_index, a4_index, weights k2_weight1 ...
 *   k4_weight4, and factor (Z, QUAD_ZZ). The slots of the QUAD arrays beyond
 *   num_points, which are never used, are not stored; they are zero after
 *   reading.
 *
 * Validity check of an existing file (replaces the header check of
 * Q_CTRGRID, see the possible bugs documented there):
 * - all integer attributes and the format version must be equal, and q_grav
 *   and qk_tail must be bitwise equal;
 * - the radian frequencies must agree within a relative tolerance of 1e-5,
 *   and the directions within 0.01 degrees (as before);
 * - for finite depth (iq_disp > 1), the depth must agree within 0.09 m (as
 *   before).
 * A file that cannot be opened is missing, a file that cannot be read or has
 * an inconsistent structure is unreadable, and a valid file with other
 * settings is a mismatch. In all these cases, the grid is computed and the
 * file is written again. Files are written to a temporary name and renamed,
 * so that an interrupted write does not leave a corrupt file.
 *
 * Changes from the Fortran code: the file format, and fixes of the possible
 * bugs of the BQF check documented in Q_CTRGRID:
 * - the header did not contain iq_lump, iq_gauleg, iq_mod, iq_compact,
 *   iq_sym, qk_tail and q_grav, so that a file made with other values was
 *   reused (fixed: all settings are checked);
 * - the QUAD arrays were read without a check of IOSTAT (fixed: all NetCDF
 *   calls and the sizes of the variables are checked);
 * - the radian frequencies were compared with an absolute tolerance of 0.01
 *   rad/s (fixed: relative tolerance of 1e-5);
 * - an unreadable file crashed the program after the READBQF warning (fixed:
 *   the file is replaced by a newly computed grid);
 * - IQ_GEOM was written where IZ_CPLE was read (fixed: iq_cple is stored).
 * These fixes change when an existing file is reused, but not the computed
 * grid or the transfer for a valid file.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Replaces the BQF file I/O of Q_CTRGRID and
 * Q_MAKEGRID of mod_xnl4v5.f90 (Xnl library by G. Ph. van Vledder), as
 * included in WAVEWATCH III (WW3) for the NL2 source term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5_io.h"
#include "xnl4v5_quad.h"

// Library
#ifdef XNL4V5_HAVE_NETCDF
#include <netcdf.h>
#endif

// System
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace xnl4v5 {

namespace {

// --- fail -------------------------------------------------------------------
/**
 * @brief Result with a status other than kValid.
 * @param status The status.
 * @param reason The explanation.
 * @return The result.
 */
GridFileResult fail(const GridFileStatus status, std::string reason) {
  return GridFileResult{.status = status, .reason = std::move(reason)};
}

#ifdef XNL4V5_HAVE_NETCDF

// --- Constants --------------------------------------------------------------
/// Version of the file format.
constexpr int kFormatVersion = 1;

/// Relative tolerance of the radian frequencies.
constexpr float kSigmaTolerance = 1.0e-5F;

/// Tolerance of the directions in degrees (as Q_CTRGRID).
constexpr float kDirectionTolerance = 0.01F;

/// Tolerance of the depth in m for finite depth (as Q_CTRGRID).
constexpr float kDepthTolerance = 0.09F;

/// Names of the integer point variables.
constexpr std::array<const char *, 4> kIntPointNames{
    "k2_index",
    "a2_index",
    "k4_index",
    "a4_index",
};

/// Names of the real point variables.
constexpr std::array<const char *, 9> kRealPointNames{
    "k2_weight1", "k2_weight2", "k2_weight3", "k2_weight4", "k4_weight1",
    "k4_weight2", "k4_weight3", "k4_weight4", "factor",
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

// --- HeaderField ------------------------------------------------------------
/**
 * @brief Integer setting of the header with its attribute name.
 */
struct HeaderField {
  const char *name;           ///< Attribute name.
  int XnlGridHeader::*member; ///< Setting.
};

/// Integer settings of the header, stored as attributes.
constexpr std::array kHeaderFields{
    HeaderField{.name = "nkq", .member = &XnlGridHeader::nkq},
    HeaderField{.name = "naq", .member = &XnlGridHeader::naq},
    HeaderField{.name = "nlocus0", .member = &XnlGridHeader::nlocus0},
    HeaderField{.name = "klocus", .member = &XnlGridHeader::klocus},
    HeaderField{.name = "mkq", .member = &XnlGridHeader::mkq},
    HeaderField{.name = "maq", .member = &XnlGridHeader::maq},
    HeaderField{.name = "iq_grid", .member = &XnlGridHeader::iq_grid},
    HeaderField{.name = "iq_geom", .member = &XnlGridHeader::iq_geom},
    HeaderField{.name = "iq_disp", .member = &XnlGridHeader::iq_disp},
    HeaderField{.name = "iq_cple", .member = &XnlGridHeader::iq_cple},
    HeaderField{.name = "iq_locus", .member = &XnlGridHeader::iq_locus},
    HeaderField{.name = "iq_lump", .member = &XnlGridHeader::iq_lump},
    HeaderField{.name = "iq_gauleg", .member = &XnlGridHeader::iq_gauleg},
    HeaderField{.name = "iq_mod", .member = &XnlGridHeader::iq_mod},
    HeaderField{.name = "iq_compact", .member = &XnlGridHeader::iq_compact},
    HeaderField{.name = "iq_sym", .member = &XnlGridHeader::iq_sym},
};

// --- check_open_file --------------------------------------------------------
/**
 * @brief Checks the attributes and the spectral grid of an open file.
 * @param ncid The file id.
 * @param header The current settings.
 * @param spectrum The current spectral grid.
 * @return kValid, kMismatch or kUnreadable.
 */
GridFileResult check_open_file(const int ncid, const XnlGridHeader &header,
                               const GridSpectrum &spectrum) {
  int value = 0;
  int status = nc_get_att_int(ncid, NC_GLOBAL, "format_version", &value);
  if (status != NC_NOERR) {
    return fail(GridFileStatus::kUnreadable, nc_text("format_version", status));
  }
  if (value != kFormatVersion) {
    return fail(GridFileStatus::kMismatch,
                "format_version " + std::to_string(value));
  }
  for (const HeaderField &field : kHeaderFields) {
    status = nc_get_att_int(ncid, NC_GLOBAL, field.name, &value);
    if (status != NC_NOERR) {
      return fail(GridFileStatus::kUnreadable, nc_text(field.name, status));
    }
    if (value != header.*field.member) {
      return fail(GridFileStatus::kMismatch,
                  std::string(field.name) + ": file " + std::to_string(value) +
                      ", expected " + std::to_string(header.*field.member));
    }
  }
  for (const auto &[name, expected] : {
           std::pair{"q_grav", header.q_grav},
           std::pair{"qk_tail", header.qk_tail},
       }) {
    float stored = 0.0F;
    status = nc_get_att_float(ncid, NC_GLOBAL, name, &stored);
    if (status != NC_NOERR) {
      return fail(GridFileStatus::kUnreadable, nc_text(name, status));
    }
    // Exact comparison: the same settings give the same value
    if (std::bit_cast<std::uint32_t>(stored) !=
        std::bit_cast<std::uint32_t>(expected)) {
      return fail(GridFileStatus::kMismatch, std::string(name) + " differs");
    }
  }

  std::vector<float> sigma(spectrum.sigma.size());
  std::vector<float> direction(spectrum.direction_deg.size());
  float depth = 0.0F;
  int varid = 0;
  for (const auto &[name, target] : {
           std::pair{"sigma", sigma.data()},
           std::pair{"direction", direction.data()},
           std::pair{"depth", &depth},
       }) {
    status = nc_inq_varid(ncid, name, &varid);
    if (status == NC_NOERR) {
      status = nc_get_var_float(ncid, varid, target);
    }
    if (status != NC_NOERR) {
      return fail(GridFileStatus::kUnreadable, nc_text(name, status));
    }
  }
  for (std::size_t i = 0; i < sigma.size(); ++i) {
    if (std::abs(sigma[i] - spectrum.sigma[i]) >
        kSigmaTolerance * std::abs(spectrum.sigma[i])) {
      return fail(GridFileStatus::kMismatch, "radian frequencies differ");
    }
  }
  for (std::size_t i = 0; i < direction.size(); ++i) {
    if (std::abs(direction[i] - spectrum.direction_deg[i]) >
        kDirectionTolerance) {
      return fail(GridFileStatus::kMismatch, "directions differ");
    }
  }
  if (header.iq_disp > 1 && std::abs(depth - header.depth) > kDepthTolerance) {
    return fail(GridFileStatus::kMismatch, "depth differs");
  }
  return {};
}

// --- open_and_check ---------------------------------------------------------
/**
 * @brief Opens and checks a grid file.
 * @param path File name.
 * @param header The current settings.
 * @param spectrum The current spectral grid.
 * @param[out] ncid The file id (valid if the result is kValid).
 * @return The status.
 */
GridFileResult open_and_check(const std::string &path,
                              const XnlGridHeader &header,
                              const GridSpectrum &spectrum, int &ncid) {
  std::error_code error;
  if (!std::filesystem::exists(path, error)) {
    return fail(GridFileStatus::kMissing, "file not found");
  }
  const int status = nc_open(path.c_str(), NC_NOWRITE, &ncid);
  if (status != NC_NOERR) {
    return fail(GridFileStatus::kUnreadable, nc_text("open", status));
  }
  GridFileResult result = check_open_file(ncid, header, spectrum);
  if (result.status != GridFileStatus::kValid) {
    (void)nc_close(ncid);
  }
  return result;
}

// --- count_points -----------------------------------------------------------
/**
 * @brief Number of stored points of the loci.
 * @param num_points QUAD_NLOC.
 * @return The sum of the positive entries.
 */
std::size_t count_points(const std::span<const int> num_points) noexcept {
  std::size_t total = 0;
  for (const int n : num_points) {
    if (n > 0) {
      total += static_cast<std::size_t>(n);
    }
  }
  return total;
}

// --- define_file ------------------------------------------------------------
/**
 * @brief Defines the dimensions, variables and attributes of a grid file.
 * @param ncid The file id.
 * @param header The settings.
 * @param version Version of the Xnl library.
 * @param[out] varids Ids of sigma, direction, depth, num_points and the
 * point variables (4 integer, then 9 real).
 * @return The NetCDF status of the first failure, or NC_NOERR.
 */
int define_file(const int ncid, const XnlGridHeader &header,
                const std::string_view version, std::vector<int> &varids) {
  int status = NC_NOERR;
  const auto check = [&status](const int result) {
    if (status == NC_NOERR) {
      status = result;
    }
  };
  int dim_nk = 0;
  int dim_na = 0;
  int dim_mk = 0;
  int dim_ma = 0;
  int dim_point = 0;
  check(nc_def_dim(ncid, "nk", static_cast<std::size_t>(header.nkq), &dim_nk));
  check(nc_def_dim(ncid, "na", static_cast<std::size_t>(header.naq), &dim_na));
  check(nc_def_dim(ncid, "mk", static_cast<std::size_t>(header.mkq), &dim_mk));
  check(nc_def_dim(ncid, "ma", static_cast<std::size_t>(header.maq), &dim_ma));
  check(nc_def_dim(ncid, "point", NC_UNLIMITED, &dim_point));

  varids.clear();
  const auto define = [&](const char *const name, const nc_type type,
                          const std::span<const int> var_dims) {
    int varid = 0;
    check(nc_def_var(ncid, name, type, static_cast<int>(var_dims.size()),
                     var_dims.data(), &varid));
    varids.push_back(varid);
    return varid;
  };
  const std::array<int, 1> nk_dims{dim_nk};
  const std::array<int, 1> na_dims{dim_na};
  const std::array<int, 2> entry_dims{dim_ma, dim_mk};
  const std::array<int, 1> point_dims{dim_point};
  check(nc_put_att_text(ncid, define("sigma", NC_FLOAT, nk_dims), "units", 7,
                        "rad s-1"));
  check(nc_put_att_text(ncid, define("direction", NC_FLOAT, na_dims), "units",
                        6, "degree"));
  check(nc_put_att_text(ncid, define("depth", NC_FLOAT, {}), "units", 1, "m"));
  (void)define("num_points", NC_INT, entry_dims);
  for (const char *const name : kIntPointNames) {
    (void)define(name, NC_INT, point_dims);
  }
  for (const char *const name : kRealPointNames) {
    (void)define(name, NC_FLOAT, point_dims);
  }

  constexpr std::string_view title =
      "Xnl interaction grid (WRT nonlinear interactions, NL2)";
  constexpr std::string_view source =
      "xnl4v5 (WAVEWATCH IV), translated from the Xnl library by G. Ph. van "
      "Vledder";
  check(nc_put_att_text(ncid, NC_GLOBAL, "title", title.size(), title.data()));
  check(
      nc_put_att_text(ncid, NC_GLOBAL, "source", source.size(), source.data()));
  check(nc_put_att_text(ncid, NC_GLOBAL, "xnl_version", version.size(),
                        version.data()));
  check(nc_put_att_int(ncid, NC_GLOBAL, "format_version", NC_INT, 1,
                       &kFormatVersion));
  for (const HeaderField &field : kHeaderFields) {
    check(nc_put_att_int(ncid, NC_GLOBAL, field.name, NC_INT, 1,
                         &(header.*field.member)));
  }
  check(
      nc_put_att_float(ncid, NC_GLOBAL, "q_grav", NC_FLOAT, 1, &header.q_grav));
  check(nc_put_att_float(ncid, NC_GLOBAL, "qk_tail", NC_FLOAT, 1,
                         &header.qk_tail));
  check(nc_enddef(ncid));
  return status;
}

// --- int_sources ------------------------------------------------------------
/**
 * @brief The integer point arrays of the QUAD arrays.
 * @param quad The QUAD arrays.
 * @return The arrays, in the order of kIntPointNames.
 */
std::array<std::span<int>, 4> int_sources(const QuadArrays &quad) noexcept {
  return {quad.k2_index, quad.a2_index, quad.k4_index, quad.a4_index};
}

// --- real_sources -----------------------------------------------------------
/**
 * @brief The real point arrays of the QUAD arrays.
 * @param quad The QUAD arrays.
 * @return The arrays, in the order of kRealPointNames.
 */
std::array<std::span<float>, 9> real_sources(const QuadArrays &quad) noexcept {
  return {
      quad.k2_weight1, quad.k2_weight2, quad.k2_weight3,
      quad.k2_weight4, quad.k4_weight1, quad.k4_weight2,
      quad.k4_weight3, quad.k4_weight4, quad.locus_factor,
  };
}

// --- gather -----------------------------------------------------------------
/**
 * @brief Collects the stored points of a QUAD array in the file order.
 * @tparam T Value type.
 * @param source The QUAD array (mk * ma * klocus).
 * @param num_points QUAD_NLOC (mk * ma).
 * @param total Number of stored points.
 * @return The values.
 */
template <typename T>
std::vector<T> gather(const std::span<const T> source,
                      const std::span<const int> num_points,
                      const std::size_t total) {
  std::vector<T> values;
  values.reserve(total);
  const std::size_t entries = num_points.size();
  for (std::size_t entry = 0; entry < entries; ++entry) {
    for (int iloc = 0; iloc < num_points[entry]; ++iloc) {
      values.push_back(
          source[entry + (entries * static_cast<std::size_t>(iloc))]);
    }
  }
  return values;
}

// --- scatter ----------------------------------------------------------------
/**
 * @brief Distributes the stored points over a QUAD array (inverse of
 * gather); all other slots are set to zero.
 * @tparam T Value type.
 * @param values The stored values in the file order.
 * @param num_points QUAD_NLOC (mk * ma).
 * @param[out] target The QUAD array (mk * ma * klocus).
 */
template <typename T>
void scatter(const std::span<const T> values,
             const std::span<const int> num_points,
             const std::span<T> target) noexcept {
  std::ranges::fill(target, T{});
  const std::size_t entries = num_points.size();
  std::size_t next = 0;
  for (std::size_t entry = 0; entry < entries; ++entry) {
    for (int iloc = 0; iloc < num_points[entry]; ++iloc) {
      target[entry + (entries * static_cast<std::size_t>(iloc))] =
          values[next++];
    }
  }
}

#endif // XNL4V5_HAVE_NETCDF

} // namespace

// --- check_grid_file --------------------------------------------------------
/**
 * @brief Checks an existing grid file against the current settings.
 * @param path File name.
 * @param header The current settings.
 * @param spectrum The current spectral grid.
 * @return The status.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
GridFileResult check_grid_file(const std::string_view path,
                               const XnlGridHeader &header,
                               const GridSpectrum &spectrum) {
#ifdef XNL4V5_HAVE_NETCDF
  int ncid = -1;
  GridFileResult result =
      open_and_check(std::string(path), header, spectrum, ncid);
  if (result.status == GridFileStatus::kValid) {
    (void)nc_close(ncid);
  }
  return result;
#else
  (void)path;
  (void)header;
  (void)spectrum;
  return fail(GridFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

// --- read_grid_file ---------------------------------------------------------
/**
 * @brief Checks and reads a grid file into the QUAD arrays.
 * @details The number of points (dimension point) must equal the sum of the
 * positive entries of num_points, and each entry at most klocus.
 * @param path File name.
 * @param header The current settings.
 * @param spectrum The current spectral grid.
 * @param[out] quad The QUAD arrays, with the dimensions of the header.
 * @return kValid if the file was valid and read, otherwise the status.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
GridFileResult read_grid_file(const std::string_view path,
                              const XnlGridHeader &header,
                              const GridSpectrum &spectrum,
                              const QuadArrays &quad) {
#ifdef XNL4V5_HAVE_NETCDF
  int id = -1;
  GridFileResult result =
      open_and_check(std::string(path), header, spectrum, id);
  if (result.status != GridFileStatus::kValid) {
    return result;
  }
  NcFile file(id);
  const int ncid = file.id();

  std::vector<int> num_points(quad.num_points.size());
  int varid = 0;
  int status = nc_inq_varid(ncid, "num_points", &varid);
  if (status == NC_NOERR) {
    status = nc_get_var_int(ncid, varid, num_points.data());
  }
  if (status != NC_NOERR) {
    return fail(GridFileStatus::kUnreadable, nc_text("num_points", status));
  }
  if (std::ranges::any_of(
          num_points, [&header](const int n) { return n > header.klocus; })) {
    return fail(GridFileStatus::kUnreadable, "num_points above klocus");
  }
  const std::size_t total = count_points(num_points);
  int dimid = 0;
  std::size_t stored = 0;
  status = nc_inq_dimid(ncid, "point", &dimid);
  if (status == NC_NOERR) {
    status = nc_inq_dimlen(ncid, dimid, &stored);
  }
  if (status != NC_NOERR || stored != total) {
    return fail(GridFileStatus::kUnreadable, "inconsistent number of points");
  }

  // Read all point variables before changing the QUAD arrays
  std::vector<std::vector<int>> int_values(kIntPointNames.size(),
                                           std::vector<int>(total));
  std::vector<std::vector<float>> real_values(kRealPointNames.size(),
                                              std::vector<float>(total));
  const std::array<std::size_t, 1> start{0};
  const std::array<std::size_t, 1> count{total};
  const std::span<const char *const> int_names(kIntPointNames);
  const std::span<const char *const> real_names(kRealPointNames);
  for (std::size_t i = 0; i < int_names.size(); ++i) {
    status = nc_inq_varid(ncid, int_names[i], &varid);
    if (status == NC_NOERR && total > 0U) {
      status = nc_get_vara_int(ncid, varid, start.data(), count.data(),
                               int_values[i].data());
    }
    if (status != NC_NOERR) {
      return fail(GridFileStatus::kUnreadable, nc_text(int_names[i], status));
    }
  }
  for (std::size_t i = 0; i < real_names.size(); ++i) {
    status = nc_inq_varid(ncid, real_names[i], &varid);
    if (status == NC_NOERR && total > 0U) {
      status = nc_get_vara_float(ncid, varid, start.data(), count.data(),
                                 real_values[i].data());
    }
    if (status != NC_NOERR) {
      return fail(GridFileStatus::kUnreadable, nc_text(real_names[i], status));
    }
  }

  std::ranges::copy(num_points, quad.num_points.begin());
  const auto ints = int_sources(quad);
  const std::span<const std::span<int>> int_targets(ints);
  for (std::size_t i = 0; i < int_targets.size(); ++i) {
    scatter<int>(int_values[i], num_points, int_targets[i]);
  }
  const auto reals = real_sources(quad);
  const std::span<const std::span<float>> real_targets(reals);
  for (std::size_t i = 0; i < real_targets.size(); ++i) {
    scatter<float>(real_values[i], num_points, real_targets[i]);
  }
  return {};
#else
  (void)path;
  (void)header;
  (void)spectrum;
  (void)quad;
  return fail(GridFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

// --- write_grid_file --------------------------------------------------------
/**
 * @brief Writes a grid file.
 * @details The file is written as path + ".tmp" and renamed to path when it
 * is complete; the temporary file is removed after an error.
 * @param path File name.
 * @param header The settings.
 * @param spectrum The spectral grid.
 * @param quad The QUAD arrays.
 * @param version Version of the Xnl library (Q_VERSION).
 * @return kValid if written, kUnreadable for an error, kNoNetcdf.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
GridFileResult write_grid_file(const std::string_view path,
                               const XnlGridHeader &header,
                               const GridSpectrum &spectrum,
                               const QuadArrays &quad,
                               const std::string_view version) {
#ifdef XNL4V5_HAVE_NETCDF
  const std::string target(path);
  const std::string temporary = target + ".tmp";
  int id = -1;
  // NC_CLOBBER (0) is the default: an existing temporary file is replaced
  int status = nc_create(temporary.c_str(), NC_NETCDF4, &id);
  if (status != NC_NOERR) {
    return fail(GridFileStatus::kUnreadable, nc_text("create", status));
  }
  NcFile file(id);
  const int ncid = file.id();
  const auto failed = [&file, &temporary](const std::string_view what,
                                          const int code) {
    (void)file.close();
    (void)std::remove(temporary.c_str());
    return fail(GridFileStatus::kUnreadable, nc_text(what, code));
  };

  std::vector<int> varids;
  status = define_file(ncid, header, version, varids);
  if (status != NC_NOERR) {
    return failed("define", status);
  }
  status = nc_put_var_float(ncid, varids[0], spectrum.sigma.data());
  if (status == NC_NOERR) {
    status = nc_put_var_float(ncid, varids[1], spectrum.direction_deg.data());
  }
  if (status == NC_NOERR) {
    status = nc_put_var_float(ncid, varids[2], &header.depth);
  }
  if (status == NC_NOERR) {
    status = nc_put_var_int(ncid, varids[3], quad.num_points.data());
  }
  if (status != NC_NOERR) {
    return failed("write grid", status);
  }

  const std::span<const int> num_points = quad.num_points;
  const std::size_t total = count_points(num_points);
  const std::array<std::size_t, 1> start{0};
  const std::array<std::size_t, 1> count{total};
  std::size_t next = 4;
  if (total > 0U) {
    for (const std::span<int> source : int_sources(quad)) {
      const std::vector<int> values = gather<int>(source, num_points, total);
      status = nc_put_vara_int(ncid, varids[next++], start.data(), count.data(),
                               values.data());
      if (status != NC_NOERR) {
        return failed("write points", status);
      }
    }
    for (const std::span<float> source : real_sources(quad)) {
      const std::vector<float> values =
          gather<float>(source, num_points, total);
      status = nc_put_vara_float(ncid, varids[next++], start.data(),
                                 count.data(), values.data());
      if (status != NC_NOERR) {
        return failed("write points", status);
      }
    }
  }
  status = file.close();
  if (status != NC_NOERR) {
    (void)std::remove(temporary.c_str());
    return fail(GridFileStatus::kUnreadable, nc_text("close", status));
  }
  if (std::rename(temporary.c_str(), target.c_str()) != 0) {
    (void)std::remove(temporary.c_str());
    return fail(GridFileStatus::kUnreadable, "rename of the temporary file");
  }
  return {};
#else
  (void)path;
  (void)header;
  (void)spectrum;
  (void)quad;
  (void)version;
  return fail(GridFileStatus::kNoNetcdf, "built without NetCDF");
#endif
}

} // namespace xnl4v5
