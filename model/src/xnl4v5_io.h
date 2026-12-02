/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_io.h
 * @brief Declarations of the grid files (NetCDF-4) of the Xnl library for the
 * WRT (exact) nonlinear four-wave interactions.
 * @details The interaction grid (QUAD arrays, see xnl4v5_quad.h) of each
 * depth is stored in a NetCDF-4 file quadNNNNN_bqf.nc (NNNNN the coded depth,
 * 99999 for deep water), which replaces the Binary Quadruplet File (BQF)
 * quadNNNNN.bqf of the Xnl library by G. Ph. van Vledder. The name keeps
 * "bqf" as a link to the original files. The file is read if it exists and
 * matches the current settings, otherwise the grid is computed and written.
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
 * Without NetCDF (CMake option NETCDF off, macro XNL4V5_HAVE_NETCDF not
 * defined), the functions return kNoNetcdf, and the grid is computed for
 * each depth without storing it.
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
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_IO_H
#define XNL4V5_IO_H

// Local
#include "xnl4v5_quad.h"

// System
#include <cstdint>
#include <span>
#include <string>
#include <string_view>

// --- XnlGridHeader ----------------------------------------------------------
/**
 * @brief Settings that determine the interaction grid (C layout).
 * @details Standard-layout structure that matches the BIND(C) derived type
 * XNL_GRID_HEADER in mod_xnl4v5.f90.
 */
struct XnlGridHeader {
  int nkq;        ///< Number of wavenumbers (NKQ).
  int naq;        ///< Number of directions (NAQ).
  int nlocus0;    ///< Preferred number of points on a locus (NLOCUS0).
  int klocus;     ///< Points per locus in the QUAD arrays (KLOCUS).
  int mkq;        ///< First dimension of the QUAD arrays (MKQ).
  int maq;        ///< Second dimension of the QUAD arrays (MAQ).
  int iq_grid;    ///< Type of spectral grid (IQ_GRID).
  int iq_geom;    ///< Geometric scaling (IQ_GEOM).
  int iq_disp;    ///< Dispersion relation (IQ_DISP).
  int iq_cple;    ///< Coupling coefficient (IQ_CPLE).
  int iq_locus;   ///< Method for the locus (IQ_LOCUS).
  int iq_lump;    ///< Lumping (IQ_LUMP).
  int iq_gauleg;  ///< Gauss-Legendre points (IQ_GAULEG).
  int iq_mod;     ///< Redistribution of the locus points (IQ_MOD).
  int iq_compact; ///< Compaction of the loci (IQ_COMPACT).
  int iq_sym;     ///< Symmetry reduction (IQ_SYM).
  float depth;    ///< Depth of the grid (S_DEPTH of Q_CTRGRID).
  float q_grav;   ///< Acceleration of gravity (Q_GRAV).
  float qk_tail;  ///< Power of the spectral tail of N(k) (QK_TAIL).
};

namespace xnl4v5 {

// --- GridFileStatus ---------------------------------------------------------
/**
 * @brief Result of the check, reading or writing of a grid file.
 */
enum class GridFileStatus : std::uint8_t {
  kValid = 0,      ///< File valid (and read or written).
  kMissing = 1,    ///< File does not exist or cannot be opened.
  kMismatch = 2,   ///< File valid, but for other settings.
  kUnreadable = 3, ///< File corrupt or inconsistent, or write error.
  kNoNetcdf = 4,   ///< Library built without NetCDF.
};

// --- GridFileResult ---------------------------------------------------------
/**
 * @brief Status and explanation of a grid file operation.
 */
struct GridFileResult {
  GridFileStatus status = GridFileStatus::kValid; ///< The status.
  std::string reason; ///< Explanation for a status other than kValid.
};

// --- GridSpectrum -----------------------------------------------------------
/**
 * @brief Spectral grid of an interaction grid.
 */
struct GridSpectrum {
  std::span<const float> sigma;         ///< Radian frequencies (Q_SIG).
  std::span<const float> direction_deg; ///< Directions in degrees (Q_AD).
};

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
[[nodiscard]] GridFileResult check_grid_file(std::string_view path,
                                             const XnlGridHeader &header,
                                             const GridSpectrum &spectrum);

// --- read_grid_file ---------------------------------------------------------
/**
 * @brief Checks and reads a grid file into the QUAD arrays.
 * @param path File name.
 * @param header The current settings.
 * @param spectrum The current spectral grid.
 * @param[out] quad The QUAD arrays, with the dimensions of the header (unused
 * slots are set to zero, entries without points to -1).
 * @return kValid if the file was valid and read, otherwise the status of the
 * check (the arrays are then unchanged) or kUnreadable.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] GridFileResult read_grid_file(std::string_view path,
                                            const XnlGridHeader &header,
                                            const GridSpectrum &spectrum,
                                            const QuadArrays &quad);

// --- write_grid_file --------------------------------------------------------
/**
 * @brief Writes a grid file.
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
[[nodiscard]] GridFileResult write_grid_file(std::string_view path,
                                             const XnlGridHeader &header,
                                             const GridSpectrum &spectrum,
                                             const QuadArrays &quad,
                                             std::string_view version);

} // namespace xnl4v5

// --- C-compatible ABI interfaces for Fortran interoperability ---------------
extern "C" {

/**
 * @brief Fortran interface to xnl4v5::check_grid_file.
 * @param path File name (not null-terminated).
 * @param path_length Length of path.
 * @param header The current settings (XNL_GRID_HEADER).
 * @param sigma Radian frequencies (size nkq).
 * @param direction_deg Directions in degrees (size naq).
 * @param[out] reason Explanation (blank-padded).
 * @param reason_length Length of reason.
 * @return The status (xnl4v5::GridFileStatus).
 */
int xnl_grid_file_check_cpp(const char *path, int path_length,
                            const XnlGridHeader *header, const float *sigma,
                            const float *direction_deg, char *reason,
                            int reason_length) noexcept;

/**
 * @brief Fortran interface to xnl4v5::read_grid_file, into the QUAD storage
 * of the library.
 * @param path File name (not null-terminated).
 * @param path_length Length of path.
 * @param header The current settings (XNL_GRID_HEADER).
 * @param sigma Radian frequencies (size nkq).
 * @param direction_deg Directions in degrees (size naq).
 * @param[out] reason Explanation (blank-padded).
 * @param reason_length Length of reason.
 * @return The status (xnl4v5::GridFileStatus).
 */
int xnl_grid_file_read_cpp(const char *path, int path_length,
                           const XnlGridHeader *header, const float *sigma,
                           const float *direction_deg, char *reason,
                           int reason_length) noexcept;

/**
 * @brief Fortran interface to xnl4v5::write_grid_file, from the QUAD storage
 * of the library.
 * @param path File name (not null-terminated).
 * @param path_length Length of path.
 * @param header The settings (XNL_GRID_HEADER).
 * @param sigma Radian frequencies (size nkq).
 * @param direction_deg Directions in degrees (size naq).
 * @param version Version of the Xnl library (not null-terminated).
 * @param version_length Length of version.
 * @param[out] reason Explanation (blank-padded).
 * @param reason_length Length of reason.
 * @return The status (xnl4v5::GridFileStatus).
 */
int xnl_grid_file_write_cpp(const char *path, int path_length,
                            const XnlGridHeader *header, const float *sigma,
                            const float *direction_deg, const char *version,
                            int version_length, char *reason,
                            int reason_length) noexcept;

} // extern "C"

#endif // XNL4V5_IO_H
