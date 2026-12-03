/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_io.h
 * @brief Declarations of the grid files (NetCDF-4) of the Xnl library for the
 * WRT (exact) nonlinear four-wave interactions.
 * @details The interaction grid (QUAD arrays, see xnl4v5_quad.h) of each depth
 * is stored in a NetCDF-4 file quadNNNNN_bqf.nc (NNNNN the coded depth, 99999
 * for deep water), which replaces the Binary Quadruplet File (BQF)
 * quadNNNNN.bqf of the Xnl library by G. Ph. van Vledder. The name keeps "bqf"
 * as a link to the original files. The file is read if it exists and matches
 * the current settings, otherwise the grid is computed and written. The file
 * contents, the validity check and the changes from the Fortran code are
 * described in xnl4v5_io.cpp.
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
 * @date Last update: 2026-12-03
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
 * @brief Settings that determine the interaction grid .
 * @details Formerly the C layout of the BIND(C) derived type XNL_GRID_HEADER of
 * mod_xnl4v5.f90; used by the class Xnl (xnl4v5.h).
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

#endif // XNL4V5_IO_H
