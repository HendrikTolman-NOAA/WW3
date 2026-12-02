/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_capi.h
 * @brief C interface of the Xnl library for the WRT (exact) nonlinear
 * four-wave interactions, for host models in Fortran or C.
 * @details The functions use one instance of the class Xnl (xnl4v5.h), as
 * the former Fortran module m_xnldata of mod_xnl4v5.f90 (Xnl library by G.
 * Ph. van Vledder):
 * - xnl_config_entry_add_cpp adds an entry of the configuration file
 *   xnl4v5.cfg, read by the host model, for the next call of xnl_init_cpp;
 * - xnl_init_cpp (XNL_INIT) and xnl_main_cpp (XNL_MAIN) call Xnl::init and
 *   Xnl::compute, with the arguments of the Fortran routines;
 * - xnl_message_count_cpp, xnl_message_get_cpp, xnl_message_line_get_cpp,
 *   xnl_output_count_cpp, xnl_output_get_cpp and xnl_report_clear_cpp read
 *   and clear the status report (xnl4v5_report.h).
 * Arrays are in Fortran order (first index fastest); texts are passed with
 * their length, without terminating null, and returned blank-padded. In
 * WAVEWATCH III, the functions are called from w3snl2md.F90 (INSNL2, W3SNL2
 * and W3SNL2M) through BIND(C) interfaces.
 *
 * Possible bug of the host model interface (kept, not tested): there is one
 * instance. In WAVEWATCH III, INSNL2 calls xnl_init_cpp each time a model
 * definition file is read, so that with several grids (ww3_multi) the
 * settings and interaction grids of the last grid are used for all grids,
 * which is wrong if the spectral grids differ. The Fortran code had the same
 * single state (module m_xnldata).
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @author Code Heritage: Replaces the interfaces XNL_INIT, XNL_MAIN and the
 * message routines of module m_xnldata of mod_xnl4v5.f90 (Xnl library by G.
 * Ph. van Vledder), as included in WAVEWATCH III (WW3) for the NL2 source
 * term.
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_CAPI_H
#define XNL4V5_CAPI_H

// --- C-compatible ABI interfaces for host models ----------------------------
extern "C" {

/**
 * @brief Adds an entry of the configuration file xnl4v5.cfg for the next
 * call of xnl_init_cpp (the entries are used and cleared there).
 * @param key The key (not null-terminated, trailing blanks are ignored).
 * @param key_length Length of key.
 * @param value The value.
 */
void xnl_config_entry_add_cpp(const char *key, int key_length,
                              float value) noexcept;

/**
 * @brief Initialization (XNL_INIT).
 * @param sigma Radian frequencies (size nsigma).
 * @param dird Directions in degrees (size ndir).
 * @param nsigma Number of frequencies.
 * @param ndir Number of directions.
 * @param pftail Power of the spectral tail of E(f).
 * @param x_grav Acceleration of gravity.
 * @param depth Depths of the interaction grids (size ndepth).
 * @param ndepth Number of depths.
 * @param iquad Method: 1 deep, 2 deep with WAM scaling, 3 finite depth.
 * @param iqgrid Spectral grid: 1, 2 sector, 3 full circle.
 * @param iproc Process number, printed if >= 0.
 * @param config_found 1 if the configuration file exists (its entries are
 * given with xnl_config_entry_add_cpp), otherwise 0.
 * @return The error code IERR of Xnl::init (0 on success).
 */
int xnl_init_cpp(const float *sigma, const float *dird, int nsigma, int ndir,
                 float pftail, float x_grav, const float *depth, int ndepth,
                 int iquad, int iqgrid, int iproc, int config_found) noexcept;

/**
 * @brief Transfer and diagonal term (XNL_MAIN).
 * @param aspec Action density spectrum (nsig, ndir).
 * @param sigma Radian frequencies (size nsig).
 * @param angle Directions in radians (size ndir).
 * @param nsig Number of frequencies.
 * @param ndir Number of directions.
 * @param depth Water depth in m.
 * @param iquad Method.
 * @param[out] xnl Transfer (nsig, ndir).
 * @param[out] diag Diagonal term (nsig, ndir).
 * @param iproc Process number, printed.
 * @return The number of errors IERR of Xnl::compute (0 on success).
 */
int xnl_main_cpp(const float *aspec, const float *sigma, const float *angle,
                 int nsig, int ndir, float depth, int iquad, float *xnl,
                 float *diag, int iproc) noexcept;

/**
 * @brief Number of messages in the report.
 * @return The number of messages.
 */
int xnl_message_count_cpp() noexcept;

/**
 * @brief Copies a message into blank-padded character buffers.
 * @param index 1-based index of the message.
 * @param[out] severity 1 warning, 2 error, 0 for an invalid index.
 * @param[out] name Name of the error.
 * @param name_length Length of the buffer name.
 * @param[out] text Message.
 * @param text_length Length of the buffer text.
 * @param[out] trace Trace of the Xnl routines.
 * @param trace_length Length of the buffer trace.
 * @return The number of additional lines of the message.
 */
int xnl_message_get_cpp(int index, int *severity, char *name, int name_length,
                        char *text, int text_length, char *trace,
                        int trace_length) noexcept;

/**
 * @brief Copies an additional line of a message into a blank-padded buffer.
 * @param index 1-based index of the message.
 * @param line_index 1-based index of the line.
 * @param[out] line The line (blank for invalid indices).
 * @param line_length Length of the buffer line.
 */
void xnl_message_line_get_cpp(int index, int line_index, char *line,
                              int line_length) noexcept;

/**
 * @brief Number of output lines in the report.
 * @return The number of output lines.
 */
int xnl_output_count_cpp() noexcept;

/**
 * @brief Copies an output line into a blank-padded buffer.
 * @param index 1-based index of the line.
 * @param[out] line The line (blank for an invalid index).
 * @param line_length Length of the buffer line.
 * @return The channel of the line (1 log, 2 print, 3 screen), 0 for an
 * invalid index.
 */
int xnl_output_get_cpp(int index, char *line, int line_length) noexcept;

/**
 * @brief Removes all messages and output lines from the report.
 */
void xnl_report_clear_cpp() noexcept;

} // extern "C"

#endif // XNL4V5_CAPI_H
