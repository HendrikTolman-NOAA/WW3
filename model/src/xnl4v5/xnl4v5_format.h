/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_format.h
 * @brief Declarations of the Fortran-style formatting of the output lines of
 * the Xnl library for the WRT (exact) nonlinear four-wave interactions.
 * @details The output lines of the status report (xnl4v5_report.h) keep the
 * layout of the WRITE statements of the Xnl library by G. Ph. van Vledder
 * (mod_xnl4v5.f90), so that the output can be compared line by line with the
 * Fortran code. FortranLine builds one record from the edit descriptors used
 * there (A, nX, Iw, Iw.m, Fw.d, Ew.d), with the rules of gfortran: rounding
 * of the exact binary value to the nearest decimal (ties to even), a sign for
 * negative values that round to zero, a leading zero where the width allows
 * it, asterisks if the value does not fit, and NaN, Inf and Infinity for
 * non-finite values. list_directed builds a list-directed record (WRITE(*,*))
 * of character and integer items: a leading blank, character items without
 * separators, and integers in a field of 12 characters.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */

#ifndef XNL4V5_FORMAT_H
#define XNL4V5_FORMAT_H

// System
#include <initializer_list>
#include <string>
#include <string_view>
#include <variant>

namespace xnl4v5 {

// --- FortranLine ------------------------------------------------------------
/**
 * @brief One record of a formatted Fortran WRITE.
 * @details The edit descriptors are applied in the order of the calls, for
 * example WRITE(u,'(a,i4,f8.2)') 'x', n, v is
 * FortranLine().a("x").i(n, 4).f(v, 8, 2).str().
 */
class FortranLine {
public:
  /**
   * @brief A edit descriptor: the text as given (no trimming).
   * @param text The text.
   * @return This line.
   */
  FortranLine &a(std::string_view text);

  /**
   * @brief nX edit descriptor: blanks.
   * @param count Number of blanks.
   * @return This line.
   */
  FortranLine &x(int count = 1);

  /**
   * @brief Iw or Iw.m edit descriptor.
   * @param value The value.
   * @param width Field width w.
   * @param min_digits Minimum number of digits m (0 for Iw).
   * @return This line.
   */
  FortranLine &i(int value, int width, int min_digits = 0);

  /**
   * @brief Fw.d edit descriptor.
   * @param value The value.
   * @param width Field width w.
   * @param decimals Number of decimals d.
   * @return This line.
   */
  FortranLine &f(float value, int width, int decimals);

  /**
   * @brief Ew.d edit descriptor (exponent with two digits).
   * @param value The value.
   * @param width Field width w.
   * @param digits Number of digits d of the mantissa.
   * @return This line.
   */
  FortranLine &e(float value, int width, int digits);

  /**
   * @brief The record.
   * @return The text of the record.
   */
  [[nodiscard]] const std::string &str() const noexcept { return text_; }

private:
  std::string text_; ///< Text of the record.
};

// --- format_int -------------------------------------------------------------
/**
 * @brief Iw or Iw.m edit descriptor.
 * @param value The value.
 * @param width Field width w.
 * @param min_digits Minimum number of digits m (0 for Iw).
 * @return The field (w characters).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::string format_int(int value, int width, int min_digits = 0);

// --- format_fixed -----------------------------------------------------------
/**
 * @brief Fw.d edit descriptor.
 * @param value The value.
 * @param width Field width w.
 * @param decimals Number of decimals d.
 * @return The field (w characters).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::string format_fixed(float value, int width, int decimals);

// --- format_exponent --------------------------------------------------------
/**
 * @brief Ew.d edit descriptor (exponent with two digits).
 * @param value The value.
 * @param width Field width w.
 * @param digits Number of digits d of the mantissa.
 * @return The field (w characters).
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::string format_exponent(float value, int width, int digits);

// --- ListItem ---------------------------------------------------------------
/**
 * @brief Item of a list-directed record: text or integer.
 */
using ListItem = std::variant<std::string_view, int>;

// --- list_directed ----------------------------------------------------------
/**
 * @brief List-directed record (WRITE(*,*)) of gfortran.
 * @param items The items; no items give an empty record.
 * @return The record.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
[[nodiscard]] std::string list_directed(std::initializer_list<ListItem> items);

} // namespace xnl4v5

#endif // XNL4V5_FORMAT_H
