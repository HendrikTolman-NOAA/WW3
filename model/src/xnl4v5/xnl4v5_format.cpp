/**
 *       +--------------------------------------------------------+
 *       | WAVEWATCH IV, open source, code management by NOAA/NWS |
 *       +--------------------------------------------------------+
 *
 * @file xnl4v5_format.cpp
 * @brief Implementation of the Fortran-style formatting of the output lines
 * of the Xnl library for the WRT (exact) nonlinear four-wave interactions.
 * @details Implementation of the Fortran formatting of the output lines
 * (declarations in xnl4v5_format.h). The output lines of the status report
 * (xnl4v5_report.h) keep the layout of the WRITE statements of the Xnl library
 * by G. Ph. van Vledder (mod_xnl4v5.f90), so that the output can be compared
 * line by line with the Fortran code. FortranLine builds one record from the
 * edit descriptors used there (A, nX, Iw, Iw.m, Fw.d, Ew.d), with the rules of
 * gfortran: rounding of the exact binary value to the nearest decimal (ties to
 * even), a sign for negative values that round to zero, a leading zero where
 * the width allows it, asterisks if the value does not fit, and NaN, Inf and
 * Infinity for non-finite values. list_directed builds a list-directed record
 * (WRITE(*,*)) of character and integer items: a leading blank, character items
 * without separators, and integers in a field of 12 characters. The values are
 * converted to double (exact) and rounded with std::to_chars, which rounds the
 * exact binary value to the nearest decimal (ties to even), as gfortran.
 *
 * The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
 * identified as GenAI) for code development and refactoring. Whenever GenSI is
 * used, NWS requires a full human review of code before it is added to its
 * repositories.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-03
 */

// Local
#include "xnl4v5_format.h"

// System
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <initializer_list>
#include <memory>
#include <string>
#include <string_view>
#include <system_error>
#include <variant>

namespace xnl4v5 {

namespace {

/// Width of an integer in a list-directed record of gfortran (default kind).
constexpr int kListIntegerWidth = 12;
/// Width needed for "Infinity".
constexpr int kInfinityWidth = 8;
/// Width needed for "Inf" and "NaN".
constexpr int kShortSpecialWidth = 3;
/// Size of the buffer of std::to_chars (enough for all float values).
constexpr std::size_t kBufferSize = 128;
/// Largest exponent with two digits in the Ew.d form.
constexpr int kMaxTwoDigitExponent = 99;
/// Base of the decimal exponent.
constexpr int kDecimalBase = 10;

// --- stars ------------------------------------------------------------------
/**
 * @brief Field of asterisks (value does not fit).
 * @param width Field width.
 * @return The field.
 */
std::string stars(const int width) {
  return {std::string(static_cast<std::size_t>(width > 0 ? width : 0), '*')};
}

// --- right_justify ----------------------------------------------------------
/**
 * @brief Right-justifies a text in a field, asterisks if it does not fit.
 * @param text The text.
 * @param width Field width.
 * @return The field.
 */
std::string right_justify(const std::string &text, const int width) {
  const auto field = static_cast<std::size_t>(width > 0 ? width : 0);
  if (text.size() > field) {
    return stars(width);
  }
  return std::string(field - text.size(), ' ') + text;
}

// --- special_value ----------------------------------------------------------
/**
 * @brief Field of a non-finite value (NaN, Inf, Infinity) as gfortran.
 * @param value The value (NaN or infinite).
 * @param width Field width.
 * @return The field.
 */
std::string special_value(const float value, const int width) {
  if (std::isnan(value)) {
    return width >= kShortSpecialWidth ? right_justify("NaN", width)
                                       : stars(width);
  }
  const bool negative = std::signbit(value);
  const int sign_width = negative ? 1 : 0;
  const std::string sign = negative ? "-" : "";
  if (width >= kInfinityWidth + sign_width) {
    return right_justify(sign + "Infinity", width);
  }
  if (width >= kShortSpecialWidth + sign_width) {
    return right_justify(sign + "Inf", width);
  }
  return stars(width);
}

// --- print_double -----------------------------------------------------------
/**
 * @brief Text of a double with a precision (std::to_chars, rounded as printf
 * with "%.*f" or "%.*e").
 * @param format std::chars_format::fixed or std::chars_format::scientific.
 * @param precision The precision.
 * @param value The value.
 * @return The text.
 */
std::string print_double(const std::chars_format format, const int precision,
                         const double value) {
  std::array<char, kBufferSize> buffer{};
  const std::to_chars_result result = std::to_chars(
      buffer.data(), std::to_address(buffer.end()), value, format, precision);
  if (result.ec != std::errc{}) {
    return {};
  }
  return {buffer.data(), result.ptr};
}

} // namespace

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
std::string format_int(const int value, const int width, const int min_digits) {
  const long long magnitude = std::llabs(static_cast<long long>(value));
  std::string digits = std::to_string(magnitude);
  if (min_digits > 0 && digits.size() < static_cast<std::size_t>(min_digits)) {
    digits.insert(0, static_cast<std::size_t>(min_digits) - digits.size(), '0');
  }
  if (value < 0) {
    digits.insert(0, 1, '-');
  }
  return right_justify(digits, width);
}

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
std::string format_fixed(const float value, const int width,
                         const int decimals) {
  if (!std::isfinite(value)) {
    return special_value(value, width);
  }
  std::string text = print_double(std::chars_format::fixed, decimals,
                                  static_cast<double>(value));
  if (decimals == 0) {
    text += '.'; // Fortran Fw.0 keeps the decimal point
  }
  const auto field = static_cast<std::size_t>(width > 0 ? width : 0);
  if (text.size() > field) {
    // drop the optional leading zero of 0.ddd or -0.ddd
    const std::size_t zero = text.front() == '-' ? 1U : 0U;
    if (text.size() > zero + 1U && text[zero] == '0' &&
        text[zero + 1U] == '.') {
      text.erase(zero, 1U);
    }
  }
  return right_justify(text, width);
}

namespace {

// --- Mantissa ---------------------------------------------------------------
/**
 * @brief Decimal digits and exponent of a value in the form 0.ddd E+xx.
 */
struct Mantissa {
  std::string digits; ///< The digits ddd.
  int exponent = 0;   ///< The exponent xx.
};

// --- exponent_of ------------------------------------------------------------
/**
 * @brief Exponent of the scientific text of std::to_chars ("e+01", "e-05").
 * @param text The text after the mantissa digits, starting with 'e'.
 * @return The exponent.
 */
int exponent_of(std::string_view text) noexcept {
  text.remove_prefix(1U); // 'e'
  const bool negative = !text.empty() && text.front() == '-';
  if (!text.empty() && (text.front() == '-' || text.front() == '+')) {
    text.remove_prefix(1U);
  }
  int magnitude = 0;
  for (const char c : text) {
    magnitude = (magnitude * kDecimalBase) + (c - '0');
  }
  return negative ? -magnitude : magnitude;
}

// --- mantissa_of ------------------------------------------------------------
/**
 * @brief Digits and exponent of a finite value in the form 0.ddd E+xx,
 * rounded to the given number of digits as gfortran.
 * @param value The value (finite).
 * @param num_digits Number of digits.
 * @return The digits and the exponent (zero for a zero value).
 */
Mantissa mantissa_of(const float value, const std::size_t num_digits) {
  if (value == 0.0F) {
    return Mantissa{.digits = std::string(num_digits, '0'), .exponent = 0};
  }
  // d.ddd...e+xx with d significant digits
  const std::string text = print_double(std::chars_format::scientific,
                                        static_cast<int>(num_digits) - 1,
                                        std::fabs(static_cast<double>(value)));
  const std::string_view view(text);
  const std::size_t e_pos = view.find('e');
  Mantissa result;
  for (const char c : view.substr(0, e_pos)) {
    if (c != '.') {
      result.digits += c;
    }
  }
  result.exponent = exponent_of(view.substr(e_pos)) + 1;
  return result;
}

} // namespace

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
std::string format_exponent(const float value, const int width,
                            const int digits) {
  if (!std::isfinite(value)) {
    return special_value(value, width);
  }
  const Mantissa mantissa =
      mantissa_of(value, static_cast<std::size_t>(digits > 0 ? digits : 1));
  std::string text = std::signbit(value) ? "-0." : "0.";
  text += mantissa.digits;
  const int exponent = mantissa.exponent;
  const int magnitude = std::abs(exponent);
  if (magnitude > kMaxTwoDigitExponent) {
    text += exponent < 0 ? '-' : '+';
    text += std::to_string(magnitude);
  } else {
    text += exponent < 0 ? "E-" : "E+";
    if (magnitude < kDecimalBase) {
      text += '0';
    }
    text += std::to_string(magnitude);
  }
  const auto field = static_cast<std::size_t>(width > 0 ? width : 0);
  if (text.size() > field) {
    // drop the optional leading zero
    text.erase(text.front() == '-' ? 1U : 0U, 1U);
  }
  return right_justify(text, width);
}

// --- FortranLine ------------------------------------------------------------
/**
 * @brief A edit descriptor: the text as given (no trimming).
 * @param text The text.
 * @return This line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
FortranLine &FortranLine::a(const std::string_view text) {
  text_ += text;
  return *this;
}

/**
 * @brief nX edit descriptor: blanks.
 * @param count Number of blanks.
 * @return This line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
FortranLine &FortranLine::x(const int count) {
  text_.append(static_cast<std::size_t>(count > 0 ? count : 0), ' ');
  return *this;
}

/**
 * @brief Iw or Iw.m edit descriptor.
 * @param value The value.
 * @param width Field width w.
 * @param min_digits Minimum number of digits m (0 for Iw).
 * @return This line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
FortranLine &FortranLine::i(const int value, const int width,
                            const int min_digits) {
  text_ += format_int(value, width, min_digits);
  return *this;
}

/**
 * @brief Fw.d edit descriptor.
 * @param value The value.
 * @param width Field width w.
 * @param decimals Number of decimals d.
 * @return This line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
FortranLine &FortranLine::f(const float value, const int width,
                            const int decimals) {
  text_ += format_fixed(value, width, decimals);
  return *this;
}

/**
 * @brief Ew.d edit descriptor (exponent with two digits).
 * @param value The value.
 * @param width Field width w.
 * @param digits Number of digits d of the mantissa.
 * @return This line.
 * @author Main Author(s): Aldgisl (AI Persona) and Hendrik L. Tolman
 * @author Contributors: Kiro (Agentic AI/SI)
 * @date Initial: 2026-12-02
 * @date Last update: 2026-12-02
 */
FortranLine &FortranLine::e(const float value, const int width,
                            const int digits) {
  text_ += format_exponent(value, width, digits);
  return *this;
}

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
std::string list_directed(const std::initializer_list<ListItem> items) {
  if (items.size() == 0U) {
    return {};
  }
  std::string text = " ";
  for (const ListItem &item : items) {
    if (const auto *const chars = std::get_if<std::string_view>(&item)) {
      text += *chars;
    } else {
      text += format_int(std::get<int>(item), kListIntegerWidth);
    }
  }
  return text;
}

} // namespace xnl4v5
