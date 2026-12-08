---
inclusion: always
---

# C++ header conventions (WW4 code in this repository)

- Use `#pragma once` in every C++ header (`.h`, `.hpp`), directly after the file header comment. Do not use `#ifndef`/`#define`/`#endif` include guards. This follows the WW4 repository.
- The clang-tidy check `portability-avoid-pragma-once` is disabled in `model/src/.clang-tidy` for this reason. Do not re-enable it.
- Lint headers through the `.cpp` files that include them (the `HeaderFilterRegex` of `model/src/.clang-tidy` covers `model/src/`). Linting a header on its own reports `#pragma once in main file`.
- Does not apply to Fortran include files (e.g. `w3macros.h`) or third-party headers (e.g. OASIS under `regtests/`).
