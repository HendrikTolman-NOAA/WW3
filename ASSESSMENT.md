# Assessment of the C++ conversion of the WAVEWATCH III source terms

Status of the conversion of the WAVEWATCH III (WW3) source term options to
C++ for WAVEWATCH IV (WW4) on the branch `FT-WW3-C++-conversion-for-WW4`, and
of the review of the possible bugs found during the conversion. Options are
those of `model/src/cmake/switches.json`. Bug fixes are submitted to the WW3
`develop` branch (NOAA-EMC/WW3) as well as to this branch.

Last update: 2026-12-11

## Converted to C++

| Group | Option | C++ unit | Bug review | WW3 develop PR | Conversion branch PR |
|---|---|---|---|---|---|
| Linear input | LN1 | `LN1_ww3` | Done: 1 fix (division by zero for USTAR = 0) | [#1663](https://github.com/NOAA-EMC/WW3/pull/1663) (open) | [#49](https://github.com/HendrikTolman-NOAA/WW3/pull/49) (merged) |
| Input and dissipation | ST1 | `ST1_ww3` | Done: clean | – | – |
| | ST2 | `ST2_ww3` | Done: 3 fixes (beta table edges, FPIMIN in W3SPR2, lower limit of IKHW); FPI units are a manual issue | [#1665](https://github.com/NOAA-EMC/WW3/pull/1665), [#1667](https://github.com/NOAA-EMC/WW3/pull/1667), [#1669](https://github.com/NOAA-EMC/WW3/pull/1669) (open) | [#51](https://github.com/HendrikTolman-NOAA/WW3/pull/51)–[#54](https://github.com/HendrikTolman-NOAA/WW3/pull/54) (merged) |
| | ST4 with STAB3 | `ST4_ww3`, `ST4_tables_ww3` | Left to the ST4 developers (12 possible bugs documented in the C++ code); e-mail with the list sent to the developers on 2026-12-11, requesting their initial input. STAB3 (gustiness, Abdalla and Cavaleri 2002) is part of W3SIN4 and converted with it (setting `stab3`), with no separate unit; its possible bugs (tail stress and LLWS from the second realization of u*) are among the 12 | – | – |
| | ST6 | `ST6_ww3` | Left to the ST6 developers (4 possible bugs documented in the C++ code); e-mail with the list sent to the developers on 2026-12-11, requesting their initial input | – | – |
| Nonlinear interactions | NL1 | `NL1_ww3` | Done: clean (DIA). The GQM sub-option (IQTYPE <= 0) stays Fortran and is not linked to the C++ code | – | – |
| | NL2 | `NL2_ww3`, `xnl4v5/` | Done: 2 fixes in the Xnl library (one value of g, one straight-locus threshold); SK_MAX is not a bug. Options not used by WW3 (by design), error handling and the host interface are left for WW4 | [#1671](https://github.com/NOAA-EMC/WW3/pull/1671) (open) | [#57](https://github.com/HendrikTolman-NOAA/WW3/pull/57) (merged) |
| | NL3 | `NL3_ww3` | To do: 4 possible bugs, and the NKD = 1300 issue with ST4 | – | – |
| | NLS | `NLS_ww3` (W3SNLS and INSNLS) | Reviewed: 3 possible bugs documented in the C++ code and kept (decision pending): with ST4, INSNLS uses NKD = 1300 of W3GDATMD (as NL3), so that only the shallow-water weights (kd up to about 0.3) are used; for a34 below about 0.02 the single-precision angles are NaN and pass the range check, and a34 = 0 (accepted by ww3_grid) gives MC = 0; in both cases the filtered spectrum is set to zero at the affected frequencies; for IFRMIN = 1 the interactions of the first frequency are discarded (and computed from undefined values). No regression test uses NLS (variants with NLS are used in CI) | – | [#63](https://github.com/HendrikTolman-NOAA/WW3/pull/63) (merged) |
| Bottom friction | BT1 | `BT1_ww3` | Done: clean | – | – |
| | BT4 | `BT4_ww3` | To do: 5 possible bugs | – | – |
| Depth-induced breaking | DB1 | `DB1_ww3` | Done: 1 fix (S, D and LBREAK set to 0, 0 and false for EMEAN = 0, where the early return left them unset) | Issue [#1678](https://github.com/NOAA-EMC/WW3/issues/1678); PR not yet submitted (branch `BF-DB1-early-return-outputs`) | [#65](https://github.com/HendrikTolman-NOAA/WW3/pull/65) (merged) |
| | DB2 | `DB2_ww3` | Done (C++ only, not called in WW3): sign corrected (D_db < 0, LBREAK set), zero outputs for EMEAN = 0 as for DB1; the unused FAK of W3SDB1 (IWB = 2) is kept as a comment with its possible intent (Janssen and Battjes, 2007); the factor 3 of Thornton and Guza (1983) is part of SDBC1 | n/a | [#66](https://github.com/HendrikTolman-NOAA/WW3/pull/66) (merged) |
| | | – (WW3 develop only) | Dead code in WW3 develop: see submitted issue. | Issue [#1679](https://github.com/NOAA-EMC/WW3/issues/1679) | – |
| Triad interactions | TR1 | `TR1_ww3` | Reviewed: `SA(NTH,100)` out of bounds for large NK (Fortran only), early return; alpha and frequency limit differ from the manual (decision pending) | – | Early return only |
| Stresses | FLX1–FLX5 | `FLX1_ww3` – `FLX5_ww3` | Done: clean | – | [#55](https://github.com/HendrikTolman-NOAA/WW3/pull/55) (merged) |
| Stability correction | STAB2 | `STAB2_ww3` (wrapper `w3stab2md.F90`) | Done: clean | – | [#59](https://github.com/HendrikTolman-NOAA/WW3/pull/59) (merged) |
| Stress diagnostics | FLD1 | `FLD1_ww3` (W3FLD1 and the helpers APPENDTAIL, SIG2WN, WND2Z0M and WND2SAT, also used by FLD2) | Reviewed: 9 possible bugs documented in the C++ code and kept (decision pending): no iteration limit in SIG2WN; SAT unset for TAILTYPE other than 0 and 1 (the Fortran result then depends on memory); INFLD only at the first call (multi-grid); order of the convergence tests (and an unreachable branch); infinite CHARN after non-convergence; bulk fail-safe keeps CHARN and the viscous stress; CRIT2 precedence and sign; CBETA not set for a NaN wave age; unbounded and unused KB search (removed in C++) | – | [#61](https://github.com/HendrikTolman-NOAA/WW3/pull/61) (merged) |
| | FLD2 | `FLD2_ww3` (W3FLD2 and its WND2SAT; uses the FLD1 helpers) | Reviewed: 6 possible bugs documented in the C++ code and kept (decision pending): iteration only set up for 10 m winds (ZWND used only for the first guess and the bulk stress); SAT unset for TAILTYPE other than 0 and 1 (as FLD1); INFLD only at the first call (as FLD1); A1 not set for a NaN projected wind; Z0 from the guess of u* of the last pass; CHARN and the viscous stress of a rejected solution kept with the bulk stress | – | [#62](https://github.com/HendrikTolman-NOAA/WW3/pull/62) (merged) |

## Not converted

| Group | Option | Description | Status |
|---|---|---|---|
| Input and dissipation | ST3 | WAM cycle 4 (Bidlot et al.) | Not to be converted |
| Nonlinear interactions | NL4 | Two-scale approximation | Not to be converted |
| Linear input | SEED | Seeding of the high-frequency spectrum | Not to be converted |
| Nonlinear interactions | NL5 | Generalized kinetic equation (GKE) | Not decided |
| Bottom | BT8, BT9 | Mud-induced dissipation (Dalrymple and Liu, Ng) | Not decided |
| Bottom scattering | BS1 | Bottom scattering (Ardhuin and Magne) | Not decided |
| Sea ice | IC1–IC5 | Sea-ice dissipation and attenuation | Not decided (which options to convert) |
| | IS1, IS2 | Sea-ice scattering | Not decided |
| Other | REF1 | Shoreline and iceberg reflection | Not decided |
| | IG1 | Infragravity waves | Not decided |
| | UOST | Unresolved obstacles | Not decided |

## Open items

- **WW3 develop PRs** #1663, #1665, #1667, #1669 and #1671: open, waiting for
  the WW3 code managers. The DB1 fix (issue #1678, branch
  `BF-DB1-early-return-outputs`) will be submitted as a PR when fewer fix
  PRs are waiting. Their branches and this branch are synced with
  `develop`, which includes the CI fix below.
- **GNU CI on develop**: fixed by #1673 (merged 2026-12-10), which runs the
  GNU workflows on ubuntu-24.04, because the Spack of spack-stack-1.9.3 does
  not start on the ubuntu-26.04 image of `ubuntu-latest`. This is a stopgap
  until spack-stack is updated; no action for this branch.
- **After the develop PRs are merged**: merge `develop` into this branch,
  keep the C++ wrappers in `w3sln1md.F90` and `w3sdb1md.F90`, move
  `FORTRAN_REF` in the ST2, NL2 and DB1 workflows, and remove
  `.github/reference-fixes/st2/`, `.github/reference-fixes/nl2/` and
  `.github/reference-fixes/db1/`.
- **ST4 and ST6**: converted; the review of their possible bugs (12 for ST4
  with STAB3, 4 for ST6, documented in `ST4_ww3.cpp` and `ST6_ww3.cpp`) is
  left to the ST4 and ST6 developers. Waiting for their feedback. Fixes of
  the Fortran code go to the WW3 `develop` branch (NOAA-EMC/WW3), with the
  matching updates of the C++ conversions on this branch, so that the fixed
  Fortran code is the baseline of the C++ code.
- **Decisions pending**: TR1, FLD1, FLD2 and NLS (see above), and whether to fix the
  discarded depths of namelist ANL2 in `w3gridmd.F90` (READNL) in develop now
  or with WW4.
- **Reviews to do**: NL3 and BT4.

---

© 2026 National Weather Service, National Oceanic and Atmospheric
Administration. WAVEWATCH IV (TM) and WW4 (TM) are trademarks of the National
Weather Service.

The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
identified as GenAI) for code development and refactoring. Whenever GenSI is
used, NWS requires a full human review of code before it is added to its
repositories.
