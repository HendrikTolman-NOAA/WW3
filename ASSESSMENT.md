# Assessment of the C++ conversion of the WAVEWATCH III source terms

Status of the conversion of the WAVEWATCH III (WW3) source term options to
C++ for WAVEWATCH IV (WW4) on the branch `FT-WW3-C++-conversion-for-WW4`, and
of the review of the possible bugs found during the conversion. Options are
those of `model/src/cmake/switches.json`. Bug fixes are submitted to the WW3
`develop` branch (NOAA-EMC/WW3) as well as to this branch.

Last update: 2026-12-16

## Converted to C++

| Group | Option | C++ unit | Bug review | WW3 develop PR | Conversion branch PR |
|---|---|---|---|---|---|
| Linear input | LN1 | `LN1_ww3` | Done: 1 fix (division by zero for USTAR = 0) | [#1663](https://github.com/NOAA-EMC/WW3/pull/1663) (open) | [#5](https://github.com/HendrikTolman-NOAA/WW3/pull/5), [#11](https://github.com/HendrikTolman-NOAA/WW3/pull/11), [#14](https://github.com/HendrikTolman-NOAA/WW3/pull/14), [#49](https://github.com/HendrikTolman-NOAA/WW3/pull/49) (merged) |
| Input and dissipation | ST1 | `ST1_ww3` | Done: clean | – | [#1](https://github.com/HendrikTolman-NOAA/WW3/pull/1), [#7](https://github.com/HendrikTolman-NOAA/WW3/pull/7), [#8](https://github.com/HendrikTolman-NOAA/WW3/pull/8), [#9](https://github.com/HendrikTolman-NOAA/WW3/pull/9), [#10](https://github.com/HendrikTolman-NOAA/WW3/pull/10), [#14](https://github.com/HendrikTolman-NOAA/WW3/pull/14) (merged) |
| | ST2 | `ST2_ww3` | Done: 3 fixes (beta table edges, FPIMIN in W3SPR2, lower limit of IKHW); FPI units are a manual issue | [#1665](https://github.com/NOAA-EMC/WW3/pull/1665), [#1667](https://github.com/NOAA-EMC/WW3/pull/1667), [#1669](https://github.com/NOAA-EMC/WW3/pull/1669) (open) | [#39](https://github.com/HendrikTolman-NOAA/WW3/pull/39), [#51](https://github.com/HendrikTolman-NOAA/WW3/pull/51), [#52](https://github.com/HendrikTolman-NOAA/WW3/pull/52), [#53](https://github.com/HendrikTolman-NOAA/WW3/pull/53), [#54](https://github.com/HendrikTolman-NOAA/WW3/pull/54) (merged) |
| | ST4 with STAB3 | `ST4_ww3`, `ST4_tables_ww3` | Left to the ST4 developers (12 possible bugs documented in the C++ code); e-mail with the list sent to the developers on 2026-12-11, requesting their initial input. STAB3 (gustiness, Abdalla and Cavaleri 2002) is part of W3SIN4 and converted with it (setting `stab3`), with no separate unit; its possible bugs (tail stress and LLWS from the second realization of u*) are among the 12 | – | [#40](https://github.com/HendrikTolman-NOAA/WW3/pull/40), [#41](https://github.com/HendrikTolman-NOAA/WW3/pull/41), [#42](https://github.com/HendrikTolman-NOAA/WW3/pull/42), [#43](https://github.com/HendrikTolman-NOAA/WW3/pull/43), [#44](https://github.com/HendrikTolman-NOAA/WW3/pull/44), [#60](https://github.com/HendrikTolman-NOAA/WW3/pull/60) (merged) |
| | ST6 | `ST6_ww3` | Left to the ST6 developers (4 possible bugs documented in the C++ code); e-mail with the list sent to the developers on 2026-12-11, requesting their initial input | – | [#47](https://github.com/HendrikTolman-NOAA/WW3/pull/47), [#48](https://github.com/HendrikTolman-NOAA/WW3/pull/48) (merged) |
| Nonlinear interactions | NL1 | `NL1_ww3` | Done: clean (DIA). The GQM sub-option (IQTYPE <= 0) stays Fortran and is not linked to the C++ code | – | [#4](https://github.com/HendrikTolman-NOAA/WW3/pull/4), [#12](https://github.com/HendrikTolman-NOAA/WW3/pull/12), [#13](https://github.com/HendrikTolman-NOAA/WW3/pull/13), [#14](https://github.com/HendrikTolman-NOAA/WW3/pull/14) (merged) |
| | NL2 | `NL2_ww3`, `xnl4v5/` | Done: 2 fixes in the Xnl library (one value of g, one straight-locus threshold); SK_MAX is not a bug. Options not used by WW3 (by design), error handling and the host interface are left for WW4 | [#1671](https://github.com/NOAA-EMC/WW3/pull/1671) (open) | [#21](https://github.com/HendrikTolman-NOAA/WW3/pull/21), [#22](https://github.com/HendrikTolman-NOAA/WW3/pull/22), [#23](https://github.com/HendrikTolman-NOAA/WW3/pull/23), [#24](https://github.com/HendrikTolman-NOAA/WW3/pull/24), [#25](https://github.com/HendrikTolman-NOAA/WW3/pull/25), [#26](https://github.com/HendrikTolman-NOAA/WW3/pull/26), [#27](https://github.com/HendrikTolman-NOAA/WW3/pull/27), [#28](https://github.com/HendrikTolman-NOAA/WW3/pull/28), [#29](https://github.com/HendrikTolman-NOAA/WW3/pull/29), [#30](https://github.com/HendrikTolman-NOAA/WW3/pull/30), [#31](https://github.com/HendrikTolman-NOAA/WW3/pull/31), [#32](https://github.com/HendrikTolman-NOAA/WW3/pull/32), [#33](https://github.com/HendrikTolman-NOAA/WW3/pull/33), [#34](https://github.com/HendrikTolman-NOAA/WW3/pull/34), [#35](https://github.com/HendrikTolman-NOAA/WW3/pull/35), [#57](https://github.com/HendrikTolman-NOAA/WW3/pull/57) (merged) |
| | NL3 | `NL3_ww3` | Done: 3 fixes (NKD = 1300 of W3GDATMD used by INSNL3 with ST4, fixed together with NLS, changes the results of ww3_ts1 ST4_GMD; conversion of the source term to action over the frequency range of the last quadruplet only; EXPND2 called with the same array as input and output). The dependence of the results on the vectorization by the compiler is documented | Issue [#1684](https://github.com/NOAA-EMC/WW3/issues/1684); PR not yet submitted (branch `BF-NL3-NLS-ST4-NKD`). Issue [#1685](https://github.com/NOAA-EMC/WW3/issues/1685); PR not yet submitted (branch `BF-NL3-range-and-expnd2`) | [#36](https://github.com/HendrikTolman-NOAA/WW3/pull/36), [#38](https://github.com/HendrikTolman-NOAA/WW3/pull/38), [#70](https://github.com/HendrikTolman-NOAA/WW3/pull/70), [#71](https://github.com/HendrikTolman-NOAA/WW3/pull/71) (merged) |
| | NLS | `NLS_ww3` (W3SNLS and INSNLS) | Done: 3 fixes (NKD = 1300 of W3GDATMD used by INSNLS with ST4, fixed together with NL3; offset angles with the stable half-angle form instead of ACOS, which gave NaN for a34 below about 0.02; error for a34 = 0, which gives MC = 0). PSPC(:,0) is set in EXPAND (was read but not set; no change of results). The discarded interactions of the first frequency for IFRMIN = 1 are intended (no energy below the first frequency). No regression test uses NLS (variants with NLS are used in CI) | Issue [#1684](https://github.com/NOAA-EMC/WW3/issues/1684); PR not yet submitted (branch `BF-NL3-NLS-ST4-NKD`). Issue [#1686](https://github.com/NOAA-EMC/WW3/issues/1686); PR not yet submitted (branch `BF-NLS-angles-and-expand`) | [#63](https://github.com/HendrikTolman-NOAA/WW3/pull/63), [#70](https://github.com/HendrikTolman-NOAA/WW3/pull/70), [#72](https://github.com/HendrikTolman-NOAA/WW3/pull/72) (merged) |
| Bottom friction | BT1 | `BT1_ww3` | Done: clean | – | [#15](https://github.com/HendrikTolman-NOAA/WW3/pull/15) (merged) |
| | BT4 | `BT4_ww3` | Reviewed: 4 possible bugs sent to the developers as questions: the momentum flux TAUBBL uses ECOS(IS) and ESIN(IS) instead of ECOS(ITH) and ESIN(ITH), so that only the first frequency band contributes; in W3SRCE TAUBBL is not integrated over the time steps but is divided by DTG; width of the erf table of the sub-grid ripple model (2**(1/2) = 1); sign of DPSI in PSIN2 versus PROBA2. WSUB unused | – | [#19](https://github.com/HendrikTolman-NOAA/WW3/pull/19), [#20](https://github.com/HendrikTolman-NOAA/WW3/pull/20) (merged) |
| Depth-induced breaking | DB1 | `DB1_ww3` | Done: 1 fix (S, D and LBREAK set to 0, 0 and false for EMEAN = 0, where the early return left them unset) | Issue [#1678](https://github.com/NOAA-EMC/WW3/issues/1678); PR not yet submitted (branch `BF-DB1-early-return-outputs`) | [#16](https://github.com/HendrikTolman-NOAA/WW3/pull/16), [#65](https://github.com/HendrikTolman-NOAA/WW3/pull/65) (merged) |
| | DB2 | `DB2_ww3` | Done (C++ only, not called in WW3): sign corrected (D_db < 0, LBREAK set), zero outputs for EMEAN = 0 as for DB1; the unused FAK of W3SDB1 (IWB = 2) is kept as a comment with its possible intent (Janssen and Battjes, 2007); the factor 3 of Thornton and Guza (1983) is part of SDBC1 | n/a | [#17](https://github.com/HendrikTolman-NOAA/WW3/pull/17), [#66](https://github.com/HendrikTolman-NOAA/WW3/pull/66) (merged) |
| | | – (WW3 develop only) | Dead code in WW3 develop: see submitted issue. | Issue [#1679](https://github.com/NOAA-EMC/WW3/issues/1679) | – |
| Triad interactions | TR1 | `TR1_ww3` | Done: 2 fixes (`SA(NTH,100)` sized from the grid, Fortran only; S and D set to zero for a zero spectrum and for the highest band, also in the C++ code) | Issue [#1683](https://github.com/NOAA-EMC/WW3/issues/1683); PR not yet submitted (branch `BF-TR1-array-size-and-outputs`) | [#18](https://github.com/HendrikTolman-NOAA/WW3/pull/18), [#68](https://github.com/HendrikTolman-NOAA/WW3/pull/68) (merged) |
| | | `TR1_ww3` | Hard-wired parameters: all LTA parameters are set in the code (`PTRIAD`), with no namelist, and alpha and the frequency limit differ from the manual | Issue [#1682](https://github.com/NOAA-EMC/WW3/issues/1682): submitting the issue is the outreach to the WW3 community; waiting for the developers' assessment | Will become user-defined in WW4 legacy impl. |
| Stresses | FLX1–FLX5 | `FLX1_ww3` – `FLX5_ww3` | Done: clean | – | [#45](https://github.com/HendrikTolman-NOAA/WW3/pull/45), [#46](https://github.com/HendrikTolman-NOAA/WW3/pull/46), [#55](https://github.com/HendrikTolman-NOAA/WW3/pull/55) (merged) |
| Stability correction | STAB2 | `STAB2_ww3` (wrapper `w3stab2md.F90`) | Done: clean | – | [#59](https://github.com/HendrikTolman-NOAA/WW3/pull/59) (merged) |
| Stress diagnostics | FLD1 | `FLD1_ww3` (W3FLD1 and the helpers APPENDTAIL, SIG2WN, WND2Z0M and WND2SAT, also used by FLD2) | Reviewed: 9 possible bugs documented in the C++ code and kept (decision pending): no iteration limit in SIG2WN; SAT unset for TAILTYPE other than 0 and 1 (the Fortran result then depends on memory); INFLD only at the first call (multi-grid); order of the convergence tests (and an unreachable branch); infinite CHARN after non-convergence; bulk fail-safe keeps CHARN and the viscous stress; CRIT2 precedence and sign; CBETA not set for a NaN wave age; unbounded and unused KB search (removed in C++) | – | [#61](https://github.com/HendrikTolman-NOAA/WW3/pull/61) (merged) |
| | FLD2 | `FLD2_ww3` (W3FLD2 and its WND2SAT; uses the FLD1 helpers) | Reviewed: 6 possible bugs documented in the C++ code and kept (decision pending): iteration only set up for 10 m winds (ZWND used only for the first guess and the bulk stress); SAT unset for TAILTYPE other than 0 and 1 (as FLD1); INFLD only at the first call (as FLD1); A1 not set for a NaN projected wind; Z0 from the guess of u* of the last pass; CHARN and the viscous stress of a rejected solution kept with the bulk stress | – | [#62](https://github.com/HendrikTolman-NOAA/WW3/pull/62) (merged) |
| Sea ice | IC4 | `IC4_ww3` (all 10 methods and the default) | Reviewed: 5 possible bugs documented in the C++ code and kept; shared with the IC4 developers on 2026-12-16 for their assessment: method 9 gives infinite or NaN k_i for zero ice thickness with n < 2, and dissipation for zero thickness with n = 2; method 6 gives k_i = 0 at and above the last nonzero IC4FC (the large last value is documented but not checked), and IC4KI(3) is required but not used if IC4FC(3) = 0; method 10 is discontinuous at T = 20 s; an unknown IC4METHOD silently gives k_i = ICEP1 (as IC1), and ww3_grid does not check it; the documentation says that nothing is computed for a zero ice parameter 1 (not true) and gives up to 10 steps for method 6 (the code allows 16). The dependence of the results on the vectorization by the compiler is documented | – | [#77](https://github.com/HendrikTolman-NOAA/WW3/pull/77) (merged) |

The last column lists all merged PRs of the conversion branch for each option. [#1](https://github.com/HendrikTolman-NOAA/WW3/pull/1) also set up the hybrid Fortran and C++ build, and [#14](https://github.com/HendrikTolman-NOAA/WW3/pull/14) (documentation in the .cpp) covers LN1, ST1 and NL1. PRs that apply to all options: [#2](https://github.com/HendrikTolman-NOAA/WW3/pull/2) and [#3](https://github.com/HendrikTolman-NOAA/WW3/pull/3) (C++ compiler and ABI in the GNU and Intel workflows), [#37](https://github.com/HendrikTolman-NOAA/WW3/pull/37) (documentation pattern: light .h, detailed .cpp), [#50](https://github.com/HendrikTolman-NOAA/WW3/pull/50) (`#pragma once` in the C++ headers), and [#58](https://github.com/HendrikTolman-NOAA/WW3/pull/58), [#64](https://github.com/HendrikTolman-NOAA/WW3/pull/64) and [#67](https://github.com/HendrikTolman-NOAA/WW3/pull/67) (`ASSESSMENT.md`).

## Not converted

| Group | Option | Description | Status |
|---|---|---|---|
| Linear input | SEED | Seeding of the high-frequency spectrum | Not to be converted |
| Input and dissipation | ST3 | WAM cycle 4 (Bidlot et al.) | Not to be converted |
| Nonlinear interactions | NL4 | Two-scale approximation | Not to be converted |
| Sea ice | IC1, IC2, IC3, IC5 | Sea-ice dissipation and attenuation | Not to be converted |
| Nonlinear interactions | NL5 | Generalized kinetic equation (GKE) | Not decided |
| Bottom | BT8, BT9 | Mud-induced dissipation (Dalrymple and Liu, Ng) | Not decided |
| Bottom scattering | BS1 | Bottom scattering (Ardhuin and Magne) | Not decided. A conversion was started but not committed: W3SBS1 uses MATMUL of the gfortran runtime library, whose summation order for `MATMUL(TRANSPOSE(V), x)` could not be reproduced bit for bit in C++ (it differs from a sequential loop, with or without FMA), and INSBS1 uses the eigenvalue routine DIAGONALIZE of W3SERVMD |
| Sea ice | IS1, IS2 | Sea-ice scattering | Not decided |
| Other | REF1 | Shoreline and iceberg reflection | Not decided |
| | IG1 | Infragravity waves | Not decided |
| | UOST | Unresolved obstacles | Not decided |

## Open items

- **WW3 develop PRs** [#1663](https://github.com/NOAA-EMC/WW3/pull/1663), [#1665](https://github.com/NOAA-EMC/WW3/pull/1665), [#1667](https://github.com/NOAA-EMC/WW3/pull/1667), [#1669](https://github.com/NOAA-EMC/WW3/pull/1669) and [#1671](https://github.com/NOAA-EMC/WW3/pull/1671): open, waiting for
  the WW3 code managers. The DB1 fix (issue [#1678](https://github.com/NOAA-EMC/WW3/issues/1678), branch
  `BF-DB1-early-return-outputs`) and the TR1 fix (issue [#1683](https://github.com/NOAA-EMC/WW3/issues/1683), branch
  `BF-TR1-array-size-and-outputs`) and the NL3/NLS fix (issue
  [#1684](https://github.com/NOAA-EMC/WW3/issues/1684), branch `BF-NL3-NLS-ST4-NKD`) and the other NL3 fixes
  (issue [#1685](https://github.com/NOAA-EMC/WW3/issues/1685), branch `BF-NL3-range-and-expnd2`) and the other
  NLS fixes (issue [#1686](https://github.com/NOAA-EMC/WW3/issues/1686), branch `BF-NLS-angles-and-expand`) will
  be submitted as PRs when fewer fix PRs are waiting. Their branches and this branch are synced with
  `develop`, which includes the CI fix below.
- **GNU CI on develop**: fixed by [#1673](https://github.com/NOAA-EMC/WW3/pull/1673) (merged 2026-12-10), which runs the
  GNU workflows on ubuntu-24.04, because the Spack of spack-stack-1.9.3 does
  not start on the ubuntu-26.04 image of `ubuntu-latest`. This is a stopgap
  until spack-stack is updated; no action for this branch.
- **After the develop PRs are merged**: merge `develop` into this branch,
  keep the C++ wrappers in `w3sln1md.F90`, `w3sdb1md.F90`, `w3str1md.F90`,
  `w3snl3md.F90` and `w3snlsmd.F90`, move `FORTRAN_REF` in the ST2, NL2,
  DB1, TR1, NL3 and NLS workflows, and remove the corresponding
  directories in `.github/reference-fixes/` (`st2/`, `nl2/`, `db1/`,
  `tr1/`, `nl3/` and `nls/`).
- **ST4 and ST6**: converted; the review of their possible bugs (12 for ST4
  with STAB3, 4 for ST6, documented in `ST4_ww3.cpp` and `ST6_ww3.cpp`) is
  left to the ST4 and ST6 developers. Waiting for their feedback. Fixes of
  the Fortran code go to the WW3 `develop` branch (NOAA-EMC/WW3), with the
  matching updates of the C++ conversions on this branch, so that the fixed
  Fortran code is the baseline of the C++ code.
- **TR1**: the hard-wired parameters were submitted as issue
  [#1682](https://github.com/NOAA-EMC/WW3/issues/1682), which is the outreach to the WW3 community;
  waiting for the developers' assessment.
- **Decisions pending**: FLD1 and FLD2 (see above), and whether to fix the
  discarded depths of namelist ANL2 in `w3gridmd.F90` (READNL) in develop now
  or with WW4.
- **IC4**: 5 possible bugs shared with the IC4 developers on 2026-12-16;
  waiting for their assessment before issues are opened.
- **BT4**: 4 possible bugs sent to the developers as questions; waiting
  for their feedback before issues are opened.

---

© 2026 National Weather Service, National Oceanic and Atmospheric
Administration. WAVEWATCH IV (TM) and WW4 (TM) are trademarks of the National
Weather Service.

The National Weather Service (NWS) often uses Generative SI (GenSI, formerly
identified as GenAI) for code development and refactoring. Whenever GenSI is
used, NWS requires a full human review of code before it is added to its
repositories.
