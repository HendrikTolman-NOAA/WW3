!> @file
!> @brief Observation-based wind input and dissipation after Donelan et al (2006),
!>  and Babanin et al. (2010).
!>
!> @author S. Zieger
!> @author Q. Liu
!> @date   02-Jan-2025
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /

!> @brief Observation-based wind input and dissipation after Donelan et al (2006),
!>  and Babanin et al. (2010).
!>
!> @details Parameterisation is based on the field
!>  data from Lake George, Australia. Initial implementation of input
!>  and dissipation is based on work from Tsagareli et al. (2010) and
!>  Rogers et al. (2012). Parameterisation extended and account for
!>  negative input due to opposing winds (see Donelan et al, 2006) and
!>  the vector version of the stress computation.
!>
!> @author S. Zieger
!> @author Q. Liu
!> @date   02-Jan-2025
!>
MODULE W3SRC6MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
  !/                  |           S. Zieger               |
  !/                  |           Q. Liu                  |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         02-Dec-2024 |
  !/                  +-----------------------------------+
  !/
  !/    29-May-2009 : Origination (w3srcxmd.ftn)          ( version 3.14 )
  !/    10-Feb-2011 : Implementation of source terms      ( version 4.04 )
  !/                                                         (S. Zieger)
  !/    26-Jun-2017 : Recalibration of ST6                ( verison 6.06 )
  !/                                                         (Q. Liu   )
  !/    02-Jan-2025 : Add Charnock parameter and consider ( verison 7.14 )
  !/                  DAIR variable                          (S. Zieger)
  !/    07-Dec-2026 : W3SPR6, W3SDS6 in C++ (ST6_ww3.cpp)  ( version X.XX )
  !/    07-Dec-2026 : W3SIN6 in C++ (ST6_ww3.cpp)          ( version X.XX )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !      Observation-based wind input and dissipation after Donelan et al (2006),
  !      and Babanin et al. (2010). Parameterisation is based on the field
  !      data from Lake George, Australia. Initial implementation of input
  !      and dissipation is based on work from Tsagareli et al. (2010) and
  !      Rogers et al. (2012). Parameterisation extended and account for
  !      negative input due to opposing winds (see Donelan et al, 2006) and
  !      the vector version of the stress computation.
  !
  !      References:
  !       Babanin   et al. 2010: JPO   40(4)  667- 683
  !       Donelan   et al. 2006: JPO   36(8) 1672-1689
  !       Tsagareli et al. 2010: JPO   40(4)  656- 666
  !       Rogers    et al. 2012: JTECH 29(9) 1329-1346
  !
  !  2. Variables and types :
  !
  !      Not applicable.
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SPR6    Subr. Public   Integral parameter calculation following !/ST1.
  !      W3SIN6    Subr. Public   Observation-based wind input.
  !      W3SDS6    Subr. Public   Observation-based dissipation.
  !      ST6_GRID_SET Subr. Public Settings and constants for C++.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !      STRACE    Subr. W3SERVMD Subroutine tracing.
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     - The computations of W3SPR6, W3SIN6 and W3SDS6 are done in C++
  !       (W3SPR6_CPP, W3SIN6_CPP, W3SDS6_CPP, ST6_ww3.cpp, declared in
  !       ST6_ww3.h) since 07-Dec-2026 (with W3SWL6 of W3SWLDMD). The
  !       private routines LFACTOR, TAU_WAVE_ATMOS, IRANGE, RRANGE and
  !       TAUWINDS and the SAVE arrays of W3SIN6 (IKN, MK10Hz, IK10Hz,
  !       SIG10Hz, DSII10Hz) are removed; the 10 Hz grid is computed in
  !       each call. The settings and constants are passed in ST6_GRID
  !       (ST6_GRID_SET, also used by W3SWLDMD). The possible bugs that
  !       are kept are documented in ST6_ww3.cpp.
  !
  !  6. Switches :
  !
  !      !/S   Enable subroutine tracing.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  PUBLIC  ::  W3SPR6, W3SIN6, W3SDS6, ST6_GRID, ST6_GRID_SET
  PRIVATE ::  ST6_MEAN, ST6_WIND, ST6_SIN_OUT
  !
  !  Dimensions, settings and constants for the C++ computations of W3SPR6,
  !  W3SIN6, W3SDS6 and W3SWL6 (structure St6Grid in ST6_ww3.h)
  !
  TYPE, BIND(C) :: ST6_GRID
    INTEGER(C_INT) :: NK, NTH, NSPEC, SDS6P1, SDS6P2, SDS6ET, SWL6CSTB1, &
         SIN6FLCAP
    REAL(C_FLOAT)  :: DTH, XFR, FTE, FTF, FTWN, SDS6A1, SDS6A2, SWL6B1, &
         TPI, TPIINV, GRAV, DWAT, SIN6A0, SIN6WS, SIN6CHKMIN,          &
         SIN6CHKINF, SIN6CHKCAP, SIN6CHKSIG
  END TYPE ST6_GRID
  !
  TYPE, BIND(C) :: ST6_MEAN
    REAL(C_FLOAT)  :: EMEAN, FMEAN, WNMEAN, AMAX, FP
  END TYPE ST6_MEAN
  !
  !  Wind input and results of W3SIN6 (structures St6Wind and St6WindOutput
  !  in ST6_ww3.h); NOCONV and the following stresses are the status of
  !  the iteration of the reduction factor for the warning of W3SIN6
  !
  TYPE, BIND(C) :: ST6_WIND
    REAL(C_FLOAT)  :: UABS, USTAR, USDIR, DAIR
  END TYPE ST6_WIND
  !
  TYPE, BIND(C) :: ST6_SIN_OUT
    INTEGER(C_INT) :: NOCONV
    REAL(C_FLOAT)  :: TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN, TAU, TAU_TOT, &
         ERR, TAUVX, TAUVY, TAU_NND
  END TYPE ST6_SIN_OUT
  !
CONTAINS
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Calculate mean wave parameters.
  !>
  !> @details See source term routines.
  !>
  !> @param[inout] A        Action as a function of direction and wavenumber.
  !> @param[inout] CG       Group velocities.
  !> @param[inout] WN       Wavenumbers.
  !> @param[inout] EMEAN    Mean wave energy.
  !> @param[inout] FMEAN    Mean wave frequency.
  !> @param[inout] WNMEAN   Mean wavenumber.
  !> @param[inout] AMAX     Maximum action density in spectrum.
  !> @param[inout] FP       Peak frequency (rad).
  !>
  !> @author S. Zieger
  !> @date   11-Feb-2011
  !>
  SUBROUTINE W3SPR6 (A, CG, WN, EMEAN, FMEAN, WNMEAN, AMAX, FP)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
    !/                  |           S. Zieger               |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         11-Feb-2011 |
    !/                  +-----------------------------------+
    !/
    !/    08-Oct-2007 : Origination.                        ( version 3.13 )
    !/    11-Feb-2011 : Implementation based on W3SPR1      ( version 4.04 )
    !/                                                        (S. Zieger)
    !/    07-Dec-2026 : Computation in C++ (ST6_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !      Calculate mean wave parameters.
    !
    !  2. Method :
    !      See source term routines.
    !
    !  3. Parameters :
    !
    !      Parameter list
    !     ----------------------------------------------------------------
    !      A      R.A. I  Action as a function of direction and wavenumber
    !      CG     R.A. I  Group velocities
    !      WN     R.A. I  Wavenumbers
    !      EMEAN  REAL O  Mean wave energy
    !      FMEAN  REAL O  Mean wave frequency
    !      WNMEAN REAL O  Mean wavenumber
    !      AMAX   REAL O  Maximum action density in spectrum
    !      FP     REAL O  Peak frequency (rad)
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SPR6_CPP Func. C++     Computation (ST6_ww3.cpp).
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !       None.
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SPR6_CPP, ST6_ww3.cpp) since 07-Dec-2026.
    !
    !  8. Structure :
    !
    !      See source code.
    !
    !  9. Switches :
    !
    !      !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD,  ONLY: NK, NTH, SIG, DDEN, DSII
    USE W3ODATMD,  ONLY: NDSE
    USE W3SERVMD,  ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SPR6_CPP ( A, CG, WN, GRID, SIG, DDEN, DSII, MEAN )   &
           BIND(C, NAME='w3spr6_cpp')
        IMPORT :: C_INT, C_FLOAT, ST6_GRID, ST6_MEAN
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), WN(*), SIG(*),   &
             DDEN(*), DSII(*)
        TYPE(ST6_GRID), INTENT(IN)     :: GRID
        TYPE(ST6_MEAN), INTENT(OUT)    :: MEAN
        INTEGER(C_INT)                 :: W3SPR6_CPP
      END FUNCTION W3SPR6_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK)
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX, FP
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    TYPE(ST6_GRID)          :: GRID
    TYPE(ST6_MEAN)          :: MEAN
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SPR6')
#endif
    !
    ! Mean parameters and peak frequency in C++ (former code of this
    ! routine)
    !
    CALL ST6_GRID_SET ( GRID )
    IF ( W3SPR6_CPP ( A, CG, WN, GRID, SIG(1:NK), DDEN, DSII(1:NK),    &
         MEAN ) .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    EMEAN  = MEAN%EMEAN
    FMEAN  = MEAN%FMEAN
    WNMEAN = MEAN%WNMEAN
    AMAX   = MEAN%AMAX
    FP     = MEAN%FP
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SPR6 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST6_ww3.cpp)'/)
    !/
    !/ End of W3SPR6 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SPR6
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Observation-based source term for wind input.
  !>
  !> @details After Donelan, Babanin, Young and Banner (Donelan et al ,2006)
  !>  following the implementation by Rogers et al. (2012).
  !>
  !>      References:
  !>        Donelan et al. 2006: JPO 36(8) 1672-1689.
  !>        Rogers  et al. 2012: JTECH 29(9) 1329-1346
  !>
  !>
  !> @param[in]  A        Action density spectrum
  !> @param[in]  CG       Group velocities.
  !> @param[in]  WN2      Wavenumbers.
  !> @param[in]  UABS     Wind speed at 10 m above sea level (U10).
  !> @param[in]  USTAR    Friction velocity.
  !> @param[in]  USDIR    Direction of USTAR.
  !> @param[in]  CD       Drag coefficient.
  !> @param[in]  DAIR     Air density.
  !> @param[out] TAUWX    Component of the wave-supported stress.
  !> @param[out] TAUWY    Component of the wave-supported stress.
  !> @param[out] TAUWNX   Component of the negative part of the stress.
  !> @param[out] TAUWNY   Component of the negative part of the stress.
  !> @param[out] CHARN    Charnck parameter (sea-state dependent).
  !> @param[out] S        Source term.
  !> @param[out] D        Diagonal term of derivative.
  !>
  !> @author S. Zieger
  !> @author Q. Liu
  !> @date   07-Dec-2026
  !>
  SUBROUTINE W3SIN6 (A, CG, WN2, UABS, USTAR, USDIR, CD, DAIR, &
       TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN, S, D )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
    !/                  |           S. Zieger               |
    !/                  |           Q. Liu                  |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         13-Aug-2021 |
    !/                  +-----------------------------------+
    !/
    !/    20-Dec-2010 : Origination.                        ( version 4.04 )
    !/                                                        (S. Zieger)
    !/
    !/    26-Jun-2018 : UPROXY Update & UABS                ( version 6.06 )
    !/                                                        (Q. Liu)
    !/    02-Jan-2025 : Consider DAIR a variable            ( version 7.14 )
    !/    07-Dec-2026 : Computation in C++ (ST6_ww3.cpp)    ( version X.XX )
    !/
    !  1. Purpose :
    !
    !      Observation-based source term for wind input after Donelan, Babanin,
    !      Young and Banner (Donelan et al ,2006) following the implementation
    !      by Rogers et al. (2012).
    !
    !      References:
    !       Donelan et al. 2006: JPO 36(8) 1672-1689.
    !       Rogers  et al. 2012: JTECH 29(9) 1329-1346
    !
    !  2. Method :
    !
    !      Sin = B * E
    !
    !  3. Parameters :
    !
    !      Parameter list
    !     ----------------------------------------------------------------
    !      A¹       R.A. I  Action density spectrum
    !      CG       R.A. I  Group velocities
    !      WN2¹     R.A. I  Wavenumbers
    !      UABS     Real I  Wind speed at 10 m above sea level (U10)
    !      USTAR    Real I  Friction velocity
    !      USDIR    Real I  Direction of USTAR
    !      CD       Real I  Drag coefficient
    !      DAIR     Real I  Air density
    !      S¹       R.A. O  Source term
    !      D¹       R.A. O  Diagonal term of derivative
    !      TAUWX-Y  Real O  Component of the wave-supported stress
    !      TAUNWX-Y Real O  Component of the negative part of the stress
    !      CHARN    Real O  Charnock parameter
    !      ¹ Stored as 1-D array with dimension NTH*NK (column by column).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SIN6_CPP Func. C++     Computation (ST6_ww3.cpp).
    !      STME21    Subr. W3TIMEMD Time string of the warning.
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !      A warning is issued to NDST using format 280 if the iteration
    !      of the reduction factor (former LFACTOR) reaches the upper
    !      iteration limit. In this case the last approximation is used.
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SIN6_CPP, ST6_ww3.cpp) since 07-Dec-2026,
    !       with the former routines LFACTOR, TAU_WAVE_ATMOS and TAUWINDS;
    !       the T6 test output is removed. The possible bugs that are
    !       kept are documented in ST6_ww3.cpp.
    !
    !  8. Structure :
    !
    !      See source code.
    !
    !  9. Switches :
    !
    !      !/S   Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD,  ONLY: NK, NSPEC, SIG2, DDEN2, ECOS, ESIN
    USE W3ODATMD,  ONLY: NDSE, NDST
    USE W3TIMEMD,  ONLY: STME21
    USE W3WDATMD,  ONLY: TIME
    USE W3SERVMD,  ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD,  ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SIN6_CPP ( A, CG, WN2, GRID, WIND, SIG2, DDEN2, ECOS,  &
           ESIN, S, D, OUT ) BIND(C, NAME='w3sin6_cpp')
        IMPORT :: C_INT, C_FLOAT, ST6_GRID, ST6_WIND, ST6_SIN_OUT
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), WN2(*), SIG2(*), &
             DDEN2(*), ECOS(*), ESIN(*)
        TYPE(ST6_GRID), INTENT(IN)     :: GRID
        TYPE(ST6_WIND), INTENT(IN)     :: WIND
        REAL(C_FLOAT), INTENT(OUT)     :: S(*), D(*)
        TYPE(ST6_SIN_OUT), INTENT(OUT) :: OUT
        INTEGER(C_INT)                 :: W3SIN6_CPP
      END FUNCTION W3SIN6_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    REAL, INTENT(IN)       :: A (NSPEC), CG(NK), WN2(NSPEC)
    REAL, INTENT(IN)       :: UABS, USTAR, USDIR, CD, DAIR
    REAL, INTENT(OUT)      :: TAUWX, TAUWY, TAUNWX, TAUNWY, CHARN
    REAL, INTENT(OUT)      :: S(NSPEC), D(NSPEC)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
#ifdef W3_S
    INTEGER, SAVE          :: IENT = 0
#endif
    TYPE(ST6_GRID)         :: GRID
    TYPE(ST6_WIND)         :: WIND
    TYPE(ST6_SIN_OUT)      :: OUT
    CHARACTER(LEN=23)      :: IDTIME
    !/ ------------------------------------------------------------------- /
#ifdef W3_S
    CALL STRACE (IENT, 'W3SIN6')
#endif
    !
    ! Wind input in C++ (former code of this routine and of LFACTOR and
    ! TAU_WAVE_ATMOS); CD is not used
    !
    CALL ST6_GRID_SET ( GRID )
    WIND%UABS  = UABS
    WIND%USTAR = USTAR
    WIND%USDIR = USDIR
    WIND%DAIR  = DAIR
    IF ( W3SIN6_CPP ( A, CG, WN2, GRID, WIND, SIG2, DDEN2,             &
         ECOS(1:NSPEC), ESIN(1:NSPEC), S, D, OUT ) .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    TAUWX  = OUT%TAUWX
    TAUWY  = OUT%TAUWY
    TAUNWX = OUT%TAUNWX
    TAUNWY = OUT%TAUNWY
    CHARN  = OUT%CHARN
    !
    ! Warning of LFACTOR for the iteration limit
    !
    IF ( OUT%NOCONV .NE. 0 ) THEN
      CALL STME21 ( TIME , IDTIME )
      WRITE (NDST,280) IDTIME(1:19), UABS, OUT%TAU, OUT%TAU_TOT,       &
           OUT%ERR, OUT%TAUWX, OUT%TAUWY, OUT%TAUVX, OUT%TAUVY,      &
           OUT%TAU_NND
    END IF
    !
    RETURN
    !
    ! Formats
    !
280 FORMAT (' WARNING LFACTOR (TIME,U10,TAU,TAU_TOT,ERR,TAUW_XY,'  &
         'TAUV_XY,TAU_SCALAR): ',A,F6.1,2F7.4,E10.3,4F7.4,F7.3  )
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SIN6 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST6_ww3.cpp)'/)
    !/
    !/ End of W3SIN6 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SIN6
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Observation-based source term for dissipation.
  !>
  !> @details After Babanin et al. (2010) following the implementation by
  !>  Rogers et al. (2012). The dissipation function Sds accommodates an
  !>  inherent breaking term T1 and an additional cumulative term T2 at
  !>  all frequencies above the peak. The forced dissipation term T2 is
  !>  an integral that grows toward higher frequencies and dominates at
  !>  smaller scales (Babanin et al. 2010).
  !>
  !>  References:
  !>    Babanin et al. 2010: JPO 40(4), 667-683
  !>    Rogers  et al. 2012: JTECH 29(9) 1329-1346
  !>
  !> @param[in]  A   Action density spectrum.
  !> @param[in]  CG  Group velocities.
  !> @param[in]  WN  Wavenumbers.
  !> @param[out] S   Source term (1-D version).
  !> @param[out] D   Diagonal term of derivative.
  !>
  !> @author S. Zieger
  !> @author Q. Liu
  !> @date   26-Jun-2018
  !>
  SUBROUTINE W3SDS6 (A, CG, WN, S, D)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           S. Zieger               |
    !/                  |           Q. Liu                  |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         26-Jun-2018 |
    !/                  +-----------------------------------+
    !/
    !/    23-Jun-2010 : Origination.                        ( version 4.04 )
    !/                                                        (S. Zieger)
    !/    26-Jun-2018 : Revise the width of the last bin    ( version 6.06 )
    !/                                                        (Q. Liu)
    !/    07-Dec-2026 : Computation in C++ (ST6_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !      Observation-based source term for dissipation after Babanin et al.
    !      (2010) following the implementation by Rogers et al. (2012). The
    !      dissipation function Sds accommodates an inherent breaking term T1
    !      and an additional cumulative term T2 at all frequencies above the
    !      peak. The forced dissipation term T2 is an integral that grows
    !      toward higher frequencies and dominates at smaller scales
    !      (Babanin et al. 2010).
    !
    !      References:
    !       Babanin et al. 2010: JPO 40(4), 667-683
    !       Rogers  et al. 2012: JTECH 29(9) 1329-1346
    !
    !  2. Method :
    !
    !      Sds = (T1 + T2) * E
    !
    !  3. Parameters :
    !
    !      Parameter list
    !     ----------------------------------------------------------------
    !      A¹      R.A. I  Action density spectrum
    !      CG      R.A. I  Group velocities
    !      WN      R.A. I  Wavenumbers
    !      S¹      R.A. O  Source term (1-D version)
    !      D¹      R.A. O  Diagonal term of derivative
    !      ¹ Stored as 1-D array with dimension NTH*NK (column by column).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SDS6_CPP Func. C++     Computation (ST6_ww3.cpp).
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !      None.
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SDS6_CPP, ST6_ww3.cpp) since 07-Dec-2026;
    !       the T6 test output is removed. The possible bugs that are
    !       kept are documented in ST6_ww3.cpp.
    !
    !  8. Structure :
    !
    !      See source code.
    !
    !  9. Switches :
    !
    !      !/S   Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD,  ONLY: NK, NSPEC, DSII, SIG2
    USE W3ODATMD,  ONLY: NDSE
    USE W3SERVMD,  ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD,  ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SDS6_CPP ( A, CG, WN, GRID, SIG2, DSII, S, D )        &
           BIND(C, NAME='w3sds6_cpp')
        IMPORT :: C_INT, C_FLOAT, ST6_GRID
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), WN(*), SIG2(*),  &
             DSII(*)
        TYPE(ST6_GRID), INTENT(IN)     :: GRID
        REAL(C_FLOAT), INTENT(OUT)     :: S(*), D(*)
        INTEGER(C_INT)                 :: W3SDS6_CPP
      END FUNCTION W3SDS6_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)  :: A(NSPEC), CG(NK), WN(NK)
    REAL, INTENT(OUT) :: S(NSPEC), D(NSPEC)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE     :: IENT = 0
#endif
    TYPE(ST6_GRID)    :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SDS6')
#endif
    !
    ! Dissipation in C++ (former code of this routine)
    !
    CALL ST6_GRID_SET ( GRID )
    IF ( W3SDS6_CPP ( A, CG, WN, GRID, SIG2, DSII(1:NK), S, D )        &
         .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SDS6 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST6_ww3.cpp)'/)
    !/
    !/ End of W3SDS6 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SDS6
  !/ ------------------------------------------------------------------- /
  !/

  !/ End of module W3SRC6MD -------------------------------------------- /
  !/
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Settings and constants for the C++ computations of W3SPR6,
  !>  W3SIN6, W3SDS6 and W3SWL6.
  !>
  !> @param[out] GRID  Settings and constants (St6Grid in ST6_ww3.h).
  !>
  !> @author H. L. Tolman  @date 07-Dec-2026
  !>
  SUBROUTINE ST6_GRID_SET ( GRID )
    !/
    !/    07-Dec-2026 : Origination.                        ( version X.XX )
    !/    07-Dec-2026 : Settings of W3SIN6.                 ( version X.XX )
    !/
    USE CONSTANTS, ONLY: TPI, TPIINV, GRAV, DWAT
    USE W3GDATMD,  ONLY: NK, NTH, NSPEC, DTH, XFR, FTE, FTF, FTWN,     &
         SDS6A1, SDS6A2, SDS6P1, SDS6P2, SDS6ET,        &
         SWL6B1, SWL6CSTB1, SIN6A0, SIN6WS, SIN6CHKMIN, &
         SIN6CHKINF, SIN6CHKCAP, SIN6CHKSIG, SIN6FLCAP
    !/
    IMPLICIT NONE
    !/
    TYPE(ST6_GRID), INTENT(OUT) :: GRID
    !/
    GRID%NK        = NK
    GRID%NTH       = NTH
    GRID%NSPEC     = NSPEC
    GRID%SDS6P1    = SDS6P1
    GRID%SDS6P2    = SDS6P2
    GRID%SDS6ET    = MERGE ( 1, 0, SDS6ET )
    GRID%SWL6CSTB1 = MERGE ( 1, 0, SWL6CSTB1 )
    GRID%DTH       = DTH
    GRID%XFR       = XFR
    GRID%FTE       = FTE
    GRID%FTF       = FTF
    GRID%FTWN      = FTWN
    GRID%SDS6A1    = SDS6A1
    GRID%SDS6A2    = SDS6A2
    GRID%SWL6B1    = SWL6B1
    GRID%TPI       = TPI
    GRID%TPIINV    = TPIINV
    GRID%SIN6FLCAP = MERGE ( 1, 0, SIN6FLCAP )
    GRID%GRAV      = GRAV
    GRID%DWAT      = DWAT
    GRID%SIN6A0    = SIN6A0
    GRID%SIN6WS    = SIN6WS
    GRID%SIN6CHKMIN = SIN6CHKMIN
    GRID%SIN6CHKINF = SIN6CHKINF
    GRID%SIN6CHKCAP = SIN6CHKCAP
    GRID%SIN6CHKSIG = SIN6CHKSIG
    !/
  END SUBROUTINE ST6_GRID_SET
  !/
END MODULE W3SRC6MD
