!> @file
!> @brief The 'SHOM/Ifremer' source terms based on P.A.E.M.
!>
!> @author F. Ardhuin
!> @date   13-Nov-2013
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /

!>
!> @brief The 'SHOM/Ifremer' source terms based on P.A.E.M.
!>
!> @details Janssen's wind input
!>  and dissipation functions by Ardhuin et al. (2009,2010)
!>  and Filipot & Ardhuin (2010)
!>  The wind input is converted from the original
!>  WAM codes, courtesy of P.A.E.M. Janssen and J. Bidlot
!>
!> @author F. Ardhuin
!> @date   13-Nov-2013
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3SRC4MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III                SHOM |
  !/                  !            F. Ardhuin             !
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         13-Nov-2013 |
  !/                  +-----------------------------------+
  !/
  !/    30-Aug-2010 : Origination.                        ( version 3.14-Ifremer )
  !/    02-Nov-2010 : Addding fudge factor for low freq.  ( version 4.03 )
  !/    02-Sep-2011 : Clean up and time optimization      ( version 4.04 )
  !/    04-Sep-2011 : Estimation of whitecap stats.       ( version 4.04 )
  !/    13-Nov-2013 : Reduced frequency range with IG     ( version 4.13 )
  !/    01-Mar-2023 : Clean up of SDS4                    ( version 7.14 )
  !/    03-Dec-2026 : W3SDS4 computed in C++ (ST4_ww3.cpp) ( version X.XX )
  !/    04-Dec-2026 : W3SPR4, W3SIN4, CALC_USTAR in C++    ( version X.XX )
  !/    04-Dec-2026 : INSIN4 and TABU routines in C++      ( version X.XX )
  !/
  !  1. Purpose :
  !
  !     The 'SHOM/Ifremer' source terms based on P.A.E.M. Janssen's wind input
  !     and dissipation functions by Ardhuin et al. (2009,2010)
  !     and Filipot & Ardhuin (2010)
  !     The wind input is converted from the original
  !     WAM codes, courtesy of P.A.E.M. Janssen and J. Bidlot
  !
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SPR4    Subr. Public   Mean parameters from spectrum.
  !      W3SIN4    Subr. Public   WAM4+ input source term.
  !      INSIN4    Subr. Public   Corresponding initialization routine.
  !      TABU_STRESS, TABU_TAUHF, TABU_TAUHF2
  !                Subr. Public   Populate various tables.
  !      CALC_USTAR
  !                Subr. Public   Compute stresses.
  !      W3SDS4    Subr. Public   Dissipation (Ardhuin & al. / Filipot & Ardhuin)
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     - The computation of W3SDS4 is done in C++ (W3SDS4_CPP,
  !       ST4_ww3.cpp, declared in ST4_ww3.h) since 03-Dec-2026, as the
  !       first stage of the conversion of ST4, and the computations of
  !       W3SPR4, W3SIN4 and CALC_USTAR since 04-Dec-2026 (second stage),
  !       and of INSIN4 and the TABU routines (third stage, the tables
  !       are still stored in Fortran).
  !
  !  6. Switches :
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_PTR,      &
       C_NULL_PTR, C_LOC
  !/
  PUBLIC
  !/
  !/ Public variables
  !/
  !air kinematic viscosity (used in WAM)
  INTEGER, PARAMETER      :: ITAUMAX=200,JUMAX=200
  INTEGER, PARAMETER      :: IUSTAR=100,IALPHA=200, ILEVTAIL=50
  ! Tables for total stress and H.F. stress as a function of 2 or 3 variables
  REAL, ALLOCATABLE, TARGET :: TAUT(:,:),TAUHFT(:,:),TAUHFT2(:,:,:)
  REAL                    :: DELUST, DELALP,DELTAUW, DELU
  ! Table for swell damping
  REAL                    :: DELTAIL
  REAL,    PARAMETER      :: UMAX    = 50.
  REAL,    PARAMETER      :: TAUWMAX = 2.2361 !SQRT(5.)
  INTEGER                 :: DIKCUMUL
  !  Size of wave height table for integrating the PDF of wave heights
  INTEGER,    PARAMETER      :: NKHI=100, FAC_KD2=1000
  REAL,    PARAMETER      :: FAC_KD1=1.01, KHSMAX=2., KHMAX=2.
  REAL,    PARAMETER      ::KDMAX=200000.
  !
  !  Dimensions, settings and constants for the C++ computation of W3SDS4
  !  (structure St4SdsGrid in ST4_ww3.h)
  !
  TYPE, BIND(C) :: ST4_SDS_GRID
    INTEGER(C_INT) :: NK, NTH, NSPEC, IK1, NSAT, LDIKTAB, LDCUMULW,     &
         NDTAB, NKHS, NKD, FAC_KD2, FLOGRD57, FLOGRD58
    REAL(C_FLOAT)  :: DTH, XFR, SSDSBR, SSDSBT, SSDSP, SSDSDTH,         &
         SSDSBRF1, AAIRGB, AAIRCMIN, FAC_KD1, KHSMAX, GRAV, &
         DWAT, PI, SSDSC(21), SSDSBM(5)
  END TYPE ST4_SDS_GRID
  !
  !  Settings, constants and results for the C++ computations of W3SPR4,
  !  W3SIN4 and CALC_USTAR (St4SinGrid, St4MeanParameters and St4Stress
  !  in ST4_ww3.h)
  !
  TYPE, BIND(C) :: ST4_SIN_GRID
    INTEGER(C_INT) :: NK, NTH, NSPEC, STAB3, FLX5, IUSTAR, IALPHA,      &
         ILEVTAIL, ITAUMAX, JUMAX, SIZEFWTABLE
    REAL(C_FLOAT)  :: DTH, ZZWND, AALPHA, BBETA, ZZALP, TTAUWSHELTER,   &
         SSINTHP, ZZ0RAT, ZZ0MAX, DELUST, DELALP, DELTAIL,  &
         DELTAUW, DELU, TAUWMAX, DELAB, ABMIN, WWNMEANP,    &
         WWNMEANPTAIL, FTE, FTF, SSTXFTWN, SSTXFTFTAIL,     &
         SSDSC12, GRAV, NU_AIR, KAPPA, TPI, TPIINV,         &
         SSWELLF(7), SINTAILPAR(5), CAPCHNK(10)
  END TYPE ST4_SIN_GRID
  !
  TYPE, BIND(C) :: ST4_MEAN
    REAL(C_FLOAT)  :: EMEAN, FMEAN, FMEAN1, WNMEAN, AMAX, FMEANWS,      &
         DLWMEAN, USTAR, USDIR, CD, Z0, CHARN
  END TYPE ST4_MEAN
  !
  TYPE, BIND(C) :: ST4_STRESS
    REAL(C_FLOAT)  :: TAUWX, TAUWY, TAUWNX, TAUWNY
  END TYPE ST4_STRESS
  !
  !  Settings, constants and increments for the C++ computations of INSIN4
  !  and the TABU routines (St4TabGrid and St4TabIncrements in ST4_ww3.h)
  !
  TYPE, BIND(C) :: ST4_TAB_GRID
    INTEGER(C_INT) :: NK, NTH, NSPEC, NSAT, LDIKTAB, NDTAB, NKHS, NKD,  &
         NKHI, FAC_KD2, LDCUMULW, ITAUMAX, JUMAX, IUSTAR,   &
         IALPHA, ILEVTAIL
    REAL(C_FLOAT)  :: DTH, XFR, SSDSDTH, SSDSCOS, SSDSC3, SSDSBRF1,     &
         SSDSBCK, SSDSBINT, SSDSPBK, SSDSABK, SSDSHCK,      &
         FAC_KD1, KHSMAX, KHMAX, UMAX, TAUWMAX, AALPHA,     &
         BBETA, ZZALP, ZZ0MAX, ZZWND, GRAV, KAPPA, RADE
  END TYPE ST4_TAB_GRID
  !
  TYPE, BIND(C) :: ST4_TAB_INCREMENTS
    REAL(C_FLOAT)  :: DELU, DELTAUW, DELUST, DELALP, DELTAIL
  END TYPE ST4_TAB_INCREMENTS
  PRIVATE :: ST4_SDS_GRID, ST4_SIN_GRID, ST4_MEAN, ST4_STRESS,         &
       ST4_SIN_GRID_SET, ST4_TAB_GRID, ST4_TAB_INCREMENTS,       &
       ST4_TAB_GRID_SET
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /

!>
!> @brief Calculate mean wave parameters for the use in the source term
!>  routines.
!>
!> @param[in]    A         Action density spectrum.
!> @param[in]    CG        Group velocities.
!> @param[in]    WN        Wavenumbers.
!> @param[out]   EMEAN     Energy.
!> @param[out]   FMEAN     Mean frequency for determination of tail.
!> @param[out]   FMEAN1    Mean frequency (fm0,-1) used for reflection.
!> @param[out]   WNMEAN    Mean wavenumber.
!> @param[out]   AMAX      Maximum of action spectrum.
!> @param[in]    U         Wind speed.
!> @param[in]    UDIR      Wind direction.
!> @param[in]    TAUA      Atm total stress.
!> @param[in]    TAUADIR   Atm total stress direction.
!> @param[in]    DAIR      Air density.
!> @param[inout] USTAR     Friction velocity.
!> @param[inout] USDIR     Wind stress direction.
!> @param[in]    TAUWX     Component of wave-supported stress.
!> @param[in]    TAUWY     Component of wave-supported stress.
!> @param[out]   CD        Drag coefficient at wind level ZWND.
!> @param[out]   Z0        Corresponding z0.
!> @param[out]   CHARN     Corresponding Charnock coefficient.
!> @param[in]    LLWS      Wind sea true/false array for each component.
!> @param[out]   FMEANWS   Mean frequency of wind sea, used for tail.
!> @param[out]   DLWMEAN   Mean Long wave direction  (L. Romero 2019).
!>
!> @author F. Ardhuin
!> @author H. L. Tolman
!> @date   22-Feb-2020
!>
  SUBROUTINE W3SPR4 (A, CG, WN, EMEAN, FMEAN, FMEAN1, WNMEAN,     &
       AMAX, U, UDIR,                                    &
#ifdef W3_FLX5
       TAUA, TAUADIR, DAIR,                              &
#endif
       USTAR, USDIR,                                     &
       TAUWX, TAUWY, CD, Z0, CHARN, LLWS, FMEANWS, DLWMEAN)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III                SHOM |
    !/                  !            F. Ardhuin             !
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         22-Feb-2020 |
    !/                  +-----------------------------------+
    !/
    !/    03-Oct-2007 : Origination.                        ( version 3.13 )
    !/    13-Jun-2011 : Adds f_m0,-1 as FMEAN in the outout ( version 4.04 )
    !/    08-Jun-2018 : use STRACE and FLUSH                ( version 6.04 )
    !/    22-Feb-2020 : Merge Romero (2019) and cleanup     ( version 7.06 )
    !/    22-Jun-2021 : Add FLX5 to use stresses with the ST( version 7.14 )
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Calculate mean wave parameters for the use in the source term
    !     routines.
    !
    !  2. Method :
    !
    !     See source term routines.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action density spectrum.
    !       CG      R.A.  I   Group velocities.
    !       WN      R.A.  I   Wavenumbers.
    !       EMEAN   Real  O   Energy
    !       FMEAN1  Real  O   Mean  frequency (fm0,-1) used for reflection
    !       FMEAN   Real  O   Mean  frequency for determination of tail
    !       WNMEAN  Real  O   Mean wavenumber.
    !       AMAX    Real  O   Maximum of action spectrum.
    !       U       Real  I   Wind speed.
    !       UDIR    Real  I   Wind direction.
    !       TAUA    Real  I   Atm. total stress.            ( /!FLX5 )
    !       TAUADIR Real  I   Atm. total stress direction.  ( /!FLX5 )
    !       DAIR    Real  I   Air density.                  ( /!FLX5 )
    !       USTAR   Real I/O  Friction velocity.
    !       USDIR   Real I/O  wind stress direction.
    !       TAUWX-Y Real  I   Components of wave-supported stress.
    !       CD      Real  O   Drag coefficient at wind level ZWND.
    !       Z0      Real  O   Corresponding z0.
    !       CHARN   Real  O   Corresponding Charnock coefficient
    !       LLWS    L.A.  I   Wind sea true/false array for each component
    !       FMEANWS Real  O   Mean frequency of wind sea, used for tail
    !       DLWMEAN Real  O   Mean Long wave direction  (L. Romero 2019)
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !       W3SPR4_CPP  Computation in C++ (ST4_ww3.cpp).
    !       W3FLX5      Stresses of the atmosphere (FLX5 switch).
    !
    !  5. Called by :
    !
    !       W3SRCE   Source term integration routine.
    !       W3OUTP   Point output program.
    !       GXEXPO   GrADS point output program.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SPR4_CPP, ST4_ww3.cpp) since 04-Dec-2026;
    !       with FLX5, section 5 (W3FLX5) is done here.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !       !/FLX5  Direct use of stress from atmoshperic model.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, SIG, DDEN, ESIN, ECOS
    !
#ifdef W3_FLX5
    USE W3FLX5MD
    USE W3GDATMD, ONLY: ZZWND
#endif
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE W3SPR4_CPP ( A, CG, WN, LLWS, U, UDIR, TAUWX, TAUWY,  &
           USTAR, USDIR, GRID, SIG, DDEN, ECOS, ESIN, TAUT, NTAUT,     &
           MEAN ) BIND(C, NAME='w3spr4_cpp')
        IMPORT :: C_INT, C_FLOAT, C_PTR, ST4_SIN_GRID, ST4_MEAN
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), WN(*), SIG(*), &
             DDEN(*), ECOS(*), ESIN(*)
        INTEGER(C_INT), INTENT(IN)       :: LLWS(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: U, UDIR, TAUWX, TAUWY,      &
             USTAR, USDIR
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
        TYPE(C_PTR), VALUE, INTENT(IN)   :: TAUT
        INTEGER(C_INT), VALUE, INTENT(IN):: NTAUT
        TYPE(ST4_MEAN), INTENT(INOUT)    :: MEAN
      END SUBROUTINE W3SPR4_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK), U, UDIR
#ifdef W3_FLX5
    REAL, INTENT(IN)        :: TAUA, TAUADIR, DAIR
#endif
    REAL, INTENT(IN)        :: TAUWX, TAUWY
    LOGICAL, INTENT(IN)     :: LLWS(NSPEC)
    REAL, INTENT(INOUT)     :: USTAR ,USDIR
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, FMEAN1, WNMEAN, AMAX,  &
         CD, Z0, CHARN, FMEANWS, DLWMEAN
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IWS(NSPEC), NTAUT
    TYPE(ST4_SIN_GRID)      :: GRID
    TYPE(ST4_MEAN)          :: MEAN
    TYPE(C_PTR)             :: PTAUT
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.-5. Mean parameters, and without FLX5 Cd and z0 (CALC_USTAR), in
    !       C++ (sections 1 to 5 of the former code)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    IWS    = MERGE ( 1, 0, LLWS )
    PTAUT  = C_NULL_PTR
    NTAUT  = 0
    IF ( ALLOCATED(TAUT) ) THEN
      PTAUT  = C_LOC(TAUT)
      NTAUT  = SIZE(TAUT)
    END IF
    MEAN   = ST4_MEAN ( 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. )
    CALL W3SPR4_CPP ( A, CG, WN, IWS, U, UDIR, TAUWX, TAUWY, USTAR,    &
         USDIR, GRID, SIG(1:NK), DDEN, ECOS, ESIN, PTAUT, NTAUT, MEAN )
    EMEAN   = MEAN%EMEAN
    FMEAN   = MEAN%FMEAN
    FMEAN1  = MEAN%FMEAN1
    WNMEAN  = MEAN%WNMEAN
    AMAX    = MEAN%AMAX
    FMEANWS = MEAN%FMEANWS
    DLWMEAN = MEAN%DLWMEAN
    USTAR   = MEAN%USTAR
    !
    ! 5.  Cd and z0 ----------------------------------------------- *
    !
#ifdef W3_FLX5
    CALL W3FLX5 ( ZZWND, U, UDIR, TAUA, TAUADIR, DAIR,  &
         USTAR, USDIR, Z0, CD, CHARN )
#else
    USDIR   = MEAN%USDIR
    CD      = MEAN%CD
    Z0      = MEAN%Z0
    CHARN   = MEAN%CHARN
#endif
    !
    RETURN
    !/
    !/ End of W3SPR4 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SPR4
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Calculate diagonal and input source term for WAM4+ approach.
  !>
  !> @verbatim
  !>       WAM-4     : Janssen et al.
  !>       WAM-"4.5" : gustiness effect (Cavaleri et al. )
  !>       SAT       : high-frequency input reduction for balance with
  !>                   saturation dissipation (Ardhuin et al., 2008)
  !>       SWELL     : negative wind input (Ardhuin et al. 2008)
  !> @endverbatim
  !>
  !> @param[in]  A         Action density spectrum (1-D).
  !> @param[in]  CG        Group speed.
  !> @param[in]  K         Wavenumber for entire spectrum.
  !> @param[in]  U         Wind speed.
  !> @param[in]  USTAR     Friction velocity.
  !> @param[in]  DRAT      Air/water density ratio.
  !> @param[in]  AS        Air-sea temperature difference.
  !> @param[in]  USDIR     Wind stress direction.
  !> @param[in]  Z0        Air-sea roughness length.
  !> @param[in]  CD        Wind drag coefficient.
  !> @param[out] TAUWX     Component of the wave-supported stress.
  !> @param[out] TAUWY     Component of the wave-supported stress.
  !> @param[out] TAUWNX    Component of the negative wave-supported stress.
  !> @param[out] TAUWNY    Component of the negative wave-supported stress.
  !> @param[out] S         Source term (1-D version).
  !> @param[out] D         Diagonal term of derivative.
  !> @param[out] LLWS
  !> @param[in]  IX
  !> @param[in]  IY
  !> @param[in]  BRLAMBDA
  !>
  !> @author F. Ardhuin
  !> @author H. L. Tolman
  !> @date   05-Dec-2013
  !>
  SUBROUTINE W3SIN4 (A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0, CD,    &
       TAUWX, TAUWY, TAUWNX, TAUWNY, S, D, LLWS,       &
       IX, IY, BRLAMBDA)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III                SHOM |
    !/                  !            F. Ardhuin             !
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         05-Dec-2013 |
    !/                  +-----------------------------------+
    !/
    !/    09-Oct-2007 : Origination.                        ( version 3.13 )
    !/    24-Jan-2013 : Adding breaking-related input       ( version 4.16 )
    !/    05-Dec-2013 : Cleaning up the ICE input           ( version 4.16 )
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Calculate diagonal and input source term for WAM4+ approach.
    !
    !  2. Method :
    !
    !       WAM-4     : Janssen et al.
    !       WAM-"4.5" : gustiness effect (Cavaleri et al. )
    !       SAT       : high-frequency input reduction for balance with
    !                   saturation dissipation (Ardhuin et al., 2008)
    !       SWELL     : negative wind input (Ardhuin et al. 2008)
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action density spectrum (1-D).
    !       CG      R.A.  I   Group speed                              *)
    !       K       R.A.  I   Wavenumber for entire spectrum.          *)
    !       U       Real  I   WIND SPEED
    !       USTAR   Real  I   Friction velocity.
    !       DRAT    Real  I   Air/water density ratio.
    !       AS      Real  I   Air-sea temperature difference
    !       USDIR   Real  I   wind stress direction
    !       Z0      Real  I   Air-side roughness lengh.
    !       CD      Real  I   Wind drag coefficient.
    !       USDIR   Real  I   Direction of friction velocity
    !       TAUWX-Y Real  I   Components of the wave-supported stress.
    !       TAUWNX  Real  I   Component of the negative wave-supported stress.
    !       TAUWNY  Real  I   Component of the negative wave-supported stress.
    !       S       R.A.  O   Source term (1-D version).
    !       D       R.A.  O   Diagonal term of derivative.             *)
    !     ----------------------------------------------------------------
    !                         *) Stored as 1-D array with dimension NTH*NK
    !
    !  4. Subroutines used :
    !
    !       W3SIN4_CPP  Computation in C++ (ST4_ww3.cpp).
    !       EXTCDE      Program abort.
    !
    !  5. Called by :
    !
    !       W3SRCE   Source term integration.
    !       W3EXPO   Point output program.
    !       GXEXPO   GrADS point output program.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SIN4_CPP, ST4_ww3.cpp) since 04-Dec-2026,
    !       with the tables TAUHFT and TAUHFT2 passed in. The possible
    !       bugs that are kept are documented in ST4_ww3.cpp.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     !/STAB3  Gustiness (passed to C++).
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: FWTABLE
    USE W3GDATMD, ONLY: NK, NSPEC, DDEN, SIG, SIG2, ESIN, ECOS, DDEN2
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    !
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SIN4_CPP ( A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0,   &
           GRID, SIG, SIG2, DDEN, DDEN2, ECOS, ESIN, TAUHFT, NTAUHFT,  &
           TAUHFT2, NTAUHFT2, FWTABLE, STRESS, S, D, LLWS )            &
           BIND(C, NAME='w3sin4_cpp')
        IMPORT :: C_INT, C_FLOAT, C_PTR, ST4_SIN_GRID, ST4_STRESS
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), K(*), SIG(*),  &
             SIG2(*), DDEN(*), DDEN2(*), ECOS(*), ESIN(*), FWTABLE(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: U, USTAR, DRAT, AS, USDIR,  &
             Z0
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
        TYPE(C_PTR), VALUE, INTENT(IN)   :: TAUHFT, TAUHFT2
        INTEGER(C_INT), VALUE, INTENT(IN):: NTAUHFT, NTAUHFT2
        TYPE(ST4_STRESS), INTENT(OUT)    :: STRESS
        REAL(C_FLOAT), INTENT(OUT)       :: S(*), D(*)
        INTEGER(C_INT), INTENT(OUT)      :: LLWS(*)
        INTEGER(C_INT)                   :: W3SIN4_CPP
      END FUNCTION W3SIN4_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NSPEC), BRLAMBDA(NSPEC)
    REAL, INTENT(IN)        :: CG(NK), K(NSPEC),Z0,U, CD
    REAL, INTENT(IN)        :: USTAR, USDIR, AS, DRAT
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC), TAUWX, TAUWY, TAUWNX, TAUWNY
    LOGICAL, INTENT(OUT)    :: LLWS(NSPEC)
    INTEGER, INTENT(IN)     :: IX, IY
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IWS(NSPEC), NTAUHFT, NTAUHFT2
    TYPE(ST4_SIN_GRID)      :: GRID
    TYPE(ST4_STRESS)        :: STRESS
    TYPE(C_PTR)             :: PTAUHFT, PTAUHFT2
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Wind input in C++ (sections 1 to 3 of the former code). CD, IX, IY
    ! and BRLAMBDA are not used (as before)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    PTAUHFT  = C_NULL_PTR
    PTAUHFT2 = C_NULL_PTR
    NTAUHFT  = 0
    NTAUHFT2 = 0
    IF ( ALLOCATED(TAUHFT) ) THEN
      PTAUHFT  = C_LOC(TAUHFT)
      NTAUHFT  = SIZE(TAUHFT)
    END IF
    IF ( ALLOCATED(TAUHFT2) ) THEN
      PTAUHFT2 = C_LOC(TAUHFT2)
      NTAUHFT2 = SIZE(TAUHFT2)
    END IF
    IF ( W3SIN4_CPP ( A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0, GRID,   &
         SIG(1:NK), SIG2, DDEN, DDEN2, ECOS, ESIN, PTAUHFT, NTAUHFT,   &
         PTAUHFT2, NTAUHFT2, FWTABLE, STRESS, S, D, IWS ) .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    LLWS   = IWS .NE. 0
    TAUWX  = STRESS%TAUWX
    TAUWY  = STRESS%TAUWY
    TAUWNX = STRESS%TAUWNX
    TAUWNY = STRESS%TAUWNY
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SIN4 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST4_ww3.cpp)'/)
    !/
    !/ End of W3SIN4 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SIN4
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Initialization for source term routine.
  !>
  !> @param[in] FLTABS
  !>
  !> @author F. Ardhuin
  !> @date   30-Aug-2010
  !>
  SUBROUTINE INSIN4(FLTABS)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |                         SHOM      |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         30-Aug-2010 |
    !/                  +-----------------------------------+
    !/
    !/    30-Aug-2010 : Origination.                        ( version 3.14-Ifremer )
    !/    04-Dec-2026 : Sections 2 and 3 in C++ (ST4_ww3.cpp) ( version X.XX )
    !
    !  1. Purpose :
    !
    !     Initialization for source term routine.
    !
    !  2. Method :
    !
    !  3. Parameters :
    !
    !     ----------------------------------------------------------------
    !      FLTABS    Logical
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      INSIN4_CPP Func. C++     Sections 2 and 3 (ST4_ww3.cpp).
    !      TABU_STRESS, TABU_TAUHF, TABU_TAUHF2
    !                Subr. W3SRC4MD Stress tables.
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SIN4    Subr. W3SRC3MD Corresponding source term.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !       None.
    !
    !  7. Remarks :
    !
    !     - Sections 2 and 3 are computed in C++ (INSIN4_CPP, ST4_ww3.cpp)
    !       since 04-Dec-2026; the allocations of section 1 stay here. The
    !       possible bugs that are kept are documented in ST4_ww3.cpp.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD,  ONLY: SIG, DSIP, NK, NTH, TTAUWSHELTER, TH, ECOS,   &
         SSDSBCK, IKTAB, DCKI, SATINDICES, SATWEIGHTS, &
         CUMULW, NKHS, NKD, QBI, SINTAILPAR
    USE W3ODATMD,  ONLY: NDSE
    USE W3SERVMD,  ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION INSIN4_CPP ( GRID, SIG, TH, DSIP, ECOS, SATINDICES,     &
           SATWEIGHTS, IKTAB, DCKI, QBI, CUMULW, DIKCUMUL )            &
           BIND(C, NAME='insin4_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_TAB_GRID
        TYPE(ST4_TAB_GRID), INTENT(IN)   :: GRID
        REAL(C_FLOAT), INTENT(IN)        :: SIG(*), TH(*), DSIP(*),     &
             ECOS(*)
        INTEGER(C_INT), INTENT(OUT)      :: SATINDICES(*), IKTAB(*),    &
             DIKCUMUL
        REAL(C_FLOAT), INTENT(OUT)       :: SATWEIGHTS(*), DCKI(*),     &
             QBI(*), CUMULW(*)
        INTEGER(C_INT)                   :: INSIN4_CPP
      END FUNCTION INSIN4_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    LOGICAL, INTENT(IN)     :: FLTABS
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IKCUMUL
    TYPE(ST4_TAB_GRID)      :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Initializations ------------------------------------------------ *
    !
    ! These precomputed tables are written in mod_def.ww3
    !
    IF (SINTAILPAR(1).GT.0.5) THEN
      IF (.NOT. ALLOCATED(TAUT)) ALLOCATE(TAUT(0:ITAUMAX,0:JUMAX))
      IF (.NOT. ALLOCATED(TAUHFT)) ALLOCATE(TAUHFT(0:IUSTAR,0:IALPHA))
      IF (FLTABS) THEN
        CALL TABU_STRESS
        CALL TABU_TAUHF(SIG(NK) )      !tabulate high-frequency stress: 2D table
      END IF
      IF (TTAUWSHELTER.GT.0) THEN
        IF (.NOT. ALLOCATED(TAUHFT2)) ALLOCATE(TAUHFT2(0:IUSTAR,0:IALPHA,0:ILEVTAIL))
        IF (FLTABS) CALL TABU_TAUHF2(SIG(NK) )   !tabulate high-frequency stress: 3D table
      END IF
    END IF
    !
    ! 2.-3. Saturation indices and weights, windows, DCKI, QBI and weights
    !       of the cumulative effect in C++ (former sections 2 and 3)
    !
    ! Possible bug (documented 04-Dec-2026, kept): DCKI and QBI are
    ! pointer aliases of MPARS(IGRID)%SRCPS, which this ALLOCATE detaches
    ! from the data structure of the grid, see ST4_ww3.cpp.
    !
    IF (SSDSBCK.GT.0) THEN
      ALLOCATE(DCKI(NKHS,NKD))
      ALLOCATE(QBI(NKHS,NKD))
    END IF
    CALL ST4_TAB_GRID_SET ( GRID )
    IF ( INSIN4_CPP ( GRID, SIG(1:NK), TH(1:NTH), DSIP(1:NK), ECOS,    &
         SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI, CUMULW, IKCUMUL )   &
         .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    DIKCUMUL = IKCUMUL
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN INSIN4 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST4_ww3.cpp)'/)
    !/
    !/ End of INSIN4 ----------------------------------------------------- /
    !/
  END SUBROUTINE INSIN4
  ! ----------------------------------------------------------------------

  !>
  !> @brief To generate friction velocity table TAUT(TAUW,U10)=SQRT(TAU).
  !>
  !> @author F. Ardhuin
  !> @date   17-Oct-2007
  !>
  SUBROUTINE TABU_STRESS
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         17-Oct-2007 |
    !/                  +-----------------------------------+
    !/
    !/    23-Jun-2006 : Origination.                        ( version 3.13 )
    !/     adapted from WAM, original:P.A.E.M. JANSSEN    KNMI AUGUST 1990
    !/     adapted version (subr. STRESS): J. BIDLOT    ECMWF OCTOBER 2004
    !/     Table values were checkes against the original f90 result and found to
    !/     be identical (at least at 0.001 m/s accuracy)
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !     TO GENERATE friction velocity table TAUT(TAUW,U10)=SQRT(TAU).
    !     METHOD.
    !       A STEADY STATE WIND PROFILE IS ASSUMED.
    !       THE WIND STRESS IS COMPUTED USING THE ROUGHNESSLENGTH
    !                  Z1=Z0/SQRT(1-TAUW/TAU)
    !       WHERE Z0 IS THE CHARNOCK RELATION , TAUW IS THE WAVE-
    !       INDUCED STRESS AND TAU IS THE TOTAL STRESS.
    !       WE SEARCH FOR STEADY-STATE SOLUTIONS FOR WHICH TAUW/TAU < 1.
    !       FOR QUASILINEAR EFFECT SEE PETER A.E.M. JANSSEN,1990.
    !
    !     Initialization for source term routine.
    !
    !  2. Method :
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      TABU_STRESS_CPP Subr. C++ Computation (ST4_ww3.cpp).
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SIN3    Subr. W3SRC3MD Corresponding source term.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !       None.
    !
    !  7. Remarks :
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE TABU_STRESS_CPP ( GRID, TAUT, INC )                   &
           BIND(C, NAME='tabu_stress_cpp')
        IMPORT :: C_FLOAT, ST4_TAB_GRID, ST4_TAB_INCREMENTS
        TYPE(ST4_TAB_GRID), INTENT(IN)        :: GRID
        REAL(C_FLOAT), INTENT(OUT)            :: TAUT(*)
        TYPE(ST4_TAB_INCREMENTS), INTENT(INOUT) :: INC
      END SUBROUTINE TABU_STRESS_CPP
    END INTERFACE
    !/
    TYPE(ST4_TAB_GRID)       :: GRID
    TYPE(ST4_TAB_INCREMENTS) :: INC
    !
    ! Table in C++ (former code of this routine)
    !
    CALL ST4_TAB_GRID_SET ( GRID )
    INC    = ST4_TAB_INCREMENTS ( DELU, DELTAUW, DELUST, DELALP, DELTAIL )
    CALL TABU_STRESS_CPP ( GRID, TAUT, INC )
    DELU    = INC%DELU
    DELTAUW = INC%DELTAUW
    RETURN
  END SUBROUTINE TABU_STRESS
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Tabulation of the high-frequency wave-supported stress.
  !>
  !> @details SEE REFERENCE FOR WAVE STRESS CALCULATION.
  !>       FOR QUASILINEAR EFFECT SEE PETER A.E.M. JANSSEN,1990.
  !>     See tech. Memo ECMWF 03 december 2003 by Bidlot & Janssen.
  !>
  !>
  !> @param[in] SIGMAX  Maximum frequency * TPI.
  !>
  !> @author F. Ardhuin
  !> @date   14-Aug-2006
  !>
  SUBROUTINE TABU_TAUHF(SIGMAX)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update 2006/08/14            |
    !/                  +-----------------------------------+
    !/
    !/    27-Feb-2004 : Origination in WW3                  ( version 2.22.SHOM )
    !/     the resulting table was checked to be identical to the original f77 result
    !/    14-Aug-2006 : Modified following Bidlot           ( version 2.22.SHOM )
    !/    18-Aug-2006 : Ported to version 3.09
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !
    !  1. Purpose :
    !
    !     Tabulation of the high-frequency wave-supported stress
    !
    !  2. Method :
    !
    !       SEE REFERENCE FOR WAVE STRESS CALCULATION.
    !       FOR QUASILINEAR EFFECT SEE PETER A.E.M. JANSSEN,1990.
    !     See tech. Memo ECMWF 03 december 2003 by Bidlot & Janssen
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       SIGMAX   Real  I   maximum frequency * TPI
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !       TABU_TAUHF_CPP  Computation in C++ (ST4_ww3.cpp).
    !
    !  5. Called by :
    !
    !       W3SIN3   Wind input Source term routine.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !       None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE TABU_TAUHF_CPP ( SIGMAX, GRID, TAUHFT, INC )          &
           BIND(C, NAME='tabu_tauhf_cpp')
        IMPORT :: C_FLOAT, ST4_TAB_GRID, ST4_TAB_INCREMENTS
        REAL(C_FLOAT), VALUE, INTENT(IN)      :: SIGMAX
        TYPE(ST4_TAB_GRID), INTENT(IN)        :: GRID
        REAL(C_FLOAT), INTENT(OUT)            :: TAUHFT(*)
        TYPE(ST4_TAB_INCREMENTS), INTENT(INOUT) :: INC
      END SUBROUTINE TABU_TAUHF_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, intent(in) :: SIGMAX  !  maximum frequency
    !/
    TYPE(ST4_TAB_GRID)       :: GRID
    TYPE(ST4_TAB_INCREMENTS) :: INC
    !
    ! Table in C++ (former code of this routine)
    !
    CALL ST4_TAB_GRID_SET ( GRID )
    INC    = ST4_TAB_INCREMENTS ( DELU, DELTAUW, DELUST, DELALP, DELTAIL )
    CALL TABU_TAUHF_CPP ( SIGMAX, GRID, TAUHFT, INC )
    DELUST  = INC%DELUST
    DELALP  = INC%DELALP
    RETURN
  END SUBROUTINE TABU_TAUHF

  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Tabulation of the high-frequency wave-supported stress as
  !>  a function of ustar, alpha (modified Charnock), and tail energy
  !>  level.
  !>
  !> @details SEE REFERENCE FOR WAVE STRESS CALCULATION.
  !>  FOR QUASILINEAR EFFECT SEE PETER A.E.M. JANSSEN,1990.
  !>  See tech. Memo ECMWF 03 december 2003 by Bidlot & Janssen
  !>
  !> @param[in] SIGMAX  Maximum frequency*TPI.
  !>
  !> @author F. Ardhuin
  !> @date   24-Jan-2013
  !>
  SUBROUTINE TABU_TAUHF2(SIGMAX)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update 2006/08/14            |
    !/                  | Last update 2013/01/24            |
    !/                  +-----------------------------------+
    !/
    !/    15-May-2007 : Origination in WW3                  ( version 3.10.SHOM )
    !/    24-Jan-2013 : Allows to read in table             ( version 4.08 )
    !/    04-Jul-2025 : Remove labelled statements          ( version X.XX )
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !
    !  1. Purpose :
    !
    !     Tabulation of the high-frequency wave-supported stress as a function of
    !     ustar, alpha (modified Charnock), and tail energy level
    !
    !  2. Method :
    !
    !       SEE REFERENCE FOR WAVE STRESS CALCULATION.
    !       FOR QUASILINEAR EFFECT SEE PETER A.E.M. JANSSEN,1990.
    !     See tech. Memo ECMWF 03 december 2003 by Bidlot & Janssen
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       SIGMAX   Real  I   maximum frequency*TPI
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !       TABU_TAUHF2_CPP Computation in C++ (ST4_ww3.cpp).
    !
    !  5. Called by :
    !
    !       W3SIN3   Wind input Source term routine.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - The tables are computed in C++ (TABU_TAUHF2_CPP, ST4_ww3.cpp)
    !       since 04-Dec-2026; the check, read and write of the file
    !       ST4TABUHF2.bin stay here for now.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !       None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: KAPPA, GRAV, file_endian
    USE W3GDATMD, ONLY: AALPHA, BBETA, ZZALP
    USE W3ODATMD, ONLY: NDSE
    !
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE TABU_TAUHF2_CPP ( SIGMAX, GRID, COMPUTE, TAUHFT,      &
           TAUHFT2, INC ) BIND(C, NAME='tabu_tauhf2_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_TAB_GRID, ST4_TAB_INCREMENTS
        REAL(C_FLOAT), VALUE, INTENT(IN)      :: SIGMAX
        TYPE(ST4_TAB_GRID), INTENT(IN)        :: GRID
        INTEGER(C_INT), VALUE, INTENT(IN)     :: COMPUTE
        REAL(C_FLOAT), INTENT(INOUT)          :: TAUHFT(*), TAUHFT2(*)
        TYPE(ST4_TAB_INCREMENTS), INTENT(INOUT) :: INC
      END SUBROUTINE TABU_TAUHF2_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, intent(in) :: SIGMAX  !  maximum frequency * TPI
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    REAL                    :: INSIGMAX, INAALPHA, INBBETA, INZZALP, INKAPPA, INGRAV
    INTEGER                 :: INIUSTAR, INIALPHA, INILEVTAIL, IERR
    CHARACTER(160)          :: FNAMETAB
    LOGICAL                 :: NOFILE
    CHARACTER(LEN=10), PARAMETER :: VERGRD = '2018-06-08'
    CHARACTER(LEN=35), PARAMETER :: IDSTR = 'WAVEWATCH III ST4 TABLE FOR STRESS '
    CHARACTER(LEN=10)       :: VERTST=' '
    CHARACTER(LEN=35)       :: IDTST=' '
    TYPE(ST4_TAB_GRID)       :: GRID
    TYPE(ST4_TAB_INCREMENTS) :: INC
    !
    FNAMETAB='ST4TABUHF2.bin'
    NOFILE=.TRUE.
    OPEN (993,FILE=FNAMETAB,form='UNFORMATTED', convert=file_endian,IOSTAT=IERR,STATUS='OLD')
    IF (IERR.EQ.0) THEN
      READ(993,IOSTAT=IERR) IDTST, VERTST, INSIGMAX, INAALPHA, INBBETA, INIUSTAR,  &
           INIALPHA, INILEVTAIL, INZZALP, INKAPPA, INGRAV
      IF (VERTST.EQ.VERGRD.AND.IDTST.EQ.IDSTR.AND.IERR.EQ.0             &
           .AND.INSIGMAX.EQ.SIGMAX.AND.INAALPHA.EQ.AALPHA.AND.INBBETA.EQ.BBETA) THEN
        IF (INIUSTAR.EQ.IUSTAR.AND.INIALPHA.EQ.IALPHA.AND.INILEVTAIL.EQ.ILEVTAIL.AND. &
             INZZALP.EQ.ZZALP.AND.INGRAV.EQ.GRAV.AND.INKAPPA.EQ.KAPPA) THEN
          NOFILE=.FALSE.
        ELSE
          CLOSE(993)
        END IF
      END IF
    END IF
    !
    ! Increments of the tables in C++
    !
    CALL ST4_TAB_GRID_SET ( GRID )
    INC    = ST4_TAB_INCREMENTS ( DELU, DELTAUW, DELUST, DELALP, DELTAIL )
    CALL TABU_TAUHF2_CPP ( SIGMAX, GRID, 0, TAUHFT, TAUHFT2, INC )
    DELUST  = INC%DELUST
    DELALP  = INC%DELALP
    DELTAIL = INC%DELTAIL
    DO
      IF ( NOFILE ) THEN
        WRITE(NDSE,*) 'Filling 3D look-up table for SIN4. please wait'
        WRITE(NDSE,*)  IDSTR, VERGRD, SIGMAX, AALPHA, BBETA, IUSTAR, IALPHA,  &
             ILEVTAIL, ZZALP, KAPPA, GRAV
        !
        ! Tables in C++ (former computation of this routine)
        !
        CALL TABU_TAUHF2_CPP ( SIGMAX, GRID, 1, TAUHFT, TAUHFT2, INC )
        OPEN (993,FILE=FNAMETAB,form='UNFORMATTED', convert=file_endian,IOSTAT=IERR,STATUS='UNKNOWN')
        WRITE(993) IDSTR, VERGRD, SIGMAX, AALPHA, BBETA, IUSTAR, IALPHA, ILEVTAIL, ZZALP, KAPPA, GRAV
        WRITE(993) TAUHFT(0:IUSTAR,0:IALPHA)
        WRITE(993) TAUHFT2
        CLOSE(993)
      ELSE
        WRITE(NDSE,*) 'Reading 3D look-up table for SIN4 from file.'
        READ(993,IOSTAT=IERR ) TAUHFT(0:IUSTAR,0:IALPHA)
        IF (IERR .GT. 0) THEN
          NOFILE=.TRUE.
          CYCLE
        END IF
        READ(993,IOSTAT=IERR ) TAUHFT2
        IF (IERR .GT. 0) THEN
          NOFILE=.TRUE.
          CYCLE
        END IF
        CLOSE(993)
      END IF
      !
      EXIT
    END DO
    !
    RETURN
  END SUBROUTINE TABU_TAUHF2

  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Compute friction velocity based on wind speed U10.
  !>
  !> @details Computation of u* based on Quasi-linear theory.
  !>
  !> @param[in]  WINDSPEED  10-m wind speed -- should be NEUTRAL.
  !> @param[in]  TAUW       Wave-supported stress.
  !> @param[out] USTAR      Friction velocity.
  !> @param[out] Z0         Air-side roughness length.
  !> @param[out] CHARN      Charnock.
  !>
  !> @author F. Ardhuin
  !> @date   14-Aug-2006
  !>
  SUBROUTINE CALC_USTAR(WINDSPEED,TAUW,USTAR,Z0,CHARN)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update 2006/08/14            |
    !/                  +-----------------------------------+
    !/
    !/    27-Feb-2004 : Origination in WW3                  ( version 2.22-SHOM )
    !/     the resulting table was checked to be identical to the original f77 result
    !/    14-Aug-2006 : Modified following Bidlot           ( version 2.22-SHOM )
    !/    18-Aug-2006 : Ported to version 3.09
    !/    03-Apr-2010 : Adding output of Charnock parameter ( version 3.14-IFREMER )
    !/    03-May-2024 : Optional functional form of         ( version 7.15 )
    !/                  Charnock coefficient and surface drag (UK Met Office).
    !/    04-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !
    !  1. Purpose :
    !
    !     Compute friction velocity based on wind speed U10
    !
    !  2. Method :
    !
    !     Computation of u* based on Quasi-linear theory
    !     uses Charnock relation with modified roughness Z1=Z0/SQRT(1-TAUW/TAU)
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       U10,TAUW,USTAR,Z0
    !     ----------------------------------------------------------------
    !       WINDSPEED Real  I   10-m wind speed ... should be NEUTRAL
    !       TAUW      Real  I   Wave-supported stress
    !       USTAR     Real  O   Friction velocity.
    !       Z0        Real  O   air-side roughness length
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !       CALC_USTAR_CPP  Computation in C++ (ST4_ww3.cpp).
    !
    !  5. Called by :
    !
    !       W3SIN3   Wind input Source term routine.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (CALC_USTAR_CPP, ST4_ww3.cpp) since
    !       04-Dec-2026, with the table TAUT passed in.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !       None.
    !
    ! 10. Source code :
    !-----------------------------------------------------------------------------!
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE CALC_USTAR_CPP ( WINDSPEED, TAUW, GRID, TAUT, NTAUT,  &
           USTAR, Z0, CHARN ) BIND(C, NAME='calc_ustar_cpp')
        IMPORT :: C_INT, C_FLOAT, C_PTR, ST4_SIN_GRID
        REAL(C_FLOAT), VALUE, INTENT(IN) :: WINDSPEED, TAUW
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
        TYPE(C_PTR), VALUE, INTENT(IN)   :: TAUT
        INTEGER(C_INT), VALUE, INTENT(IN):: NTAUT
        REAL(C_FLOAT), INTENT(OUT)       :: USTAR, Z0, CHARN
      END SUBROUTINE CALC_USTAR_CPP
    END INTERFACE
    !/
    REAL, intent(in) :: WINDSPEED,TAUW
    REAL, intent(out) :: USTAR, Z0, CHARN
    ! local variables
    TYPE(ST4_SIN_GRID)      :: GRID
    TYPE(C_PTR)             :: PTAUT
    INTEGER                 :: NTAUT
    !
    ! Friction velocity in C++ (former code of this routine)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    PTAUT  = C_NULL_PTR
    NTAUT  = 0
    IF ( ALLOCATED(TAUT) ) THEN
      PTAUT  = C_LOC(TAUT)
      NTAUT  = SIZE(TAUT)
    END IF
    CALL CALC_USTAR_CPP ( WINDSPEED, TAUW, GRID, PTAUT, NTAUT, USTAR,  &
         Z0, CHARN )
    !
    RETURN
  END SUBROUTINE CALC_USTAR
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Calculate whitecapping source term and diagonal term of derivative.
  !>
  !> @details This codes does either one or the other of
  !>          Ardhuin et al. (JPO 2010)
  !>          Filipot & Ardhuin (JGR 2012)
  !>          Romero (GRL 2009)
  !>          the choice depends on SDSBCHOICE
  !>
  !> @param[in]  A          Action density spectrum (1-D).
  !> @param[in]  K          Wavenumber for entire spectrum.
  !> @param[in]  CG         Group velocity.
  !> @param[in]  USTAR      Friction velocity.
  !> @param[in]  USDIR      Wind stress direction.
  !> @param[in]  DEPTH      Water depth.
  !> @param[in]  DAIR       Air density.
  !> @param[out] SRHS
  !> @param[out] DDIAG
  !> @param[in]  IX         Grid Index.
  !> @param[in]  IY         Grid Index.
  !> @param[out] BRLAMBDA   Phillips' Lambdas.
  !> @param[out] WHITECAP
  !> @param[in]  DLWMEAN
  !>
  !> @author F. Ardhuin
  !> @author F. Leckler
  !> @author L. Romero
  !> @date   13-Aug-2021
  !>
  SUBROUTINE W3SDS4 (A, K, CG, USTAR, USDIR, DEPTH, DAIR, SRHS,    &
       DDIAG, IX, IY, BRLAMBDA, WHITECAP, DLWMEAN )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  ! F. Ardhuin, F. Leckler, L. Romero !
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         13-Aug-2021 |
    !/                  +-----------------------------------+
    !/
    !/    30-Aug-2010 : Clean up from common ST3-ST4 routine( version 3.14-Ifremer )
    !/    23-Jan-2012 : Add output of lambdas to be used in SIN
    !/    13-Nov-2013 : Reduced frequency range with IG1 switch
    !/    06-Jun-2018 : Add optional DEBUGSRC              ( version 6.04 )
    !/    22-Feb-2020 : Option to use Romero (GRL 2019)    ( version 7.06 )
    !/    13-Aug-2021 : Consider DAIR a variable           ( version 7.14 )
    !/    01-Mar-2023 : Clean up of SDS4                   ( version 7.xx )
    !/    03-Dec-2026 : Computation in C++ (ST4_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Calculate wave dissipation source term and diagonal term of derivative.
    !
    !  2. Method :
    !
    !       This codes does either one or the other of
    !       Ardhuin et al. (JPO 2010)
    !       Filipot & Ardhuin (JGR 2012)
    !       Romero (GRL 2009)
    !       the choice depends on SDSBCHOICE
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       IX, IY    Int   I   Grid Index
    !       A         R.A.  I   Action density spectrum (1-D).
    !       K         R.A.  I   Wavenumber for entire spectrum.          *)
    !       USTAR     Real  I   Friction velocity.
    !       USDIR     Real  I   wind stress direction.
    !       DEPTH     Real  I   Water depth.
    !       DAIR      Real  I   Air density
    !       S         R.A.  O   Source term (1-D version).
    !       D         R.A.  O   Diagonal term of derivative.             *)
    !       BRLAMBDA  R.A.  O   Phillips' Lambdas
    !     ----------------------------------------------------------------
    !                         *) Stored in 1-D array with dimension NTH*NK
    !
    !  4. Subroutines used :
    !
    !       W3SDS4_CPP  Computation in C++ (ST4_ww3.cpp).
    !       EXTCDE      Program abort.
    !
    !  5. Called by :
    !
    !       W3SRCE   Source term integration.
    !       W3EXPO   Point output program.
    !       GXEXPO   GrADS point output program.
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SDS4_CPP, ST4_ww3.cpp) since 03-Dec-2026,
    !       with the lookup tables of INSIN4 passed in. The possible bugs
    !       that are kept are documented in ST4_ww3.cpp.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     !/IG1 First frequency of the dissipation (IK1, passed to C++).
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV, DWAT, PI
    USE W3GDATMD, ONLY: NSPEC, NTH, NK, SSDSBR, SSDSBT, DDEN,      &
         SSDSC, SIG, SSDSP, ECOS, ESIN, DTH, AAIRGB,       &
         SSDSDTH, SSDSBM, AAIRCMIN, IKTAB, DCKI,           &
         SATINDICES, SATWEIGHTS, CUMULW, NKHS, NKD, &
         NDTAB, QBI, DSIP, SSDSBRF1, XFR
#ifdef W3_IG1
    USE W3GDATMD, ONLY: IGPARS
#endif
    USE W3ODATMD, ONLY: FLOGRD, NDSE
    USE W3SERVMD, ONLY: EXTCDE
    !
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SDS4_CPP ( A, K, CG, USTAR, USDIR, DEPTH, DAIR,       &
           DLWMEAN, GRID, SIG, DDEN, DSIP, ECOS, ESIN, SATINDICES,     &
           SATWEIGHTS, IKTAB, DCKI, QBI, CUMULW, SRHS, DDIAG,          &
           BRLAMBDA, WHITECAP, DIKCUMUL ) BIND(C, NAME='w3sds4_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_SDS_GRID
        REAL(C_FLOAT), INTENT(IN)        :: A(*), K(*), CG(*), SIG(*),  &
             DDEN(*), DSIP(*), ECOS(*), ESIN(*), SATWEIGHTS(*),        &
             DCKI(*), QBI(*), CUMULW(*)
        INTEGER(C_INT), INTENT(IN)       :: SATINDICES(*), IKTAB(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: USTAR, USDIR, DEPTH, DAIR,  &
             DLWMEAN
        TYPE(ST4_SDS_GRID), INTENT(IN)   :: GRID
        REAL(C_FLOAT), INTENT(INOUT)     :: SRHS(*), DDIAG(*),          &
             BRLAMBDA(*), WHITECAP(*)
        INTEGER(C_INT), INTENT(OUT)      :: DIKCUMUL
        INTEGER(C_INT)                   :: W3SDS4_CPP
      END FUNCTION W3SDS4_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    INTEGER, OPTIONAL, INTENT(IN) :: IX, IY
    REAL, INTENT(IN)        :: A(NSPEC), K(NK), CG(NK),            &
         DEPTH, DAIR, USTAR, USDIR, DLWMEAN
    REAL, INTENT(OUT)       :: SRHS(NSPEC), DDIAG(NSPEC), BRLAMBDA(NSPEC)
    REAL, INTENT(OUT)       :: WHITECAP(1:4)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IERR, IKCUMUL
    TYPE(ST4_SDS_GRID)      :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Settings and constants for the C++ computation
    !
    GRID%NK       = NK
    GRID%NTH      = NTH
    GRID%NSPEC    = NSPEC
    GRID%IK1      = 1
#ifdef W3_IG1
    GRID%IK1      = NINT(IGPARS(5))+1
#endif
    GRID%NSAT     = SIZE(SATINDICES,1)
    GRID%LDIKTAB  = SIZE(IKTAB,1)
    GRID%LDCUMULW = SIZE(CUMULW,1)
    GRID%NDTAB    = NDTAB
    GRID%NKHS     = NKHS
    GRID%NKD      = NKD
    GRID%FAC_KD2  = FAC_KD2
    GRID%FLOGRD57 = MERGE ( 1, 0, FLOGRD(5,7) )
    GRID%FLOGRD58 = MERGE ( 1, 0, FLOGRD(5,8) )
    GRID%DTH      = DTH
    GRID%XFR      = XFR
    GRID%SSDSBR   = SSDSBR
    GRID%SSDSBT   = SSDSBT
    GRID%SSDSP    = SSDSP
    GRID%SSDSDTH  = SSDSDTH
    GRID%SSDSBRF1 = SSDSBRF1
    GRID%AAIRGB   = AAIRGB
    GRID%AAIRCMIN = AAIRCMIN
    GRID%FAC_KD1  = FAC_KD1
    GRID%KHSMAX   = KHSMAX
    GRID%GRAV     = GRAV
    GRID%DWAT     = DWAT
    GRID%PI       = PI
    GRID%SSDSC    = SSDSC(1:21)
    GRID%SSDSBM   = SSDSBM(0:4)
    !
    ! 2.  Dissipation in C++ (sections 0 to 4 of the former code)
    !
    IERR   = W3SDS4_CPP ( A, K, CG, USTAR, USDIR, DEPTH, DAIR, DLWMEAN, &
         GRID, SIG(1:NK), DDEN, DSIP(1:NK), ECOS, ESIN, SATINDICES,    &
         SATWEIGHTS, IKTAB, DCKI, QBI, CUMULW, SRHS, DDIAG, BRLAMBDA,  &
         WHITECAP, IKCUMUL )
    IF ( IERR .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    ! Possible bug (documented 03-Dec-2026, kept): the module variable
    ! DIKCUMUL (also set by INSIN4 and stored in the model definition
    ! file) is set at each call, see ST4_ww3.cpp.
    !
    DIKCUMUL = IKCUMUL
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SDS4 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST4_ww3.cpp)'/)
    !/
    !/ End of W3SDS4 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SDS4

  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Settings and constants for the C++ computations of W3SPR4,
  !>  W3SIN4 and CALC_USTAR.
  !>
  !> @param[out] GRID  Settings and constants (St4SinGrid in ST4_ww3.h).
  !>
  !> @author H. L. Tolman  @date 04-Dec-2026
  !>
  SUBROUTINE ST4_SIN_GRID_SET ( GRID )
    !/
    !/    04-Dec-2026 : Origination.                        ( version X.XX )
    !/
    USE CONSTANTS, ONLY: GRAV, NU_AIR, KAPPA, TPI, TPIINV, DELAB,     &
         ABMIN, SIZEFWTABLE
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, ZZWND, AALPHA, BBETA,    &
         ZZALP, TTAUWSHELTER, SSINTHP, ZZ0RAT, ZZ0MAX, &
         WWNMEANP, WWNMEANPTAIL, FTE, FTF, SSTXFTWN,   &
         SSTXFTFTAIL, SSDSC, SSWELLF, SINTAILPAR,      &
         CAPCHNK
    !/
    IMPLICIT NONE
    !/
    TYPE(ST4_SIN_GRID), INTENT(OUT) :: GRID
    !/
    GRID%NK           = NK
    GRID%NTH          = NTH
    GRID%NSPEC        = NSPEC
    GRID%STAB3        = 0
#ifdef W3_STAB3
    GRID%STAB3        = 1
#endif
    GRID%FLX5         = 0
#ifdef W3_FLX5
    GRID%FLX5         = 1
#endif
    GRID%IUSTAR       = IUSTAR
    GRID%IALPHA       = IALPHA
    GRID%ILEVTAIL     = ILEVTAIL
    GRID%ITAUMAX      = ITAUMAX
    GRID%JUMAX        = JUMAX
    GRID%SIZEFWTABLE  = SIZEFWTABLE
    GRID%DTH          = DTH
    GRID%ZZWND        = ZZWND
    GRID%AALPHA       = AALPHA
    GRID%BBETA        = BBETA
    GRID%ZZALP        = ZZALP
    GRID%TTAUWSHELTER = TTAUWSHELTER
    GRID%SSINTHP      = SSINTHP
    GRID%ZZ0RAT       = ZZ0RAT
    GRID%ZZ0MAX       = ZZ0MAX
    GRID%DELUST       = DELUST
    GRID%DELALP       = DELALP
    GRID%DELTAIL      = DELTAIL
    GRID%DELTAUW      = DELTAUW
    GRID%DELU         = DELU
    GRID%TAUWMAX      = TAUWMAX
    GRID%DELAB        = DELAB
    GRID%ABMIN        = ABMIN
    GRID%WWNMEANP     = WWNMEANP
    GRID%WWNMEANPTAIL = WWNMEANPTAIL
    GRID%FTE          = FTE
    GRID%FTF          = FTF
    GRID%SSTXFTWN     = SSTXFTWN
    GRID%SSTXFTFTAIL  = SSTXFTFTAIL
    GRID%SSDSC12      = SSDSC(12)
    GRID%GRAV         = GRAV
    GRID%NU_AIR       = NU_AIR
    GRID%KAPPA        = KAPPA
    GRID%TPI          = TPI
    GRID%TPIINV       = TPIINV
    GRID%SSWELLF      = SSWELLF(1:7)
    GRID%SINTAILPAR   = SINTAILPAR(1:5)
    GRID%CAPCHNK      = CAPCHNK(1:10)
    !/
  END SUBROUTINE ST4_SIN_GRID_SET
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Settings and constants for the C++ computations of INSIN4 and
  !>  the TABU routines.
  !>
  !> @param[out] GRID  Settings and constants (St4TabGrid in ST4_ww3.h).
  !>
  !> @author H. L. Tolman  @date 04-Dec-2026
  !>
  SUBROUTINE ST4_TAB_GRID_SET ( GRID )
    !/
    !/    04-Dec-2026 : Origination.                        ( version X.XX )
    !/
    USE CONSTANTS, ONLY: GRAV, KAPPA, RADE
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, SSDSDTH, SSDSCOS,   &
         SSDSC, SSDSBRF1, SSDSBCK, SSDSBINT, SSDSPBK,  &
         SSDSABK, SSDSHCK, NKHS, NKD, NDTAB, AALPHA,   &
         BBETA, ZZALP, ZZ0MAX, ZZWND, SATINDICES,      &
         IKTAB, CUMULW
    !/
    IMPLICIT NONE
    !/
    TYPE(ST4_TAB_GRID), INTENT(OUT) :: GRID
    !/
    GRID%NK       = NK
    GRID%NTH      = NTH
    GRID%NSPEC    = NSPEC
    GRID%NSAT     = SIZE(SATINDICES,1)
    GRID%LDIKTAB  = SIZE(IKTAB,1)
    GRID%NDTAB    = NDTAB
    GRID%NKHS     = NKHS
    GRID%NKD      = NKD
    GRID%NKHI     = NKHI
    GRID%FAC_KD2  = FAC_KD2
    GRID%LDCUMULW = SIZE(CUMULW,1)
    GRID%ITAUMAX  = ITAUMAX
    GRID%JUMAX    = JUMAX
    GRID%IUSTAR   = IUSTAR
    GRID%IALPHA   = IALPHA
    GRID%ILEVTAIL = ILEVTAIL
    GRID%DTH      = DTH
    GRID%XFR      = XFR
    GRID%SSDSDTH  = SSDSDTH
    GRID%SSDSCOS  = SSDSCOS
    GRID%SSDSC3   = SSDSC(3)
    GRID%SSDSBRF1 = SSDSBRF1
    GRID%SSDSBCK  = SSDSBCK
    GRID%SSDSBINT = SSDSBINT
    GRID%SSDSPBK  = SSDSPBK
    GRID%SSDSABK  = SSDSABK
    GRID%SSDSHCK  = SSDSHCK
    GRID%FAC_KD1  = FAC_KD1
    GRID%KHSMAX   = KHSMAX
    GRID%KHMAX    = KHMAX
    GRID%UMAX     = UMAX
    GRID%TAUWMAX  = TAUWMAX
    GRID%AALPHA   = AALPHA
    GRID%BBETA    = BBETA
    GRID%ZZALP    = ZZALP
    GRID%ZZ0MAX   = ZZ0MAX
    GRID%ZZWND    = ZZWND
    GRID%GRAV     = GRAV
    GRID%KAPPA    = KAPPA
    GRID%RADE     = RADE
    !/
  END SUBROUTINE ST4_TAB_GRID_SET


END MODULE W3SRC4MD
