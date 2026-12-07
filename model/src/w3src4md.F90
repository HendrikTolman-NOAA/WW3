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
  !/    04-Dec-2026 : Tables owned by C++, table file      ( version X.XX )
  !/    07-Dec-2026 : Tables for a single grid (C++), all  ( version X.XX )
  !/                  tables and settings in the table file.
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
  !       and of INSIN4 and the TABU routines (third stage).
  !     - Since 04-Dec-2026 (fourth stage), the tables of ST4 (TAUT,
  !       TAUHFT, TAUHFT2, SATINDICES, SATWEIGHTS, IKTAB, DCKI, QBI,
  !       CUMULW) are owned by the C++ code (ST4_tables_ww3.cpp). They are
  !       no longer stored in the model definition file; the expensive
  !       tables are stored in the table file st4tab.nc, which replaces
  !       ST4TABUHF2.bin. Since 07-Dec-2026 the C++ code has one set of
  !       tables, for a single grid (WW4 will not include the multi-grid
  !       approach), and all tables with their dimensions and settings
  !       are stored in the table file; with several grids with other ST4
  !       settings (ww3_multi), the source terms stop. The module
  !       variables TAUT, TAUHFT, TAUHFT2, DELU, DELTAUW, DELUST, DELALP,
  !       DELTAIL and DIKCUMUL and the routines TABU_STRESS, TABU_TAUHF and
  !       TABU_TAUHF2 are removed.
  !
  !  6. Switches :
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_CHAR
  !/
  PUBLIC
  !/
  !/ Public variables
  !/
  !air kinematic viscosity (used in WAM)
  INTEGER, PARAMETER      :: ITAUMAX=200,JUMAX=200
  INTEGER, PARAMETER      :: IUSTAR=100,IALPHA=200, ILEVTAIL=50
  ! Dimensions of the tables for total stress and H.F. stress as a function
  ! of 2 or 3 variables (tables in C++, ST4_tables_ww3.cpp)
  REAL,    PARAMETER      :: UMAX    = 50.
  REAL,    PARAMETER      :: TAUWMAX = 2.2361 !SQRT(5.)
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
         SSINTHP, ZZ0RAT, ZZ0MAX, TAUWMAX, DELAB, ABMIN,    &
         WWNMEANP,                                          &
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
  !  Settings and constants for the C++ computations of INSIN4 and the
  !  TABU routines (St4TabGrid in ST4_ww3.h)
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
  PRIVATE :: ST4_SDS_GRID, ST4_SIN_GRID, ST4_MEAN, ST4_STRESS,         &
       ST4_SIN_GRID_SET, ST4_TAB_GRID, ST4_TAB_GRID_SET,         &
       ST4_TABLES_ERROR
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
    !/    04-Dec-2026 : Table TAUT of the grid in C++        ( version X.XX )
    !/    07-Dec-2026 : Single grid table (no IGRID)         ( version X.XX )
    !/    07-Dec-2026 : FLX5 in C++ (FLX5_ww3.cpp)          ( version X.XX )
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
    !       W3FLX5_HEIGHT_ERROR  Program abort for ZWND (FLX5 switch).
    !       ST4_TABLES_ERROR  Program abort without tables.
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
    !       with FLX5, section 5 (W3FLX5) is also done in C++ since
    !       07-Dec-2026 (FLX5_ww3.cpp). The table TAUT is owned by the C++
    !       code (ST4_tables_ww3.cpp, single grid).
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
    USE W3FLX5MD, ONLY: W3FLX5_HEIGHT_ERROR
    USE W3GDATMD, ONLY: ZZWND
#endif
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SPR4_CPP ( A, CG, WN, LLWS, U, UDIR, TAUWX, TAUWY,    &
           USTAR, USDIR, GRID, SIG, DDEN, ECOS, ESIN, TAUA, TAUADIR,   &
           DAIR, MEAN ) BIND(C, NAME='w3spr4_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_SIN_GRID, ST4_MEAN
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), WN(*), SIG(*), &
             DDEN(*), ECOS(*), ESIN(*)
        INTEGER(C_INT), INTENT(IN)       :: LLWS(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: U, UDIR, TAUWX, TAUWY,      &
             USTAR, USDIR, TAUA, TAUADIR, DAIR
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
        TYPE(ST4_MEAN), INTENT(INOUT)    :: MEAN
        INTEGER(C_INT)                   :: W3SPR4_CPP
      END FUNCTION W3SPR4_CPP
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
    INTEGER                 :: IWS(NSPEC), IERR
    REAL                    :: STRESS, STRESSDIR, DENSITY
    TYPE(ST4_SIN_GRID)      :: GRID
    TYPE(ST4_MEAN)          :: MEAN
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.-5. Mean parameters, Cd and z0 (CALC_USTAR, or W3FLX5 with FLX5),
    !       in C++ (sections 1 to 5 of the former code)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    IWS    = MERGE ( 1, 0, LLWS )
    MEAN   = ST4_MEAN ( 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. )
    STRESS    = 0.
    STRESSDIR = 0.
    DENSITY   = 0.
#ifdef W3_FLX5
    STRESS    = TAUA
    STRESSDIR = TAUADIR
    DENSITY   = DAIR
#endif
    IERR   = W3SPR4_CPP ( A, CG, WN, IWS, U, UDIR, TAUWX, TAUWY, USTAR, &
         USDIR, GRID, SIG(1:NK), DDEN, ECOS, ESIN, STRESS, STRESSDIR,  &
         DENSITY, MEAN )
#ifdef W3_FLX5
    IF ( IERR .EQ. 4 ) CALL W3FLX5_HEIGHT_ERROR ( ZZWND )
#endif
    IF ( IERR .NE. 0 ) CALL ST4_TABLES_ERROR ( 'W3SPR4', IERR )
    EMEAN   = MEAN%EMEAN
    FMEAN   = MEAN%FMEAN
    FMEAN1  = MEAN%FMEAN1
    WNMEAN  = MEAN%WNMEAN
    AMAX    = MEAN%AMAX
    FMEANWS = MEAN%FMEANWS
    DLWMEAN = MEAN%DLWMEAN
    USTAR   = MEAN%USTAR
    USDIR   = MEAN%USDIR
    CD      = MEAN%CD
    Z0      = MEAN%Z0
    CHARN   = MEAN%CHARN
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
    !/    04-Dec-2026 : Tables of the grid in C++            ( version X.XX )
    !/    07-Dec-2026 : Single grid tables (no IGRID)        ( version X.XX )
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
    !       ST4_TABLES_ERROR  Program abort without tables.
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
    !       with the tables TAUHFT and TAUHFT2 owned by the C++ code
    !       (ST4_tables_ww3.cpp, single grid). The possible bugs that are
    !       kept are documented in ST4_ww3.cpp.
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
           GRID, SIG, SIG2, DDEN, DDEN2, ECOS, ESIN, FWTABLE, STRESS,  &
           S, D, LLWS ) BIND(C, NAME='w3sin4_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_SIN_GRID, ST4_STRESS
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), K(*), SIG(*),  &
             SIG2(*), DDEN(*), DDEN2(*), ECOS(*), ESIN(*), FWTABLE(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: U, USTAR, DRAT, AS, USDIR,  &
             Z0
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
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
    INTEGER                 :: IWS(NSPEC), IERR
    TYPE(ST4_SIN_GRID)      :: GRID
    TYPE(ST4_STRESS)        :: STRESS
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Wind input in C++ (sections 1 to 3 of the former code). CD, IX, IY
    ! and BRLAMBDA are not used (as before)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    IERR   = W3SIN4_CPP ( A, CG, K, U, USTAR, DRAT, AS, USDIR, Z0, GRID, &
         SIG(1:NK), SIG2, DDEN, DDEN2, ECOS, ESIN, FWTABLE, STRESS, S, &
         D, IWS )
    IF ( IERR .GE. 2 ) CALL ST4_TABLES_ERROR ( 'W3SIN4', IERR )
    IF ( IERR .NE. 0 ) THEN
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
  !> @brief Initialization for source term routine: the tables in C++
  !>  (single grid), with the table file.
  !>
  !> @param[in] FNAME  Name of the table file.
  !>
  !> @author F. Ardhuin
  !> @author H. L. Tolman
  !> @date   07-Dec-2026
  !>
  SUBROUTINE INSIN4 ( FNAME )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |                         SHOM      |
    !/                  |            F. Ardhuin             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         07-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    30-Aug-2010 : Origination.                        ( version 3.14-Ifremer )
    !/    04-Dec-2026 : Sections 2 and 3 in C++ (ST4_ww3.cpp) ( version X.XX )
    !/    04-Dec-2026 : Tables owned by C++, table file      ( version X.XX )
    !/                  (ST4_tables_ww3.cpp), argument FLTABS
    !/                  replaced by the file name.
    !/    07-Dec-2026 : Single grid tables (no IGRID), all   ( version X.XX )
    !/                  tables and settings in the table file.
    !
    !  1. Purpose :
    !
    !     Initialization for source term routine: builds the tables in
    !     C++ (single grid, replacing earlier tables).
    !
    !  2. Method :
    !
    !     All tables are read from the table file if it was made with the
    !     same dimensions, settings and spectral grid (stored in the file),
    !     otherwise they are computed and the file is written. See
    !     ST4_tables_ww3.cpp.
    !
    !  3. Parameters :
    !
    !     ----------------------------------------------------------------
    !      FNAME     Char  I  Name of the table file.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      ST4_TABLES_INIT_CPP Func. C++ Tables (ST4_tables_ww3.cpp).
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Reading and writing of mod_def.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     - Allocation failure of the tables (abort).
    !     - Warning if the table file cannot be written (the tables are
    !       computed for each run).
    !
    !  7. Remarks :
    !
    !     - Called each time W3IOGR reads or writes the model definition
    !       file, which no longer contains the tables (since 04-Dec-2026).
    !     - The library writes no output; the messages are written here.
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
         SINTAILPAR
    USE W3ODATMD,  ONLY: NDSE, NDSO, IAPROC, NAPOUT, NAPERR
    USE W3SERVMD,  ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION ST4_TABLES_INIT_CPP ( GRID, SIGMAX, STRESS, SHELTER,    &
           SIG, TH, DSIP, ECOS, FNAME, LFNAME, RSTATUS, WSTATUS,       &
           REASON, LREASON ) BIND(C, NAME='st4_tables_init_cpp')
        IMPORT :: C_INT, C_FLOAT, C_CHAR, ST4_TAB_GRID
        INTEGER(C_INT), VALUE, INTENT(IN)  :: STRESS, SHELTER, LFNAME, &
             LREASON
        TYPE(ST4_TAB_GRID), INTENT(IN)     :: GRID
        REAL(C_FLOAT), VALUE, INTENT(IN)   :: SIGMAX
        REAL(C_FLOAT), INTENT(IN)          :: SIG(*), TH(*), DSIP(*),   &
             ECOS(*)
        CHARACTER(KIND=C_CHAR), INTENT(IN) :: FNAME(*)
        INTEGER(C_INT), INTENT(OUT)        :: RSTATUS, WSTATUS
        CHARACTER(KIND=C_CHAR), INTENT(OUT):: REASON(*)
        INTEGER(C_INT)                     :: ST4_TABLES_INIT_CPP
      END FUNCTION ST4_TABLES_INIT_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    CHARACTER(LEN=*), INTENT(IN) :: FNAME
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER, PARAMETER      :: LREASON = 200
    INTEGER                 :: RSTATUS, WSTATUS, I, LNAME
    CHARACTER(KIND=C_CHAR)  :: CNAME(LEN(FNAME)), CREASON(LREASON)
    CHARACTER(LEN=LREASON)  :: REASON
    TYPE(ST4_TAB_GRID)      :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.-3. Tables of the grid in C++ (former sections 1 to 3 and the TABU
    !       routines)
    !
    LNAME  = LEN_TRIM(FNAME)
    DO I=1, LEN(FNAME)
      CNAME(I) = FNAME(I:I)
    END DO
    CALL ST4_TAB_GRID_SET ( GRID )
    IF ( ST4_TABLES_INIT_CPP ( GRID, SIG(NK),                          &
         MERGE(1,0,SINTAILPAR(1).GT.0.5), MERGE(1,0,TTAUWSHELTER.GT.0),&
         SIG(1:NK), TH(1:NTH), DSIP(1:NK), ECOS, CNAME, LNAME,         &
         RSTATUS, WSTATUS, CREASON, LREASON ) .NE. 0 ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    DO I=1, LREASON
      REASON(I:I) = CREASON(I)
    END DO
    !
    ! 4.  Messages (RSTATUS: 0 read, 1 missing, 2 other dimensions or
    !     settings, 3 unreadable, 4 no NetCDF)
    !
    IF ( IAPROC .EQ. NAPOUT ) THEN
      IF ( RSTATUS.GE.1 .AND. RSTATUS.LE.3 .AND. WSTATUS.EQ.0 )        &
           WRITE (NDSO,900) FNAME(1:LNAME)
      IF ( RSTATUS.GE.2 .AND. RSTATUS.LE.3 )                           &
           WRITE (NDSO,901) TRIM(REASON)
    END IF
    IF ( WSTATUS.GT.0 .AND. IAPROC.EQ.NAPERR )                         &
         WRITE (NDSE,1001) FNAME(1:LNAME), TRIM(REASON)
    !
    RETURN
    !
    ! Formats
    !
900 FORMAT ( '  ST4 tables computed, written to ',A)
901 FORMAT ( '     (',A,')')
1000 FORMAT (/' *** WAVEWATCH III ERROR IN INSIN4 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST4_tables_ww3.cpp)'/)
1001 FORMAT (/' *** WAVEWATCH III WARNING IN INSIN4 :'/               &
         '     ST4 TABLE FILE NOT WRITTEN : ',A/                      &
         '     ',A/)
    !/
    !/ End of INSIN4 ----------------------------------------------------- /
    !/
  END SUBROUTINE INSIN4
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
    !/    04-Dec-2026 : Table TAUT of the grid in C++        ( version X.XX )
    !/    07-Dec-2026 : Single grid table (no IGRID)         ( version X.XX )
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
    !       ST4_TABLES_ERROR  Program abort without tables.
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
    !       04-Dec-2026, with the table TAUT owned by the C++ code
    !       (ST4_tables_ww3.cpp, single grid).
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
      FUNCTION CALC_USTAR_CPP ( WINDSPEED, TAUW, GRID, USTAR, Z0,      &
           CHARN ) BIND(C, NAME='calc_ustar_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_SIN_GRID
        REAL(C_FLOAT), VALUE, INTENT(IN) :: WINDSPEED, TAUW
        TYPE(ST4_SIN_GRID), INTENT(IN)   :: GRID
        REAL(C_FLOAT), INTENT(OUT)       :: USTAR, Z0, CHARN
        INTEGER(C_INT)                   :: CALC_USTAR_CPP
      END FUNCTION CALC_USTAR_CPP
    END INTERFACE
    !/
    REAL, intent(in) :: WINDSPEED,TAUW
    REAL, intent(out) :: USTAR, Z0, CHARN
    ! local variables
    TYPE(ST4_SIN_GRID)      :: GRID
    INTEGER                 :: IERR
    !
    ! Friction velocity in C++ (former code of this routine)
    !
    CALL ST4_SIN_GRID_SET ( GRID )
    IERR   = CALC_USTAR_CPP ( WINDSPEED, TAUW, GRID, USTAR, Z0, CHARN )
    IF ( IERR .NE. 0 ) CALL ST4_TABLES_ERROR ( 'CALC_USTAR', IERR )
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
    !/    04-Dec-2026 : Tables of the grid in C++            ( version X.XX )
    !/    07-Dec-2026 : Single grid tables (no IGRID)        ( version X.XX )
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
    !       ST4_TABLES_ERROR  Program abort without tables.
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
    !       with the lookup tables of INSIN4 owned by the C++ code since
    !       04-Dec-2026 (ST4_tables_ww3.cpp, single grid). The possible
    !       bugs that are kept are documented in ST4_ww3.cpp.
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
         SSDSDTH, SSDSBM, AAIRCMIN, NKHS, NKD, NDTAB,      &
         DSIP, SSDSBRF1, XFR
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
           DLWMEAN, GRID, SIG, DDEN, DSIP, ECOS, ESIN, SRHS, DDIAG,    &
           BRLAMBDA, WHITECAP ) BIND(C, NAME='w3sds4_cpp')
        IMPORT :: C_INT, C_FLOAT, ST4_SDS_GRID
        REAL(C_FLOAT), INTENT(IN)        :: A(*), K(*), CG(*), SIG(*),  &
             DDEN(*), DSIP(*), ECOS(*), ESIN(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: USTAR, USDIR, DEPTH, DAIR,  &
             DLWMEAN
        TYPE(ST4_SDS_GRID), INTENT(IN)   :: GRID
        REAL(C_FLOAT), INTENT(INOUT)     :: SRHS(*), DDIAG(*),          &
             BRLAMBDA(*), WHITECAP(*)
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
    INTEGER                 :: IERR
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
    GRID%NSAT     = 2*(NTH/2-1)+1   ! dimensions of the tables in C++
    GRID%LDIKTAB  = NK
    GRID%LDCUMULW = NSPEC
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
         GRID, SIG(1:NK), DDEN, DSIP(1:NK), ECOS, ESIN, SRHS, DDIAG,   &
         BRLAMBDA, WHITECAP )
    IF ( IERR .GE. 2 ) CALL ST4_TABLES_ERROR ( 'W3SDS4', IERR )
    IF ( IERR .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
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
    !/    04-Dec-2026 : Increments of the tables in C++      ( version X.XX )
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
    !/    04-Dec-2026 : Dimensions of the tables in C++      ( version X.XX )
    !/
    USE CONSTANTS, ONLY: GRAV, KAPPA, RADE
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, SSDSDTH, SSDSCOS,   &
         SSDSC, SSDSBRF1, SSDSBCK, SSDSBINT, SSDSPBK,  &
         SSDSABK, SSDSHCK, NKHS, NKD, NDTAB, AALPHA,   &
         BBETA, ZZALP, ZZ0MAX, ZZWND
    !/
    IMPLICIT NONE
    !/
    TYPE(ST4_TAB_GRID), INTENT(OUT) :: GRID
    !/
    GRID%NK       = NK
    GRID%NTH      = NTH
    GRID%NSPEC    = NSPEC
    GRID%NSAT     = 2*(NTH/2-1)+1   ! former dimensions in W3DIMS
    GRID%LDIKTAB  = NK
    GRID%NDTAB    = NDTAB
    GRID%NKHS     = NKHS
    GRID%NKD      = NKD
    GRID%NKHI     = NKHI
    GRID%FAC_KD2  = FAC_KD2
    GRID%LDCUMULW = NSPEC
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
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Program abort if the C++ tables are missing or do not match
  !>  the settings, or if tables with other settings were stored.
  !>
  !> @param[in] ROUTINE  Name of the calling routine.
  !> @param[in] IERR     Return code of the C++ routine (2 tables missing
  !>                     or not consistent, 3 tables with other settings
  !>                     stored, more than one grid with ST4).
  !>
  !> @author H. L. Tolman  @date 07-Dec-2026
  !>
  SUBROUTINE ST4_TABLES_ERROR ( ROUTINE, IERR )
    !/
    !/    04-Dec-2026 : Origination.                        ( version X.XX )
    !/    07-Dec-2026 : Single grid tables (no IGRID), more  ( version X.XX )
    !/                  than one grid with ST4 (IERR = 3).
    !/
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    CHARACTER(LEN=*), INTENT(IN) :: ROUTINE
    INTEGER, INTENT(IN)          :: IERR
    !/
    IF ( IERR .EQ. 3 ) THEN
      WRITE (NDSE,1001) ROUTINE
    ELSE
      WRITE (NDSE,1000) ROUTINE
    END IF
    CALL EXTCDE ( 1 )
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN ',A,' :'/                  &
         '     ST4 TABLES NOT INITIALIZED (INSIN4) OR NOT',          &
         ' CONSISTENT WITH THE GRID'/)
1001 FORMAT (/' *** WAVEWATCH III ERROR IN ',A,' :'/                  &
         '     MODEL DEFINITION FILES WITH DIFFERENT ST4 SETTINGS',  &
         ' WERE READ'/                                               &
         '     THE ST4 TABLES ARE FOR A SINGLE GRID ONLY'/)
    !/
  END SUBROUTINE ST4_TABLES_ERROR


END MODULE W3SRC4MD
