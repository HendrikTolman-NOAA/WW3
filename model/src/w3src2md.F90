!> @file
!> @brief Contains MODULE W3SRC2MD.
!>
!> @author H. L. Tolman  @date 29-May-2009
!>

#include "w3macros.h"
!>
!> @brief Tolman and Chalikov (1996) input and dissipation source terms.
!>
!> @details Computations in C++ (ST2_ww3.cpp), including the
!>  interpolation table.
!>
!> @author H. L. Tolman  @date 29-May-2009
!>
!/ ------------------------------------------------------------------- /
MODULE W3SRC2MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         29-May-2009 |
  !/                  +-----------------------------------+
  !/
  !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
  !/    21-Feb-2004 : Multiple model version.             ( version 3.06 )
  !/    03-Jul-2006 : Extract stress computation.         ( version 3.09 )
  !/    13-Apr-2007 : EMEAN in W3SPR2 par list.           ( version 3.11 )
  !/    29-May-2009 : Preparing distribution version.     ( version 3.14 )
  !/    03-Dec-2026 : Computations in C++ (ST2_ww3.cpp).  ( version X.XX )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Tolman and Chalikov (1996) input and dissipation source terms.
  !     Bundled with interpolation tables.
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      ST2_GRID  Type  Private  Settings and constants for the C++
  !                               computations (St2Grid in ST2_ww3.h).
  !      ST2_MEAN  Type  Private  Mean parameters of W3SPR2_CPP
  !                               (St2MeanParameters in ST2_ww3.h).
  !     ----------------------------------------------------------------
  !
  !     The interpolation table for the wind-wave interaction parameter
  !     (formerly BETATB, DSIGA, DDRAG, NRSIGA, NRDRAG, SIGAMX and DRAGMX)
  !     is owned by the C++ code since 03-Dec-2026 (ST2_ww3.cpp).
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SPR2    Subr. Public   Mean parameters from spectrum.
  !      W3SIN2    Subr. Public   Input source term.
  !      W3SDS2    Subr. Public   Dissipation source term.
  !      INPTAB    Subr. Public   Interpolation table for wind-wave
  !                               interaction parameter.
  !      ST2_GRID_SET Subr. Private Settings for the C++ computations.
  !      ST2_ABORT Subr. Private  Error message and program abort.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !      EXTCDE    Subr. W3SERVMD Program abort.
  !      w3spr2_cpp, w3sin2_cpp, w3sds2_cpp, inptab_cpp
  !                Func. C++      Computations (ST2_ww3.cpp).
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     - The computations of W3SPR2, W3SIN2, W3SDS2 and INPTAB (with
  !       W3BETA) are done in C++ (ST2_ww3.cpp, declared in ST2_ww3.h)
  !       since 03-Dec-2026. The changes and the possible bugs that are
  !       kept are documented in ST2_ww3.cpp.
  !
  !  6. Switches :
  !
  !       None (the S and T switch code is removed with the conversion
  !       to C++).
  !
  !  7. Source code :
  !
  !/ ------------------------------------------------------------------- /
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  IMPLICIT NONE
  !/
  PUBLIC
  !/
  !/ Settings, constants and mean parameters for the C++ computations
  !/ (structures St2Grid and St2MeanParameters in ST2_ww3.h)
  !/
  TYPE, BIND(C) :: ST2_GRID
    INTEGER(C_INT) :: NK, NTH, NSPEC
    REAL(C_FLOAT)  :: DTH, XFR, FTE, FTF, FTWN, FTTR, FPIMIN, ZWIND,    &
         FACTI1, FACTI2, FSWELL, XFH, XF1, XF2, SDSALN,     &
         CDSA0, CDSA1, CDSA2, CDSB0, CDSB1, CDSB2, CDSB3,   &
         GRAV, TPI, TPIINV, G2PI3I, G1PI1I
  END TYPE ST2_GRID
  !
  TYPE, BIND(C) :: ST2_MEAN
    REAL(C_FLOAT)  :: EMEAN, FMEAN, WNMEAN, AMAX, FP
  END TYPE ST2_MEAN
  !
  PRIVATE :: ST2_GRID, ST2_MEAN, ST2_GRID_SET, ST2_ABORT
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Calculate mean wave parameters for the use in the source term
  !>  routines (Tolman and Chalikov).
  !>
  !> @param[in]  A      Action density spectrum.
  !> @param[in]  CG     Group velocities.
  !> @param[in]  WN     Wavenumbers.
  !> @param[in]  DEPTH  Water depth.
  !> @param[in]  FPI    Peak input frequency.
  !> @param[in]  U      Wind speed.
  !> @param[in]  USTAR  Friction velocity.
  !> @param[out] EMEAN  Total energy (variance).
  !> @param[out] FMEAN  Mean frequency.
  !> @param[out] WNMEAN Mean wavenumber.
  !> @param[out] AMAX   Maximum of action spectrum.
  !> @param[out] ALFA   Phillips' constant.
  !> @param[out] FP     Peak frequency.
  !>
  !> @author H. L. Tolman
  !> @author D. Chalikov
  !> @date   13-Apr-2007
  !>
  SUBROUTINE W3SPR2 (A, CG, WN, DEPTH, FPI, U, USTAR,             &
       EMEAN, FMEAN, WNMEAN, AMAX, ALFA, FP )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |            D.Chalikov             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         13-Apr-2007 |
    !/                  +-----------------------------------+
    !/
    !/    06-Dec-1996 : Final version 1.18 / FORTRAN 77 version.
    !/    16-Nov-1999 : Add itteration to section 5. for removal of W3APR2.
    !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    21-Dec-2004 : Multiple model version.             ( version 3.06 )
    !/    03-Jul-2006 : Extract stress computation.         ( version 3.09 )
    !/    13-Apr-2007 : EMEAN in parameter list.            ( version 3.11 )
    !/    03-Dec-2026 : Computation in C++ (ST2_ww3.cpp).   ( version X.XX )
    !
    !  1. Purpose :
    !
    !     Calculate mean wave parameters for the use in the source term
    !     routines. (Tolman and Chalikov)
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
    !       DEPTH   Real  I   Water depth.
    !       FPI     Real  I   Peak input frequency.
    !       U       Real  I   Wind speed.
    !       USTAR   Real  I   Friction velocity.
    !       EMEAN   Real  O   Total energy (variance).
    !       FMEAN   Real  O   Mean frequency.
    !       WNMEAN  Real  O   Mean wavenumber.
    !       AMAX    Real  O   Maximum of action spectrum.
    !       ALFA    R.A.  O   Phillips' constant.
    !       FP      Real  O   Peak frequency.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      w3spr2_cpp Func. C++     Computation (ST2_ww3.cpp).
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
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SPR2_CPP, ST2_ww3.cpp) since 03-Dec-2026.
    !       DEPTH and U are not used (as before).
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
    USE W3GDATMD, ONLY: NK, NTH, SIG, DDEN
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE W3SPR2_CPP ( A, CG, WN, FPI, USTAR, GRID, SIG, DDEN,  &
           MEAN, ALFA ) BIND(C, NAME='w3spr2_cpp')
        IMPORT :: C_FLOAT, ST2_GRID, ST2_MEAN
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), WN(*), SIG(*), &
             DDEN(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: FPI, USTAR
        TYPE(ST2_GRID), INTENT(IN)       :: GRID
        TYPE(ST2_MEAN), INTENT(OUT)      :: MEAN
        REAL(C_FLOAT), INTENT(OUT)       :: ALFA(*)
      END SUBROUTINE W3SPR2_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), WN(NK), DEPTH,    &
         FPI, U, USTAR
    REAL, INTENT(OUT)       :: EMEAN, FMEAN, WNMEAN, AMAX,          &
         ALFA(NK), FP
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    TYPE(ST2_GRID)          :: GRID
    TYPE(ST2_MEAN)          :: MEAN
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Mean parameters in C++ (sections 1 to 4 of the former code)
    !
    CALL ST2_GRID_SET ( GRID )
    CALL W3SPR2_CPP ( A, CG, WN, FPI, USTAR, GRID, SIG(1:NK), DDEN,   &
         MEAN, ALFA )
    EMEAN  = MEAN%EMEAN
    FMEAN  = MEAN%FMEAN
    WNMEAN = MEAN%WNMEAN
    AMAX   = MEAN%AMAX
    FP     = MEAN%FP
    !
    RETURN
    !/
    !/ End of W3SPR2 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SPR2
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Calculate input source term.
  !>
  !> @param[in]  A    Action density spectrum (1-D).
  !> @param[in]  CG   Group velocities for k-axis of spectrum.
  !> @param[in]  K    Wavenumber for entire spectrum (1-D).
  !> @param[in]  U    Wind speed at reference height.
  !> @param[in]  UDIR Direction of U.
  !> @param[in]  CD   Drag coefficient at wind level ZWIND.
  !> @param[in]  Z0   Corresponding z0.
  !> @param[out] FPI  Input 'peak' frequency.
  !> @param[out] S    Source term (1-D version).
  !> @param[out] D    Diagonal term of derivative (1-D version).
  !>
  !> @author H. L. Tolman
  !> @author D. Chalikov
  !> @date   21-Feb-2004
  !>
  SUBROUTINE W3SIN2 ( A, CG, K, U, UDIR, CD, Z0, FPI, S, D )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |            D.Chalikov             |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         21-Feb-2004 |
    !/                  +-----------------------------------+
    !/
    !/    14-Jan-1997 : Final FORTRAN 77                    ( version 1.18 )
    !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    21-Feb-2004 : Multiple model version.             ( version 3.06 )
    !/    03-Dec-2026 : Computation in C++ (ST2_ww3.cpp).   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Calculate input source term.
    !
    !  2. Method :
    !
    !     Tolman and Chalikov (1996), see manual.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action density spectrum (1-D).
    !       CG      R.A.  I   Group velocities for k-axis of spectrum.
    !       K       R.A.  I   Wavenumber for entire spectrum (1-D).
    !       U       Real  I   Wind speed at reference height.
    !       UDIR    Real  I   Direction of U.
    !       CD      Real  I   Drag coefficient at wind level ZWIND.
    !       Z0      Real  I   Corresponding z0.
    !       FPI     R.A.  O   Input 'peak' frequency.
    !       S       R.A.  O   Source term (1-D version).
    !       D       R.A.  O   Diagonal term of derivative (1-D version).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      w3sin2_cpp Func. C++     Computation (ST2_ww3.cpp).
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
    !  7. Remarks :
    !
    !     - Actual height of wind speed does not need to be 10 m, but is
    !       given by ZWIND.
    !     - Abs(cos) > 0.0087 to asure continuity in beta. Corresponds
    !       to shift of up to half a degree.
    !     - Computed in C++ (W3SIN2_CPP, ST2_ww3.cpp) since 03-Dec-2026,
    !       with the interpolation table of the C++ code.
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
    USE W3GDATMD, ONLY: NK, NSPEC, SIG, SIG2, DDEN, ESIN, ECOS
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SIN2_CPP ( A, CG, K, U, UDIR, CD, Z0, GRID, SIG,      &
           SIG2, DDEN, ECOS, ESIN, FPI, S, D )                        &
           BIND(C, NAME='w3sin2_cpp')
        IMPORT :: C_INT, C_FLOAT, ST2_GRID
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), K(*), SIG(*),  &
             SIG2(*), DDEN(*), ECOS(*), ESIN(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: U, UDIR, CD, Z0
        TYPE(ST2_GRID), INTENT(IN)       :: GRID
        REAL(C_FLOAT), INTENT(OUT)       :: FPI, S(*), D(*)
        INTEGER(C_INT)                   :: W3SIN2_CPP
      END FUNCTION W3SIN2_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), K(NSPEC), U, UDIR, &
         CD, Z0
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC), FPI
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    TYPE(ST2_GRID)          :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Input source term and FPI in C++ (sections 1 to 4 of the former
    ! code)
    !
    CALL ST2_GRID_SET ( GRID )
    IF ( W3SIN2_CPP ( A, CG, K, U, UDIR, CD, Z0, GRID, SIG(1:NK),     &
         SIG2, DDEN, ECOS, ESIN, FPI, S, D ) .NE. 0 )                 &
         CALL ST2_ABORT ( 'W3SIN2' )
    !
    RETURN
    !/
    !/ End of W3SIN2 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SIN2
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Calculate whitecapping source term and diagonal term of derivative.
  !>
  !> @param[in]  A     Input action density spectrum.
  !> @param[in]  CG    Group velocity array.
  !> @param[in]  K     Wavenumber array.
  !> @param[in]  FPI   'Peak frequency' of input (rad/s).
  !> @param[in]  USTAR Friction velocity (m/s).
  !> @param[in]  ALFA  Phillips' constant.
  !> @param[out] S     Source term (1-D version).
  !> @param[out] D     Diagonal term of derivative (1-D version).
  !>
  !> @author H. L. Tolman  @date 21-Feb-2004
  !>
  SUBROUTINE W3SDS2 (A, CG, K, FPI, USTAR, ALFA, S, D)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         21-Feb-2004 |
    !/                  +-----------------------------------+
    !/
    !/    12-Jun-1996 : Final FORTRAN 77                    ( version 1.18 )
    !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    23-Apr-2002 : Erick Rogers' fix                   ( version 2.19 )
    !/    21-Feb-2004 : Multiple model version.             ( version 3.06 )
    !/    03-Dec-2026 : Computation in C++ (ST2_ww3.cpp).   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Calculate whitecapping source term and diagonal term of der.
    !
    !  2. Method :
    !
    !     Tolman and Chalikov (1995).
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.   I   Input action density spectrum.
    !       CG      R.A.   I   Group velocity array.
    !       K       R.A.   I   Wavenumber array.
    !       FPI     Real   I   'Peak frequency' of input (rad/s).
    !       USTAR   Real   I   Friction velocity (m/s).
    !       ALFA    R.A.   I   Phillips' constant.
    !       S       R.A.   O   Source term (1-D version).
    !       D       R.A.   O   Diagonal term of derivative (1-D version).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      w3sds2_cpp Func. C++     Computation (ST2_ww3.cpp).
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
    !  7. Remarks :
    !
    !     - Computed in C++ (W3SDS2_CPP, ST2_ww3.cpp) since 03-Dec-2026.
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
    USE W3GDATMD, ONLY: NK, NTH, SIG, DDEN
    !
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SDS2_CPP ( A, CG, K, FPI, USTAR, ALFA, GRID, SIG,     &
           DDEN, S, D ) BIND(C, NAME='w3sds2_cpp')
        IMPORT :: C_INT, C_FLOAT, ST2_GRID
        REAL(C_FLOAT), INTENT(IN)        :: A(*), CG(*), K(*), ALFA(*), &
             SIG(*), DDEN(*)
        REAL(C_FLOAT), VALUE, INTENT(IN) :: FPI, USTAR
        TYPE(ST2_GRID), INTENT(IN)       :: GRID
        REAL(C_FLOAT), INTENT(OUT)       :: S(*), D(*)
        INTEGER(C_INT)                   :: W3SDS2_CPP
      END FUNCTION W3SDS2_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), K(NK), FPI,       &
         USTAR, ALFA(NK)
    REAL, INTENT(OUT)       :: S(NTH,NK), D(NTH,NK)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    TYPE(ST2_GRID)          :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Dissipation source term in C++ (sections 1 to 3 of the former
    ! code, SIG(1:NK+1) as SIG(NK+1) is used)
    !
    CALL ST2_GRID_SET ( GRID )
    IF ( W3SDS2_CPP ( A, CG, K, FPI, USTAR, ALFA, GRID, SIG(1:NK+1),  &
         DDEN, S, D ) .NE. 0 ) CALL ST2_ABORT ( 'W3SDS2' )
    !
    RETURN
    !/
    !/ End of W3SDS2 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SDS2
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Generate an interpolation table for the air-sea interaction
  !>  parameter of Chalikov and Belevich (1993).
  !>
  !> @details The size of the table is set in parameter statements,
  !>  the range is set by the input parameters of this routine. The first
  !>  counter of the table corresponds to the nondimensional frequency
  !>
  !> @verbatim
  !>                  SIGMA Ul
  !>        SIGA  =  ----------  COS ( THETA - THETA     )           (1)
  !>                     g                          wind
  !> @endverbatim
  !>
  !>  The second counter of the table represents the drag coefficient.
  !>  The maximum values of both parameters are passed to the routine
  !>  through the parameter list.
  !>
  !> @author H. L. Tolman  @date 21-Feb-2004
  !>
  SUBROUTINE INPTAB
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         21-Feb-2004 |
    !/                  +-----------------------------------+
    !/
    !/    03-Jun-1996 : Final version 1.18 / FORTRAN 77 version.
    !/    06-Dec-1999 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    21-Feb-2004 : Multiple model version.             ( version 3.06 )
    !/    03-Dec-2026 : Table computed in C++ (ST2_ww3.cpp). ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Generate an interpolation table for the air-sea interaction
    !     parameter of Chalikov and Belevich (1993).
    !
    !  2. Method :
    !
    !     The size of the table is set in parameter statements, the range
    !     is set by the input parameters of this routine. The first counter
    !     of the table corresponds to the nondimensional frequency
    !
    !                  SIGMA Ul
    !        SIGA  =  ----------  COS ( THETA - THETA     )           (1)
    !                     g                          wind
    !
    !     The second counter of the table represents the drag coefficient.
    !     The maximum values of both parameters are passed to the routine
    !     through the parameter list.
    !
    !  3. Parameters :
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      inptab_cpp Func. C++     Computation of the table
    !                               (ST2_ww3.cpp, with W3BETA).
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Model definition IO routine.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     None.
    !
    !  7. Remarks :
    !
    !     - The table is computed and owned by the C++ code (INPTAB_CPP,
    !       ST2_ww3.cpp) since 03-Dec-2026; the former embedded function
    !       W3BETA is translated there as well. The table is the same for
    !       all grids.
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
      FUNCTION INPTAB_CPP ( ) BIND(C, NAME='inptab_cpp')
        IMPORT :: C_INT
        INTEGER(C_INT)                   :: INPTAB_CPP
      END FUNCTION INPTAB_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! Table in C++ (sections 1 and 2 of the former code)
    !
    IF ( INPTAB_CPP ( ) .NE. 0 ) CALL ST2_ABORT ( 'INPTAB' )
    !
    RETURN
    !/
    !/ End of INPTAB ----------------------------------------------------- /
    !/
  END SUBROUTINE INPTAB
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Settings and constants for the C++ computations.
  !>
  !> @param[out] GRID  Settings and constants (St2Grid in ST2_ww3.h).
  !>
  !> @author H. L. Tolman  @date 03-Dec-2026
  !>
  SUBROUTINE ST2_GRID_SET ( GRID )
    !/
    !/    03-Dec-2026 : Origination.                        ( version X.XX )
    !/
    USE CONSTANTS, ONLY: GRAV, TPI, TPIINV, G2PI3I, G1PI1I
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, FTE, FTF, FTWN,   &
         FTTR, FPIMIN, ZWIND, FACTI1, FACTI2, FSWELL, &
         XFH, XF1, XF2, SDSALN, CDSA0, CDSA1, CDSA2,  &
         CDSB0, CDSB1, CDSB2, CDSB3
    !/
    IMPLICIT NONE
    !/
    TYPE(ST2_GRID), INTENT(OUT) :: GRID
    !/
    GRID%NK     = NK
    GRID%NTH    = NTH
    GRID%NSPEC  = NSPEC
    GRID%DTH    = DTH
    GRID%XFR    = XFR
    GRID%FTE    = FTE
    GRID%FTF    = FTF
    GRID%FTWN   = FTWN
    GRID%FTTR   = FTTR
    GRID%FPIMIN = FPIMIN
    GRID%ZWIND  = ZWIND
    GRID%FACTI1 = FACTI1
    GRID%FACTI2 = FACTI2
    GRID%FSWELL = FSWELL
    GRID%XFH    = XFH
    GRID%XF1    = XF1
    GRID%XF2    = XF2
    GRID%SDSALN = SDSALN
    GRID%CDSA0  = CDSA0
    GRID%CDSA1  = CDSA1
    GRID%CDSA2  = CDSA2
    GRID%CDSB0  = CDSB0
    GRID%CDSB1  = CDSB1
    GRID%CDSB2  = CDSB2
    GRID%CDSB3  = CDSB3
    GRID%GRAV   = GRAV
    GRID%TPI    = TPI
    GRID%TPIINV = TPIINV
    GRID%G2PI3I = G2PI3I
    GRID%G1PI1I = G1PI1I
    !/
  END SUBROUTINE ST2_GRID_SET
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Error message and program abort for an allocation failure
  !>  in the C++ computations.
  !>
  !> @param[in]  NAME  Name of the calling routine.
  !>
  !> @author H. L. Tolman  @date 03-Dec-2026
  !>
  SUBROUTINE ST2_ABORT ( NAME )
    !/
    !/    03-Dec-2026 : Origination.                        ( version X.XX )
    !/
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    CHARACTER(LEN=*), INTENT(IN) :: NAME
    !/
    WRITE (NDSE,1000) NAME
    CALL EXTCDE ( 1 )
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN ',A,' :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST2_ww3.cpp)'/)
    !/
  END SUBROUTINE ST2_ABORT
  !/
  !/ End of module W3SRC2MD -------------------------------------------- /
  !/
END MODULE W3SRC2MD
