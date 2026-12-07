!> @file
!> @brief FLux/stress computations according Tolman and Chalikov (1996).
!>
!> @author H. L. Tolman
!> @date   20-Apr-2010
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief FLux/stress computations according Tolman and Chalikov (1996).
!>
!> @details Cap on flux added compared to W3FLX2.
!>
!> @author H. L. Tolman
!> @date   20-Apr-2010
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3FLX3MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         20-Apr-2010 |
  !/                  +-----------------------------------+
  !/
  !/    05-Jul-2006 : Origination.                        ( version 3.09 )
  !/    29-May-2009 : Preparing distribution version.     ( version 3.14 )
  !/    20-Apr-2010 : Fix INTENT of UST.                ( version 3.14.1 )
  !/    07-Dec-2026 : Computation in C++ (FLX3_ww3.cpp)   ( version X.XX )
  !/
  !/    Copyright 2009-2010 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     FLux/stress computations according Tolman and Chalikov (1996).
  !     Cap on flux added compared to W3FLX2.
  !
  !  2. Variables and types :
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3FLX3    Subr. Public   Stresses according to TC (1996).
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
  !     - The computation of W3FLX3 is done in C++ (W3FLX3_CPP,
  !       FLX3_ww3.cpp, declared in FLX3_ww3.h) since 07-Dec-2026. The
  !       possible bugs that are kept are documented in FLX3_ww3.cpp.
  !     - Originally used with source term !/ST2.
  !
  !  6. Switches :
  !
  !     !/S  Enable subroutine tracing.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  PUBLIC
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief FLux/stress computations according Tolman and Chalikov (1996).
  !>
  !> @details Cap on flux added compared to W3FLX2.
  !>
  !> @param[in]    ZWIND Height of wind.
  !> @param[in]    DEPTH Depth.
  !> @param[in]    FP    Peak frequency.
  !> @param[in]    U     Wind speed.
  !> @param[in]    UDIR  Wind direction.
  !> @param[inout] UST   Friction velocity.
  !> @param[out]   USTD  Direction of friction velocity.
  !> @param[out]   Z0    Z0 in profile law.
  !> @param[out]   CD    Drag coefficient.
  !>
  !> @author H. L. Tolman
  !> @date   10-Jan-2014
  !>
  SUBROUTINE W3FLX3 ( ZWIND, DEPTH, FP, U, UDIR, UST, USTD, Z0, CD )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         10-Jan-2014 |
    !/                  +-----------------------------------+
    !/
    !/    05-Jul-2006 : Origination.                        ( version 3.09 )
    !/    20-Apr-2010 : Fix INTENT of UST.                ( version 3.14.1 )
    !/    10-Jan-2014 : Add max on division by UST          ( version 4.18 )
    !/                  (This was already done for W3FLX2 on 16 Sep 2011)
    !/    10-Jan-2014 : Add a min value for FP              ( version 4.18 )
    !/    07-Dec-2026 : Computation in C++ (FLX3_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     FLux/stress computations according Tolman and Chalikov (1996).
    !     Cap on flux added compared to W3FLX2.
    !
    !  2. Method :
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       ZWIND   Real   I   Hight of wind.
    !       DEPTH   Real   I   Depth.
    !       FP      Real   I   Peak frequency.
    !       U       Real   I   Wind speed.
    !       UDIR    Real   I   Wind direction.
    !       UST     Real   O   Friction velocity.
    !       USTD    Real   0   Direction of friction velocity.
    !       Z0      Real   O   z0 in profile law.
    !       CD      Real   O   Drag coefficient.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3FLX3_CPP Subr. C++     Computation (FLX3_ww3.cpp).
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !       None.
    !
    !  7. Remarks :
    !
    !     - Computed in C++ (W3FLX3_CPP, FLX3_ww3.cpp) since 07-Dec-2026.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: TPI, GRAV
    USE W3GDATMD, ONLY: NITTIN, CINXSI, CD_MAX, CAP_ID
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    USE W3DISPMD, ONLY: DSIE, N1MAX, EWN1
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE W3FLX3_CPP ( ZWIND, DEPTH, FP, U, UDIR, UST, USTD, Z0, &
           CD, NITTIN, CINXSI, CD_MAX, CAP_ID, TPI, GRAV, EWN1, DSIE,  &
           N1MAX ) BIND(C, NAME='w3flx3_cpp')
        IMPORT :: C_INT, C_FLOAT
        REAL(C_FLOAT), VALUE, INTENT(IN) :: ZWIND, DEPTH, FP, U, UDIR,  &
             CINXSI, CD_MAX, TPI, GRAV, DSIE
        INTEGER(C_INT), VALUE, INTENT(IN):: NITTIN, CAP_ID, N1MAX
        REAL(C_FLOAT), INTENT(INOUT)     :: UST, USTD, Z0, CD
        REAL(C_FLOAT), INTENT(IN)        :: EWN1(*)
      END SUBROUTINE W3FLX3_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: ZWIND, DEPTH, FP, U, UDIR
    REAL, INTENT(INOUT)     :: UST
    REAL, INTENT(OUT)       :: USTD, Z0, CD
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3FLX3')
#endif
    !
    ! 1.-3. Peak phase velocity, itterative stress computation and cap in
    !       C++ (former code of this routine)
    !
    CALL W3FLX3_CPP ( ZWIND, DEPTH, FP, U, UDIR, UST, USTD, Z0, CD,    &
         NITTIN, CINXSI, CD_MAX, CAP_ID, TPI, GRAV, EWN1, DSIE, N1MAX )
    !
    RETURN
    !
    ! Formats
    !
    !/
    !/ End of W3FLX3 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3FLX3
  !/
  !/ End of module W3FLX3MD -------------------------------------------- /
  !/
END MODULE W3FLX3MD
