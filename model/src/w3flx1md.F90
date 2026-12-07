!> @file
!> @brief Flux/stress computations according to Wu (1980).
!>
!> @author H. L. Tolman
!> @date   29-May-2009
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Flux/stress computations according to Wu (1980).
!>
!> @author H. L. Tolman
!> @date   29-May-2009
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3FLX1MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         29-May-2009 |
  !/                  +-----------------------------------+
  !/
  !/    03-Jul-2006 : Origination.                        ( version 3.09 )
  !/    29-May-2009 : Preparing distribution version.     ( version 3.14 )
  !/    07-Dec-2026 : Computation in C++ (FLX1_ww3.cpp)   ( version X.XX )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Flux/stress computations according to Wu (1980)
  !
  !  2. Variables and types :
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3FLX1    Subr. Public   Stresses according to Wu (1980).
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
  !     - The computation of W3FLX1 is done in C++ (W3FLX1_CPP,
  !       FLX1_ww3.cpp, declared in FLX1_ww3.h) since 07-Dec-2026. The
  !       possible bugs that are kept are documented in FLX1_ww3.cpp.
  !     - Originally used with source term !/ST1.
  !
  !  6. Switches :
  !
  !     !/S  Enable subroutine tracing.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  PUBLIC
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief FLux/stress computations according to Wu (1980).
  !>
  !> @param[inout] ZWND Wind height.
  !> @param[inout] U10  Wind speed.
  !> @param[inout] U10D Wind direction.
  !> @param[inout] UST  Friction velocity.
  !> @param[inout] USTD Direction of friction velocity.
  !> @param[inout] Z0   Z0 in profile law.
  !> @param[inout] CD   Drag coefficient.
  !>
  !> @author H. L. Tolman
  !> @date   03-Jul-2006
  !>
  SUBROUTINE W3FLX1 ( ZWND, U10, U10D, UST, USTD, Z0, CD )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         03-Jul-2006 |
    !/                  +-----------------------------------+
    !/
    !/    03-Jul-2006 : Origination.                        ( version 3.09 )
    !/    07-Dec-2026 : Computation in C++ (FLX1_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     FLux/stress computations according to Wu (1980)
    !
    !  2. Method :
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       ZWND    Real   I   Wind height.
    !       U10     Real   I   Wind speed.
    !       U10D    Real   I   Wind direction.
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
    !      W3FLX1_CPP Func. C++     Computation (FLX1_ww3.cpp).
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
    !     - Computed in C++ (W3FLX1_CPP, FLX1_ww3.cpp) since 07-Dec-2026.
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
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3FLX1_CPP ( ZWND, U10, U10D, UST, USTD, Z0, CD )      &
           BIND(C, NAME='w3flx1_cpp')
        IMPORT :: C_INT, C_FLOAT
        REAL(C_FLOAT), VALUE, INTENT(IN) :: ZWND, U10, U10D
        REAL(C_FLOAT), INTENT(OUT)       :: UST, USTD, Z0, CD
        INTEGER(C_INT)                   :: W3FLX1_CPP
      END FUNCTION W3FLX1_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: ZWND, U10, U10D
    REAL, INTENT(OUT)       :: UST, USTD, Z0, CD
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
    CALL STRACE (IENT, 'W3FLX1')
#endif
    !
    ! 1.-2. Test of the wind height and computation in C++ (former code
    !       of this routine)
    !
    IF ( W3FLX1_CPP ( ZWND, U10, U10D, UST, USTD, Z0, CD ) .NE. 0 ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) ZWND
      CALL EXTCDE (1)
    END IF
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3STR1 : '/               &
         '     HIGHT OF WIND SHOULD BE 10m IN THIS APPRACH '/   &
         '     ZWND =',F8.2,'m'/)
    !/
    !/ End of W3FLX1 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3FLX1
  !/
  !/ End of module INFLX1MD -------------------------------------------- /
  !/
END MODULE W3FLX1MD
