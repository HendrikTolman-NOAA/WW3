!> @file
!> @brief Contains MODULE W3SWLMD, for swell dissipation source term.
!>
!> @author H. L. Tolman  @date 21-Nov-2011
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Source term module for swell dissipation.
!>
!> @details Source term for swell dissipation based on different
!>  physics that can be independently selected from the input
!>  and whitecapping dissipation terms in the model setup.
!>
!> @author H. L. Tolman  @date 21-Nov-2011
!>
MODULE W3SWLDMD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  +-----------------------------------+
  !/
  !/    21-Nov-2011 : Origination.                        ( version 4.07 )
  !/    07-Dec-2026 : W3SWL6 in C++ (ST6_ww3.cpp), unused  ( version X.XX )
  !/                  W3SWL4 and IRANGE removed.
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Source term module for swell dissipation based on different
  !     physics that can be independently selected form the input
  !     and whitecapping dissipation terms in the model setup.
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
  !      W3SWL6    Subr. Public   Babanin (2011) swell dissipation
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
  !     - The computation of W3SWL6 is done in C++ (W3SWL6_CPP,
  !       ST6_ww3.cpp, declared in ST6_ww3.h) since 07-Dec-2026, with the
  !       settings of ST6_GRID of W3SRC6MD. The routine W3SWL4 (Ardhuin et
  !       al. swell dissipation), which was not called by WW3, and the
  !       function IRANGE are removed.
  !
  !  6. Switches :
  !
  !     !/S  Enable subroutine tracing.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  PUBLIC  :: W3SWL6
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Turbulent dissipation of narrow-banded swell.
  !>
  !>
  !> @details A, S, D all stored as 1-D arrays with dimension NTH*NK
  !>  (column by column).
  !>
  !> Described in Babanin (2011, Section 7.5).
  !> Babanin 2011: Cambridge Press, 295-321, 463pp.
  !>
  !> S = D * A
  !>
  !> @param[in]  A     Action density spectrum.
  !> @param[in]  CG    Group velocities.
  !> @param[in]  WN    Wavenumbers.
  !> @param[out] S     Source term.
  !> @param[out] D     Diagonal term of the derivative.
  !>
  !> @author H. L. Tolman  @date 16-Feb-2012
  !>
  SUBROUTINE W3SWL6 (A, CG, WN, S, D)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         16-Feb-2012 |
    !/                  +-----------------------------------+
    !/
    !/    29-May-2009 : Origination (w3srcxmd.ftn)          ( version 3.14 )
    !/    16-Feb-2012 : Implementation                      ( version 4.07 )
    !/                                                         (S. Zieger)
    !/    07-Dec-2026 : Computation in C++ (ST6_ww3.cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Turbulent dissipation of narrow-banded swell as described in
    !     Babanin (2011, Section 7.5).
    !
    !     Babanin 2011: Cambridge Press, 295-321, 463pp.
    !
    !  2. Method :
    !
    !     S = D * A
    !
    !  3. Parameters :
    !
    !      Parameter list
    !     ----------------------------------------------------------------
    !      A¹      R.A. I  Action density spectrum
    !      CG      R.A. I  Group velocities
    !      WN      R.A. I  Wavenumbers
    !      S¹      R.A. O  Source term
    !      D¹      R.A. O  Diagonal term of derivative
    !      ¹ Stored as 1-D array with dimension NTH*NK (column by column).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SWL6_CPP Func. C++     Computation (ST6_ww3.cpp).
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
    !     - Computed in C++ (W3SWL6_CPP, ST6_ww3.cpp) since 07-Dec-2026.
    !
    !  8. Structure :
    !
    !     See comments in source code.
    !
    !  9. Switches :
    !
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD,  ONLY: NK, NSPEC, SIG, DDEN
    USE W3SRC6MD,  ONLY: ST6_GRID, ST6_GRID_SET
    USE W3ODATMD,  ONLY: NDSE
    USE W3SERVMD,  ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SWL6_CPP ( A, CG, WN, GRID, SIG, DDEN, S, D )         &
           BIND(C, NAME='w3swl6_cpp')
        IMPORT :: C_INT, C_FLOAT, ST6_GRID
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), WN(*), SIG(*),   &
             DDEN(*)
        TYPE(ST6_GRID), INTENT(IN)     :: GRID
        REAL(C_FLOAT), INTENT(OUT)     :: S(*), D(*)
        INTEGER(C_INT)                 :: W3SWL6_CPP
      END FUNCTION W3SWL6_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)    :: A(NSPEC), CG(NK), WN(NK)
    REAL, INTENT(OUT)   :: S(NSPEC), D(NSPEC)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE     :: IENT = 0
#endif
    TYPE(ST6_GRID)      :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SWL6')
#endif
    !
    ! Swell dissipation in C++ (former code of this routine)
    !
    CALL ST6_GRID_SET ( GRID )
    IF ( W3SWL6_CPP ( A, CG, WN, GRID, SIG(1:NK), DDEN, S, D )         &
         .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SWL6 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (ST6_ww3.cpp)'/)
    !/
    !/ End of W3SWL6 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SWL6
  !/
END MODULE W3SWLDMD
