!> @file
!> @brief Stability correction of the effective wind speed for the ST2
!>  source terms (switch STAB2).
!>
!> @author H. L. Tolman
!> @date   09-Dec-2026
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Stability correction of the effective wind speed for the ST2
!>  source terms (switch STAB2).
!>
!> @details The factor is computed in C++ (STAB2_ww3.cpp). The routine
!>  W3STAB2 replaces the four copies of the computation in W3UWND
!>  (w3updtmd.F90), ww3_outp, ww3_ounp and gx_outp.
!>
!> @author H. L. Tolman
!> @date   09-Dec-2026
!>
!> @copyright Copyright 2009-2026 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3STAB2MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         09-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    09-Dec-2026 : Origination, computation in C++     ( version X.XX )
  !/                  (STAB2_ww3.cpp), from W3UWND and
  !/                  the point output programs.
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Stability correction of the effective wind speed for the ST2
  !     source terms (Tolman, 2002).
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      STAB2_GRID Type Public   Settings for the C++ computation
  !                               (Stab2Settings in STAB2_ww3.h).
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3STAB2   Func. Public   Stability correction factor ASF.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !      W3STAB2_CPP Func. C++    Computation (STAB2_ww3.cpp).
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     - The effective wind speed of the ST2 source terms is U10 / ASF.
  !
  !  6. Switches :
  !
  !       !/STAB2  Stability correction (this module is only compiled
  !                with this switch).
  !
  !  7. Source code :
  !
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_FLOAT
  !/
  PUBLIC
  !/
  !  Settings and constants for the C++ computation (structure
  !  Stab2Settings in STAB2_ww3.h)
  !
  TYPE, BIND(C) :: STAB2_GRID
    REAL(C_FLOAT) :: ZWIND, GRAV, SHSTAB, OFSTAB, CCNG, CCPS, FFNG, FFPS
  END TYPE STAB2_GRID
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Stability correction factor of the effective wind speed.
  !>
  !> @param[in] AS   Air-sea temperature difference.
  !> @param[in] U10  Wind speed.
  !> @returns   ASF  Correction factor (effective wind speed U10/ASF).
  !>
  !> @author H. L. Tolman
  !> @date   09-Dec-2026
  !>
  FUNCTION W3STAB2 ( AS, U10 ) RESULT ( ASF )
    !/
    !/    09-Dec-2026 : Origination.                        ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Stability correction factor of the effective wind speed of the
    !     ST2 source terms, computed in C++ (STAB2_ww3.cpp).
    !
    !  2. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       AS      Real   I   Air-sea temperature difference.
    !       U10     Real   I   Wind speed.
    !       ASF     Real   O   Correction factor.
    !     ----------------------------------------------------------------
    !
    !  3. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3UWND    Subr. W3UPDTMD Update of the wind fields.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      W3EXNC    Subr.   N/A    NetCDF point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV
    USE W3GDATMD,  ONLY: ZWIND, SHSTAB, OFSTAB, CCNG, CCPS, FFNG, FFPS
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3STAB2_CPP ( AS, U10, GRID ) BIND(C, NAME='w3stab2_cpp')
        IMPORT :: C_FLOAT, STAB2_GRID
        REAL(C_FLOAT), VALUE, INTENT(IN) :: AS, U10
        TYPE(STAB2_GRID), INTENT(IN)     :: GRID
        REAL(C_FLOAT)                    :: W3STAB2_CPP
      END FUNCTION W3STAB2_CPP
    END INTERFACE
    !/
    REAL, INTENT(IN)        :: AS, U10
    REAL                    :: ASF
    TYPE(STAB2_GRID)        :: GRID
    !/
    GRID%ZWIND  = ZWIND
    GRID%GRAV   = GRAV
    GRID%SHSTAB = SHSTAB
    GRID%OFSTAB = OFSTAB
    GRID%CCNG   = CCNG
    GRID%CCPS   = CCPS
    GRID%FFNG   = FFNG
    GRID%FFPS   = FFPS
    !
    ASF    = W3STAB2_CPP ( AS, U10, GRID )
    !/
    !/ End of W3STAB2 ---------------------------------------------------- /
    !/
  END FUNCTION W3STAB2
  !/
  !/ End of module W3STAB2MD ------------------------------------------- /
  !/
END MODULE W3STAB2MD
