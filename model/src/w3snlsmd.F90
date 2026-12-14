!> @file
!> @brief Nonlinear interaction based `smoother' for high frequencies.
!>
!> @author H. L. Tolman
!> @date   13-Jul-2012
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Nonlinear interaction based `smoother' for high frequencies.
!>
!> @author H. L. Tolman
!> @date   13-Jul-2012
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3SNLSMD
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH-III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         14-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    04-Aug-2008 : Origination in research model.      ( version 3.13 )
  !/    27-Sep-2010 : Added to svn repository.            ( version 3.15 )
  !/    13-Jul-2012 : Moved from version 3.15 to 4.08.    ( version 4.08 )
  !/    10-Dec-2026 : W3SNLS and INSNLS in C++ (NLS_ww3.cpp)
  !/                                                      ( version 4.xx )
  !/    14-Dec-2026 : NKD of this module in INSNLS with ST4. ( version 7.14 )
  !/
  !/    Copyright 2009-2012 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Nonlinear interaction based `smoother' for high frequencies.
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      NKD       I.P.  Private  Number of nondimensional depths in
  !                               storage array.
  !      KDMIN     R.P.  Private  Minimum relative depth in table.
  !      KDMAX     R.P.  Private  Maximum relative depth in table.
  !      SITMIN    Real  Private  Minimum nondimensional radian
  !                               frequency in table.
  !      XSIT      Real  Private  Corresponding incremet factor.
  !      ABMAX     R.P.  Public   Maximum value of a34, b3 and b4.
  !     ----------------------------------------------------------------
  !
  !     Variables in W3GDATMD :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      CNLSA     Real  Public   a34 in quadruplet definition.
  !      CNLSC     Real  Public   C in Snl definition.
  !      CNLSFM    Real  Public   Maximum relative spectral change.
  !      CNLSC1/3  Real  Public   Constant in frequency filter.
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SNLS    Subr. Public   Nonlinear 'smoother' algorithm.
  !      EXPAND    Subr. W3SNLS   Expand spectrum for indirect address.
  !      INSNLS    Subr. Public   Initialization routine.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !      WAVNU1    Subr. W3DISPMD Solve dispersion relation.
  !      w3snls_cpp, insnls_cpp
  !                Func. NLS_ww3  C++ code of W3SNLS and INSNLS.
  !      STRACE    Subr. W3SERVMD Subroutine tracing.
  !      EXTCDE    Subr. W3SERVMD Program abort.
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     W3SNLS and INSNLS are thin wrappers around the C++ code in
  !     NLS_ww3.cpp (since 10-Dec-2026). The wavenumbers of the two extra
  !     frequencies of W3SNLS are computed here with WAVNU1, the error
  !     message of INSNLS is written here. The changes and the parts kept
  !     for review are documented in NLS_ww3.cpp.
  !
  !  6. Switches :
  !
  !     !/S    Enable subroutine tracing.
  !     (The test output of the T switches is removed with the
  !     conversion to C++.)
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  INTEGER, PRIVATE, PARAMETER :: NKD = 100
  REAL, PRIVATE, PARAMETER    :: KDMIN = 0.25 ,  KDMAX = 10.
  REAL, PRIVATE               :: SITMIN, XSIT
  !
  REAL, PARAMETER             :: ABMAX = 0.25
  !
  ! Data structures shared with NLS_ww3.h (layout must match)
  !
  TYPE, BIND(C) :: NLS_SETUP
    INTEGER(C_INT) :: NKD
    REAL(C_FLOAT)  :: A34, XFR, DTH, KDMIN, KDMAX, ABMAX, GRAV
  END TYPE NLS_SETUP
  !
  TYPE, BIND(C) :: NLS_TABLE_INFO
    REAL(C_FLOAT)  :: SITMIN, XSIT, A34, B3, B4
  END TYPE NLS_TABLE_INFO
  !
  TYPE, BIND(C) :: NLS_GRID
    INTEGER(C_INT) :: NFR, NTH, NKD
    REAL(C_FLOAT)  :: XFR, FACHFA, DTH, CNLSC, CNLSFM, CNLSC1, CNLSC2,  &
         CNLSC3, SITMIN, XSIT, GRAV, TPI, TPI9
  END TYPE NLS_GRID
  !
  TYPE, BIND(C) :: NLS_IN
    INTEGER(C_INT) :: WANT_SNL, WANT_AA
    REAL(C_FLOAT)  :: DEPTH, UABS, DT
  END TYPE NLS_IN
  !
  PUBLIC
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief High-frequeny filter based on the nonlinear interactions for
  !>  an uresolved quadruplet.
  !>
  !> @details Compute interactions for a quadruplet that is not resolved
  !>  by the discrete spectral rsolution, and then reduces to a simple
  !>  five-point stencil. Furthermore interactions are filtered by
  !>  frequency to allow for high-frequency impact only, and the
  !>  integration schem is embedded, and reduces to a filter technique
  !>  for large time steps or strong interactions. The computation is
  !>  done in C++ (NLS_ww3.cpp).
  !>
  !> @param[in]  A      Action spectrum A(ITH,IK) as a function of
  !>                    direction (rad)  and wavenumber.
  !> @param[in]  CG     Group velocities (dimension NK).
  !> @param[in]  WN     Wavenumbers (dimension NK).
  !> @param[in]  DEPTH  Water depth in meters.
  !> @param[in]  UABS   Wind speed (m/s).
  !> @param[in]  DT     Numerical time step (s).
  !> @param[out] SNL    Nonlinear source term.
  !> @param[out] AA     Averaged spectrum.
  !>
  !> @author H. L. Tolman
  !> @date   10-Dec-2026
  !>
  SUBROUTINE W3SNLS (  A, CG, WN, DEPTH, UABS, DT, SNL, AA )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH-III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         10-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    04-Aug-2008 : Origination.                        ( version 3.13 )
    !/    10-Dec-2026 : Computation in C++                  ( version 4.xx )
    !/    14-Dec-2026 : PSPC(:,0) set in EXPAND.               ( version 7.14 )
    !/
    !  1. Purpose :
    !
    !     High-frequeny filter based on the nonlinear interactions for
    !     an uresolved quadruplet.
    !
    !  2. Method :
    !
    !     See NLS_ww3.cpp. This routine computes the wavenumbers and group
    !     velocities of the two extra frequencies with WAVNU1, sets up the
    !     data, calls the C++ code and copies the requested results.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action spectrum A(ITH,IK) as a function of
    !                         direction (rad)  and wavenumber.
    !       CG      R.A.  I   Group velocities (dimension NK).
    !       WN      R.A.  I   Wavenumbers (dimension NK).
    !       DEPTH   Real  I   Water depth in meters.
    !       UABS    Real  I   Wind speed (m/s).
    !       DT      Real  I   Numerical time step (s).
    !       SNL     R.A.  O   Nonlinear source term.                (Opt)
    !       AA      R.A.  O   Averaged spectrum.                    (Opt)
    !     ----------------------------------------------------------------
    !       Note: A and AA may safely be same array/address.
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      WAVNU1    Subr. W3DISPMD Solve dispersion relation.
    !      w3snls_cpp
    !                Func. NLS_ww3  C++ code of W3SNLS.
    !      EXTCDE    Subr. W3SERVMD Program abort.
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
    !       Memory allocation failed in C++ (abort).
    !
    !  9. Switches :
    !
    !     !/S    Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV, TPI
    USE W3GDATMD, ONLY: NFR => NK, NTH, SIG, XFR, FACHFA, DTH,      &
         SNSST, CNLSC, CNLSFM, CNLSC1, CNLSC2, CNLSC3
    USE W3ODATMD, ONLY: NDSE
    !
    USE W3DISPMD, ONLY: WAVNU1
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SNLS_CPP ( A, CG, WN, XWN, XCG, SNSST, SIG, GRID,     &
           INPUT, SNL, AA ) BIND(C, NAME='w3snls_cpp')
        IMPORT :: C_INT, C_FLOAT, NLS_GRID, NLS_IN
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), WN(*), XWN(*),   &
             XCG(*), SNSST(*), SIG(*)
        TYPE(NLS_GRID), INTENT(IN)     :: GRID
        TYPE(NLS_IN), INTENT(IN)       :: INPUT
        REAL(C_FLOAT), INTENT(INOUT)   :: SNL(*), AA(*)
        INTEGER(C_INT)                 :: W3SNLS_CPP
      END FUNCTION W3SNLS_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)            :: A(NTH,NFR), CG(NFR), WN(NFR),    &
         DEPTH, UABS, DT
    REAL, INTENT(OUT), OPTIONAL :: SNL(NTH,NFR), AA(NTH,NFR)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    REAL, PARAMETER         :: TPI9 = TPI**9
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    REAL                    :: XSI(2), XWN(2), XCG(2),              &
         SNLW(NTH,NFR), AAW(NTH,NFR)
    TYPE(NLS_GRID)          :: GRID
    TYPE(NLS_IN)            :: INPUT
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SNLS')
#endif
    !
    ! 1.  Wavenumbers of the two extra frequencies ----------------------- *
    !
    XSI(1) = SIG(NFR) * XFR
    CALL WAVNU1 ( XSI(1), DEPTH, XWN(1), XCG(1) )
    XSI(2) = XSI(1) * XFR
    CALL WAVNU1 ( XSI(2), DEPTH, XWN(2), XCG(2) )
    !
    ! 2.  Settings ------------------------------------------------------- *
    !
    GRID%NFR    = NFR
    GRID%NTH    = NTH
    GRID%NKD    = NKD
    GRID%XFR    = XFR
    GRID%FACHFA = FACHFA
    GRID%DTH    = DTH
    GRID%CNLSC  = CNLSC
    GRID%CNLSFM = CNLSFM
    GRID%CNLSC1 = CNLSC1
    GRID%CNLSC2 = CNLSC2
    GRID%CNLSC3 = CNLSC3
    GRID%SITMIN = SITMIN
    GRID%XSIT   = XSIT
    GRID%GRAV   = GRAV
    GRID%TPI    = TPI
    GRID%TPI9   = TPI9
    !
    INPUT%WANT_SNL = 0
    IF ( PRESENT(SNL) ) INPUT%WANT_SNL = 1
    INPUT%WANT_AA  = 0
    IF ( PRESENT(AA) ) INPUT%WANT_AA = 1
    INPUT%DEPTH    = DEPTH
    INPUT%UABS     = UABS
    INPUT%DT       = DT
    !
    ! 3.  Computation in C++ --------------------------------------------- *
    !
    IF ( W3SNLS_CPP ( A, CG, WN, XWN, XCG, SNSST, SIG(1:NFR), GRID,    &
         INPUT, SNLW, AAW ) .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    IF ( PRESENT(SNL) ) SNL = SNLW
    IF ( PRESENT(AA) ) AA = AAW
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH-III ERROR IN W3SNLS :'/                &
         '     MEMORY ALLOCATION FAILED IN C++ (NLS_ww3.cpp)'/)
    !/
    !/ End of W3SNLS ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SNLS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Initializations for the Snl / filter source term for high
  !>  frequencies.
  !>
  !> @details Precompute weight functions and store in array. The
  !>  computation is done in C++ (NLS_ww3.cpp).
  !>
  !> @author H. L. Tolman
  !> @date   10-Dec-2026
  !>
  SUBROUTINE INSNLS
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH-III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         14-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    04-Aug-2008 : Origination.                        ( version 3.13 )
    !/    04-Jul-2025 : Remove labelled statements          ( version X.XX )
    !/    10-Dec-2026 : Computation in C++                  ( version 4.xx )
    !/    14-Dec-2026 : NKD of this module with ST4.           ( version 7.14 )
    !/    14-Dec-2026 : Stable angles, error for A34 = 0.    ( version 7.14 )
    !/
    !  1. Purpose :
    !
    !     Initializations for the Snl / filter source term for high
    !     frequencies.
    !
    !  2. Method :
    !
    !     Precompute weight functions and store in array (C++ code in
    !     NLS_ww3.cpp, with the dispersion relation WAVNU2).
    !
    !  3. Parameters :
    !
    !     No parameter list.
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      insnls_cpp
    !                Func. NLS_ww3  C++ code of INSNLS.
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Process model definition file.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     - Check a34, b4 and b5 against MAXAB to assure that the values
    !       are consistent with a reduced 5-point stencil for unresolved
    !       quadruplets. a34 is checked in ww3_grid, b3 and b4 are not.
    !     - a34 of zero (accepted by ww3_grid) is too small: the quadruplet
    !       then has no offset, and the weight 2 a34 + b3 + b4 by which
    !       W3SNLS divides is zero.
    !
    !  7. Remarks :
    !
    !     - Small quadruplet compared to grid size reduces interactions
    !       so that distribution of results is purely local. This results
    !       in a much simpler model initialization than for the general
    !       MDIA.
    !
    !  9. Switches :
    !
    !     !/S    Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV
    USE W3ODATMD, ONLY: NDSE
    USE W3GDATMD, ONLY: IGRID, MPARS, NFR => NK, NTH, XFR, DTH,      &
         A34 => CNLSA, NTHX, NFRX, NSPL, NSPH, SNSST
    !
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION INSNLS_CPP ( SETUP, SNSST, INFO )                       &
           BIND(C, NAME='insnls_cpp')
        IMPORT :: C_INT, C_FLOAT, NLS_SETUP, NLS_TABLE_INFO
        TYPE(NLS_SETUP), INTENT(IN)       :: SETUP
        REAL(C_FLOAT), INTENT(OUT)        :: SNSST(*)
        TYPE(NLS_TABLE_INFO), INTENT(OUT) :: INFO
        INTEGER(C_INT)                    :: INSNLS_CPP
      END FUNCTION INSNLS_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    INTEGER                 :: IERR
    TYPE(NLS_SETUP)         :: SETUP
    TYPE(NLS_TABLE_INFO)    :: INFO
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'INSNLS')
#endif
    !
    ! 1.  Initializations ------------------------------------------------ *
    ! 1.c Set up storage
    !
    NTHX   = NTH + 2
    NFRX   = NFR + 2
    NSPL   = - NTHX
    NSPH   = NFRX*NTHX - 1
    !
    ALLOCATE ( MPARS(IGRID)%SNLPS%SNSST(6,NKD) )
    SNSST  => MPARS(IGRID)%SNLPS%SNSST
    !
    ! 2.  Quadruplet data base in C++ ------------------------------------ *
    !
    SETUP%NKD   = NKD
    SETUP%A34   = A34
    SETUP%XFR   = XFR
    SETUP%DTH   = DTH
    SETUP%KDMIN = KDMIN
    SETUP%KDMAX = KDMAX
    SETUP%ABMAX = ABMAX
    SETUP%GRAV  = GRAV
    !
    IERR   = INSNLS_CPP ( SETUP, SNSST, INFO )
    IF ( IERR .EQ. 1002 ) THEN
      WRITE (NDSE,1002) INFO%A34
      CALL EXTCDE (1002)
    ELSE IF ( IERR .NE. 0 ) THEN
      WRITE (NDSE,1001) INFO%A34, INFO%B3, INFO%B4
      CALL EXTCDE (1001)
    END IF
    !
    SITMIN = INFO%SITMIN
    XSIT   = INFO%XSIT
    !
    RETURN
    !
    ! Formats
    !
1001 FORMAT (/' *** WAVEWATCH-III ERROR IN INSNLS :'/                &
         '     PARAMETER FORCED OUT OF RANGE '/                 &
         '     A34, B3, B4 :', 3F10.4/)
1002 FORMAT (/' *** WAVEWATCH-III ERROR IN INSNLS :'/                &
         '     QUADRUPLET OFFSET FACTOR A34 TOO SMALL '/         &
         '     A34 :', F10.4/)
    !/
    ! /End of INSNLS ------------------------------------------------------/
    !/
  END SUBROUTINE INSNLS
  !/
  !/ End of module W3SNLSMD -------------------------------------------- /
  !/
END MODULE W3SNLSMD
