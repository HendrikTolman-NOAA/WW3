!/ ------------------------------------------------------------------- /
Module W3FLD2MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
  !/                  |           B. G. Reichl            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         10-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    01-Jul-2013 : Origination                         (version 3.14)
  !/    16-May-2014 : Finalizing                          (version 4.18)
  !/    19-Mar-2015 : Extending for non-10 m winds        (version 5.12)
  !/    27-Jul-2016 : Added Charnock output (J.Meixner)   (version 5.12)
  !/    22-Jun-2018 : Minor modification for application in shallow water.
  !/                                        (X.Chen)      (version 6.06)
  !/    22-Mar-2021 : Consider DAIR a variable            ( version 7.13 )
  !/    10-Dec-2026 : W3FLD2 and WND2SAT in C++ (FLD2_ww3.cpp)
  !/                                                      ( version 4.xx )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     This section of code has been designed to compute the wind
  !     stress vector from the wave spectrum, the wind speed
  !     vector, and the lower atmosphere stability.
  !     This code is based on the 2012 JGR paper, "Modeling Waves
  !     and Wind Stress" by Donelan, Curcic, Chen, and Magnusson.
  !
  !  2. Variables and types :
  !
  !     Not applicable
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3FLD2    Subr. Public   Donelan et al. 2012 stress calculation
  !      WND2SAT   Subr. Public   Saturation level of the tail
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name       Type  Module    Description
  !     ----------------------------------------------------------------
  !      STRACE     Subr. W3SERVMD  Subroutine tracing.
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     W3FLD2 and WND2SAT are thin wrappers around the C++ code in
  !     FLD2_ww3.cpp, which uses the C++ helpers of FLD1 (FLD1_ww3.cpp).
  !     INFLD, the tail settings and all messages remain in Fortran.
  !
  !  6. Switches :
  !
  !     !/S  Enable subroutine tracing.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  !
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  PUBLIC
  !/
  ! Results of W3FLD2_CPP, shared with FLD2_ww3.h (layout must match)
  !
  TYPE, BIND(C) :: FLD2_OUT
    INTEGER(C_INT) :: STATUS
    REAL(C_FLOAT)  :: UST, USTD, Z0, TAUNUX, TAUNUY, CHARN, CD, UST_CALC
  END TYPE FLD2_OUT
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  SUBROUTINE W3FLD2(  ASPC,FPI, WNDX,WNDY, ZWND,                 &
       DEPTH, RIB, DAIR, UST, USTD, Z0, TAUNUX,TAUNUY,CHARN)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         10-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    01-Jul-2013 : Origination                         (version 3.14)
    !/    19-Mar-2015 : Clean-up for submission             (version 5.12)
    !/    22-Mar-2021 : Consider DAIR a variable            ( version 7.13 )
    !/    10-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Wind stress vector calculation from wave spectrum and
    !        n-meter wind speed vector.
    !
    !  2. Method :
    !     See Donelan et al. (2012). The calculation is done in C++
    !     (FLD2_ww3.cpp); this routine sets up the data, prints the
    !     messages and copies the results.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       ASPC    Real   I   1-D Wave action spectrum.
    !       FPI     Real   I   Peak input frequency.
    !       WNDX    Real   I   X-dir wind (assumed referenced to current)
    !       WNDY    Real   I   Y-dir wind (assumed referenced to current)
    !       ZWND    Real   I   Wind height.
    !       DEPTH   Real   I   Water depth.
    !       RIB     Real   I   Bulk Richardson number in lower atm
    !       DAIR    Real   I   Air density
    !       TAUNUX  Real   0   X-dir viscous stress (guessed from prev.)
    !       TAUNUY  Real   0   Y-dir viscous stress (guessed from prev.)
    !       UST     Real   O   Friction velocity.
    !       USTD    Real   O   Direction of friction velocity.
    !       Z0      Real   O   Surface roughness length
    !       CHARN   Real   O,optional   Charnock parameter
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      INFLD     Subr. W3FLD1MD Initialization of the tail settings.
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
    !     - Memory allocation failed in C++, or the extended spectrum has
    !       less than 6 wavenumbers (abort).
    !     - Attention messages if the stress did not converge, and if the
    !       bulk stress is used instead.
    !
    !  7. Remarks :
    !
    !  8. Structure :
    !
    !     See FLD2_ww3.cpp.
    !
    !  9. Switches :
    !
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: DWAT, GRAV, TPI, PI, KAPPA
    USE W3GDATMD,  ONLY: NK, NTH, NSPEC, SIG, DTH, XFR, TH
    USE W3FLD1MD,  ONLY: FLD1_GRID, FLD1_IN, infld, tail_choice,     &
         tail_level, tail_transition_ratio1,         &
         tail_transition_ratio2
    USE W3ODATMD,  ONLY: NDSE
    USE W3SERVMD,  ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3FLD2_CPP ( ASPC, SIG, TH, GRID, INPUT, OUT )          &
           BIND(C, NAME='w3fld2_cpp')
        IMPORT :: C_INT, C_FLOAT, FLD1_GRID, FLD1_IN, FLD2_OUT
        REAL(C_FLOAT), INTENT(IN)      :: ASPC(*), SIG(*), TH(*)
        TYPE(FLD1_GRID), INTENT(IN)    :: GRID
        TYPE(FLD1_IN), INTENT(IN)      :: INPUT
        TYPE(FLD2_OUT), INTENT(OUT)    :: OUT
        INTEGER(C_INT)                 :: W3FLD2_CPP
      END FUNCTION W3FLD2_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: ASPC(NSPEC), WNDX, WNDY, &
         ZWND, DEPTH, RIB, DAIR, FPI
    REAL, INTENT(OUT)       :: UST, USTD, Z0
    REAL, INTENT(OUT),OPTIONAL :: CHARN
    REAL, INTENT(INOUT)     :: TAUNUX, TAUNUY
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    REAL                    :: UREF
    TYPE(FLD1_GRID)         :: GRID
    TYPE(FLD1_IN)           :: INPUT
    TYPE(FLD2_OUT)          :: OUT
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    LOGICAL, SAVE           :: FIRST = .TRUE.
#ifdef W3_OMPG
    !$omp threadprivate( FIRST )
#endif
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'C3FLD2')
#endif
    !
    ! 0.  Initializations ------------------------------------------------ *
    !
    IF ( FIRST ) THEN
      CALL INFLD
      FIRST  = .FALSE.
    END IF
    !
    GRID%NK          = NK
    GRID%NTH         = NTH
    GRID%TAIL_CHOICE = Tail_Choice
    GRID%XFR         = XFR
    GRID%DTH         = DTH
    GRID%TAIL_LEVEL  = Tail_Level
    GRID%TAIL_RATIO1 = Tail_transition_ratio1
    GRID%TAIL_RATIO2 = Tail_transition_ratio2
    GRID%GRAV        = GRAV
    GRID%DWAT        = DWAT
    GRID%TPI         = TPI
    GRID%PI          = PI
    GRID%KAPPA       = KAPPA
    !
    INPUT%FPI        = FPI
    INPUT%WNDX       = WNDX
    INPUT%WNDY       = WNDY
    INPUT%ZWND       = ZWND
    INPUT%DEPTH      = DEPTH
    INPUT%DAIR       = DAIR
    !
    ! 1.  Calculation in C++ --------------------------------------------- *
    !
    IF ( W3FLD2_CPP ( ASPC, SIG(1:NK), TH(1:NTH), GRID, INPUT, OUT )   &
         .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    IF ( IAND(OUT%STATUS,4) .NE. 0 ) THEN
      WRITE (NDSE,1001)
      CALL EXTCDE ( 2 )
    END IF
    !
    ! 2.  Messages and results ------------------------------------------- *
    !
    UREF = SQRT(WNDX**2+WNDY**2)
    IF ( IAND(OUT%STATUS,1) .NE. 0 ) THEN
      print*,'Attn: Stress not converged for windspeed: ',UREF
    END IF
    IF ( IAND(OUT%STATUS,2) .NE. 0 ) THEN
      print*,'Attn: W3FLD2 failed, using bulk stress'
      print*,'Calculated Wind/Cd: ',UREF,OUT%CD,OUT%UST_CALC
    END IF
    !
    UST    = OUT%UST
    USTD   = OUT%USTD
    Z0     = OUT%Z0
    TAUNUX = OUT%TAUNUX
    TAUNUY = OUT%TAUNUY
    IF ( PRESENT(CHARN) ) CHARN = OUT%CHARN
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLD2 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (FLD2_ww3.cpp)'/)
1001 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLD2 :'/                 &
         '     EXTENDED SPECTRUM HAS LESS THAN 6 WAVENUMBERS'/)
    !/
    !/ End of W3FLD2 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3FLD2

  SUBROUTINE WND2SAT(WND10,SAT)
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         10-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    15-Jan-2016 : Origination.                        ( version 5.12 )
    !/    05-Aug-2016 : Updated for 2016 HWRF CD/U10 curve  ( J. Meixner   )
    !/    10-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Gives level of saturation spectrum to produce
    !         equivalent Cd as in wnd2z0m (for neutral 10m wind)
    !         tuned for method of Donelan et al. 2012
    !         (C++ in FLD2_ww3.cpp)
    !
    !  2. Parameters :
    !
    !     Input: WND10 - 10 m neutral wind [m/s]
    !     Output: SAT  - Level 1-d saturation spectrum in tail [non-dim]
    !
    !  3. Called by :
    !
    !      W3FLD2 only through the C++ code (kept for compatibility).
    !
    !/ ------------------------------------------------------------------- /
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION WND2SAT_FLD2_CPP ( WND10 ) BIND(C, NAME='wnd2sat_fld2_cpp')
        IMPORT :: C_FLOAT
        REAL(C_FLOAT), VALUE           :: WND10
        REAL(C_FLOAT)                  :: WND2SAT_FLD2_CPP
      END FUNCTION WND2SAT_FLD2_CPP
    END INTERFACE
    !/
    REAL, INTENT(IN)  :: WND10
    REAL, INTENT(OUT) :: SAT
    !/ ------------------------------------------------------------------- /
    SAT = WND2SAT_FLD2_CPP ( WND10 )
  END SUBROUTINE WND2SAT
  !/ ------------------------------------------------------------------- /
  !/
  !/ End of module W3FLD2MD -------------------------------------------- /
  !/
END MODULE W3FLD2MD
