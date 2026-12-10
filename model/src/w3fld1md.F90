!/ ------------------------------------------------------------------- /
Module W3FLD1MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
  !/                  |           B. G. Reichl            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         09-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    01-Jul-2013 : Origination.                        ( version 4.xx )
  !/    18-Mar-2015 : Clean-up/prepare for distribution   ( version 5.12 )
  !/    15-Jan-2016 : Updates                             ( version 5.12 )
  !/                                                      ( B. G. Reichl )
  !/    27-Jul-2016 : Added Charnock output  (J.Meixner)  ( version 5.12 )
  !/    22-Jun-2018 : updated SIG2WN subroutine (X.Chen)  ( version 6.06 )
  !/                  modified the range of wind profile computation;
  !/                  corrected direction of the shortest waves
  !/    22-Mar-2021 : Consider DAIR a variable            ( version 7.13 )
  !/    09-Dec-2026 : W3FLD1, SIG2WN, WND2Z0M, WND2SAT and APPENDTAIL
  !/                  in C++ (FLD1_ww3.cpp)               ( version 4.xx )
  !/
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     This Module contains routines to compute the wind stress vector
  !     from the wave spectrum, the wind vector, and the lower atmospheric
  !     stability (the form included here is for neutral conditions, but
  !     the structure needed to include stability is included in comments).
  !     The stress calculated via this subroutine is
  !     intended for coupling to serve as the boundary condition
  !     between the ocean and atmosphere, and (for now)
  !     and has no impact on the wave spectrum calculated.
  !     The calculation in w3fld1 is based on the method
  !     presented in Reichl, Hara, and Ginis (2014), "Sea State Dependence
  !     of the Wind Stress under Hurricane Winds."
  !
  !  2. Variables and types :
  !
  !     Not applicable.
  !
  !  3. Subroutines and functions :
  !
  !      Name       Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3FLD1     Subr. Public   Reichl et al. 2014 stress calculation
  !      INFLD1     Subr. Public   Corresponding initialization routine.
  !      APPENDTAIL Subr. Public   Modification of tail for calculation
  !      SIG2WN     Subr. Public   Depth-dependent dispersion relation
  !      WND2Z0M    Subr. Public   Wind to roughness length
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
  !     W3FLD1, APPENDTAIL, SIG2WN, WND2Z0M and WND2SAT are thin wrappers
  !     around the C++ code in FLD1_ww3.cpp. INFLD, the tail settings and
  !     all messages remain in Fortran. W3FLD2 still uses these routines.
  !
  !  6. Switches :
  !
  !     !/S  Enable subroutine tracing.
  !     !/
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  !
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  PUBLIC
  ! Tail_Choice: Chose the method to determine the level of the tail
  INTEGER, SAVE :: Tail_Choice
#ifdef W3_OMPG
  !$omp threadprivate(Tail_Choice)
#endif
  REAL, SAVE    :: Tail_Level !if Tail_Choice=0, tail is constant
  REAL, SAVE    :: Tail_transition_ratio1! freq/fpi where tail
  !  adjustment begins
  REAL, SAVE    :: Tail_transition_ratio2! freq/fpi where tail
  !  adjustment ends
#ifdef W3_OMPG
  !$omp threadprivate(Tail_Level)
  !$omp threadprivate(Tail_transition_ratio1,Tail_transition_ratio2)
#endif
  !/
  ! Data structures shared with FLD1_ww3.h (layout must match)
  !
  TYPE, BIND(C) :: FLD1_GRID
    INTEGER(C_INT) :: NK, NTH, TAIL_CHOICE
    REAL(C_FLOAT)  :: XFR, DTH, TAIL_LEVEL, TAIL_RATIO1, TAIL_RATIO2
    REAL(C_FLOAT)  :: GRAV, DWAT, TPI, PI, KAPPA
  END TYPE FLD1_GRID
  !
  TYPE, BIND(C) :: FLD1_IN
    REAL(C_FLOAT)  :: FPI, WNDX, WNDY, ZWND, DEPTH, DAIR
  END TYPE FLD1_IN
  !
  TYPE, BIND(C) :: FLD1_OUT
    INTEGER(C_INT) :: STATUS
    REAL(C_FLOAT)  :: UST, USTD, Z0, TAUNUX, TAUNUY, CHARN
  END TYPE FLD1_OUT
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  SUBROUTINE W3FLD1( ASPC, FPI, WNDX,WNDY, ZWND,               &
       DEPTH, RIB, DAIR, UST, USTD, Z0,               &
       TAUNUX, TAUNUY, CHARN)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III      NOAA/NCEP/NOPP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         09-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    01-Jul-2013 : Origination.                        ( version 4.xx )
    !/    18-Mar-2015 : Prepare for submission              ( version 5.12 )
    !/    22-Mar-2021 : Consider DAIR a variable            ( version 7.13 )
    !/    09-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Diagnostic stress vector calculation from wave spectrum, lower
    !     atmosphere stability, and wind vector (at some given height).
    !     The height of wind vector is assumed to be within the constant
    !     stress layer.  These parameterizations are meant to be performed
    !     at wind speeds > 10 m/s, and may not converge for extremely young
    !     seas (i.e. starting from flat sea conditions).
    !
    !  2. Method :
    !     See Reichl et al. (2014). The calculation is done in C++
    !     (FLD1_ww3.cpp); this routine sets up the data, prints the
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
    !       RIB     REAL   I   Bulk Richardson in lower atmosphere
    !                          (for determining stability in ABL to get
    !                          10 m neutral wind)
    !       DAIR    REAL   I   Air density
    !       TAUNUX  Real   0   X-dir viscous stress (guessed from prev.)
    !       TAUNUY  Real   0   Y-dir viscous stress (guessed from prev.)
    !       UST     Real   O   Friction velocity.
    !       USTD    Real   O   Direction of friction velocity.
    !       Z0      Real   O   Surface roughness length
    !       CHARN   Real   O,optional    Charnock parameter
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
    !      W3ASIM    Subr. W3ASIMMD Air-sea interface module.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     - Memory allocation failed in C++, or the extended spectrum has
    !       less than 6 wavenumbers (abort).
    !     - Attention messages if the iteration did not converge, and if
    !       the bulk stress is used instead.
    !
    !  7. Remarks :
    !
    !  8. Structure :
    !
    !     See FLD1_ww3.cpp.
    !
    !  9. Switches :
    !
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV, DWAT, TPI, PI, KAPPA
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, SIG, DTH, XFR, TH
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3FLD1_CPP ( ASPC, SIG, TH, GRID, INPUT, OUT )          &
           BIND(C, NAME='w3fld1_cpp')
        IMPORT :: C_INT, C_FLOAT, FLD1_GRID, FLD1_IN, FLD1_OUT
        REAL(C_FLOAT), INTENT(IN)      :: ASPC(*), SIG(*), TH(*)
        TYPE(FLD1_GRID), INTENT(IN)    :: GRID
        TYPE(FLD1_IN), INTENT(IN)      :: INPUT
        TYPE(FLD1_OUT), INTENT(OUT)    :: OUT
        INTEGER(C_INT)                 :: W3FLD1_CPP
      END FUNCTION W3FLD1_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: ASPC(NSPEC), WNDX, WNDY,  &
         ZWND, DEPTH, RIB, DAIR, FPI
    REAL, INTENT(OUT)       :: UST, USTD, Z0
    REAL, INTENT(OUT), OPTIONAL :: CHARN
    REAL, INTENT(INOUT)     :: TAUNUX, TAUNUY
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    TYPE(FLD1_GRID)         :: GRID
    TYPE(FLD1_IN)           :: INPUT
    TYPE(FLD1_OUT)          :: OUT
    LOGICAL, SAVE           :: FIRST = .TRUE.
#ifdef W3_OMPG
    !$omp threadprivate( FIRST)
#endif
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3FLD1')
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
    IF ( W3FLD1_CPP ( ASPC, SIG(1:NK), TH(1:NTH), GRID, INPUT, OUT )   &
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
    IF ( IAND(OUT%STATUS,1) .NE. 0 ) THEN
      WRITE(*,*)'Attn: W3FLD1 not converged.'
      WRITE(*,*)'      Wind (X/Y): ',WNDX,WNDY
    END IF
    IF ( IAND(OUT%STATUS,2) .NE. 0 ) THEN
      WRITE(*,*)'Attn: W3FLD1 failed, will output bulk...'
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
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLD1 :'/                 &
         '     MEMORY ALLOCATION FAILED IN C++ (FLD1_ww3.cpp)'/)
1001 FORMAT (/' *** WAVEWATCH III ERROR IN W3FLD1 :'/                 &
         '     EXTENDED SPECTRUM HAS LESS THAN 6 WAVENUMBERS'/)
    !/
    !/ End of W3FLD1 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3FLD1
  !/ ------------------------------------------------------------------- /
  !/
  SUBROUTINE INFLD
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         15-Jan-2016 |
    !/                  +-----------------------------------+
    !/
    !/    15-Jan-2016 : Origination.                        ( version 5.12 )
    !/
    !  1. Purpose :
    !
    !     Initialization for w3fld1 (also used by w3fld2)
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
    !      STRACE    Subr. W3SERVMD Subroutine tracing.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3FLDX    Subr. W3FLDXMD Corresponding source term.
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
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3GDATMD, ONLY: TAIL_ID, TAIL_LEV, TAIL_TRAN1, TAIL_TRAN2
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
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
    CALL STRACE (IENT, 'INFLD')
#endif
    !
    ! 1.  .... ----------------------------------------------------------- *
    !
    Tail_Choice=Tail_ID
    Tail_Level=TAIL_Lev
    Tail_transition_ratio1 = TAIL_TRAN1
    Tail_transition_ratio2 = TAIL_TRAN2

    !
    RETURN
    !
    ! Formats
    !

    !/
    !/ End of INFLD1 ----------------------------------------------------- /
    !/
  END SUBROUTINE INFLD
  !/ ------------------------------------------------------------------- /
  SUBROUTINE APPENDTAIL(INSPC, WN2, NKT, KA1, KA2, KA3, WNDDIR,SAT)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         09-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    15-Jan-2016 : Origination.                        ( version 5.12 )
    !/    09-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Set tail for stress calculation (C++ in FLD1_ww3.cpp).
    !
    !  2. Parameters :
    !
    !       INSPC   Real   I/O  Variance spectrum INSPC(NKT,NTH).
    !       WN2     Real   I    Wavenumbers.
    !       NKT     Int.   I    Number of wavenumbers.
    !       KA1-3   Int.   I    Indices of the tail transitions.
    !       WNDDIR  Real   I    Wind direction.
    !       SAT     Real   I    Saturation level.
    !
    !  3. Error messages :
    !
    !     Abort if memory allocation fails in C++.
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: TPI, PI
    USE W3GDATMD, ONLY: NTH, TH, DTH
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION APPENDTAIL_CPP ( INSPC, WN2, NKT, KA1, KA2, KA3,        &
           WNDDIR, SAT, GRID, TH ) BIND(C, NAME='appendtail_cpp')
        IMPORT :: C_INT, C_FLOAT, FLD1_GRID
        REAL(C_FLOAT), INTENT(INOUT)   :: INSPC(*)
        REAL(C_FLOAT), INTENT(IN)      :: WN2(*), TH(*)
        INTEGER(C_INT), VALUE          :: NKT, KA1, KA2, KA3
        REAL(C_FLOAT), VALUE           :: WNDDIR, SAT
        TYPE(FLD1_GRID), INTENT(IN)    :: GRID
        INTEGER(C_INT)                 :: APPENDTAIL_CPP
      END FUNCTION APPENDTAIL_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    INTEGER, INTENT(IN) :: NKT, KA1, KA2, KA3
    REAL, INTENT(IN)    :: WN2(NKT), WNDDIR,SAT
    REAL, INTENT(INOUT)   :: INSPC(NKT,NTH)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    TYPE(FLD1_GRID)         :: GRID
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'APPENDTAIL')
#endif
    !
    GRID%NTH = NTH
    GRID%DTH = DTH
    GRID%TPI = TPI
    GRID%PI  = PI
    !
    IF ( APPENDTAIL_CPP ( INSPC, WN2, NKT, KA1, KA2, KA3, WNDDIR, SAT, &
         GRID, TH(1:NTH) ) .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN APPENDTAIL :'/             &
         '     MEMORY ALLOCATION FAILED IN C++ (FLD1_ww3.cpp)'/)
    !/
    !/ End of APPENDTAIL ------------------------------------------------- /
    !/
  END SUBROUTINE APPENDTAIL
  !/ ------------------------------------------------------------------- /
  !/
  !/ ------------------------------------------------------------------- /
  SUBROUTINE SIG2WN(SIG,DEPTH,WN)
    !/ ------------------------------------------------------------------- /
    !Author: Brandon Reichl (GSO/URI)
    !Origination  : 2013
    !Update       : March - 18 - 2015
    !             : June -22 -2018  (XYC)
    !             : December - 9 - 2026 (C++ in FLD1_ww3.cpp)
    !Puropse      : Convert from angular frequency to wavenumber
    !               using full gravity wave dispersion relation
    !               if tanh(kh)<0.99, otherwise uses deep-water
    !               approximation.
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION SIG2WN_CPP ( SIG, DEPTH, GRAV ) BIND(C, NAME='sig2wn_cpp')
        IMPORT :: C_FLOAT
        REAL(C_FLOAT), VALUE           :: SIG, DEPTH, GRAV
        REAL(C_FLOAT)                  :: SIG2WN_CPP
      END FUNCTION SIG2WN_CPP
    END INTERFACE
    !/
    REAL,INTENT(IN)    :: SIG,DEPTH
    REAL,INTENT(OUT)   :: WN
    !/ ------------------------------------------------------------------- /
    WN = SIG2WN_CPP ( SIG, DEPTH, GRAV )
  END SUBROUTINE SIG2WN
  !/ ------------------------------------------------------------------- /
  !/
  !/ ------------------------------------------------------------------- /
  SUBROUTINE WND2Z0M( W10M , ZNOTM )
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         09-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    09-Apr-2014 : Last Update.                        ( version 5.12 )
    !/    15-Aug-2016 : Updated for 2016 HWRF z0            ( J. Meixner   )
    !/    09-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Roughness length for a neutral 10 m wind (C++ in FLD1_ww3.cpp).
    !
    !/ ------------------------------------------------------------------- /
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION WND2Z0M_CPP ( W10M ) BIND(C, NAME='wnd2z0m_cpp')
        IMPORT :: C_FLOAT
        REAL(C_FLOAT), VALUE           :: W10M
        REAL(C_FLOAT)                  :: WND2Z0M_CPP
      END FUNCTION WND2Z0M_CPP
    END INTERFACE
    !/
    REAL, INTENT(IN)    :: W10M
    REAL, INTENT(OUT)   :: ZNOTM
    !/ ------------------------------------------------------------------- /
    ZNOTM = WND2Z0M_CPP ( W10M )
  END SUBROUTINE WND2Z0M
  !/ ------------------------------------------------------------------- /
  SUBROUTINE WND2SAT(WND10,SAT)
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           B. G. Reichl            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         09-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    15-Jan-2016 : Origination.                        ( version 5.12 )
    !/    04-Aug-2016 : Updated for 2016 HWRF CD/U10 curve  ( J. Meixner   )
    !/    09-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !  1. Purpose :
    !
    !     Gives level of saturation spectrum to produce
    !         equivalent Cd as in wnd2z0m (for neutral 10m wind)
    !         tuned for method of Reichl et al. 2014
    !         (C++ in FLD1_ww3.cpp)
    !/ ------------------------------------------------------------------- /
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION WND2SAT_CPP ( WND10 ) BIND(C, NAME='wnd2sat_cpp')
        IMPORT :: C_FLOAT
        REAL(C_FLOAT), VALUE           :: WND10
        REAL(C_FLOAT)                  :: WND2SAT_CPP
      END FUNCTION WND2SAT_CPP
    END INTERFACE
    !/
    REAL, INTENT(IN)    :: WND10
    REAL, INTENT(OUT)   :: SAT
    !/ ------------------------------------------------------------------- /
    SAT = WND2SAT_CPP ( WND10 )
  END SUBROUTINE WND2SAT
  !
  !/ End of module W3FLD1MD -------------------------------------------- /
  !/
END MODULE W3FLD1MD
