!> @file
!> @brief Interface module to exact nonlinear interactions.
!>
!> @author H. L. Tolman
!> @author G. Ph. van Vledder
!> @date   29-May-2009
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Interface module to exact nonlinear interactions.
!>
!> @author H. L. Tolman
!> @author G. Ph. van Vledder
!> @date   29-May-2009
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3SNL2MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |        G. Ph. van Vledder         |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         29-May-2009 |
  !/                  +-----------------------------------+
  !/
  !/    14-Feb-2000 : Origination.                        ( version 2.01 )
  !/    02-Feb-2001 : Exact-NL version 3.0                ( version 2.07 )
  !/    26-Aug-2002 : Exact-NL version 4.0                ( version 2.22 )
  !/    11-Nov-2002 : Interface fix.                      ( version 3.00 )
  !/    25-Sep-2003 : Exact-NL version 5.0                ( version 3.05 )
  !/    24-Dec-2004 : Multiple model version.             ( version 3.06 )
  !/    29-May-2009 : Preparing distribution version.     ( version 3.14 )
  !/    01-Dec-2026 : Print Xnl messages (W3SNL2M)        ( version X.XX )
  !/    02-Dec-2026 : Write Xnl status report (W3SNL2M)   ( version X.XX )
  !/    02-Dec-2026 : S, T, T0 and T1 switch code removed ( version X.XX )
  !/    02-Dec-2026 : Xnl library in C++ (xnl4v5_capi.h)  ( version X.XX )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Interface module to exact nonlinear interactions.
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      NDSXNL    I.A.  Private  Unit numbers of the files xnl4v5.log
  !                               and xnl4v5.prt, written by W3SNL2M.
  !      IXNLST    I.A.  Private  Status of these files: 0 not opened,
  !                               1 open, 2 could not be opened.
  !      XNL_OUT_LOG, XNL_OUT_PRT, XNL_OUT_SCR
  !                I.P.  Private  Channels of the output lines of the
  !                               Xnl status report (log, print, screen).
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SNL2    Subr. Public   Interface to Xnl calculation routines.
  !      INSNL2    Subr. Public   Initialization of Xnl routines.
  !      W3SNL2M   Subr. Public   Write the status report of Xnl.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !     See subroutine. The Xnl library is called through its C
  !     interface (xnl4v5_capi.h), with the BIND(C) interfaces below.
  !
  !  5. Remarks :
  !
  !     - The Xnl library (C++, xnl4v5.h, translated from the Fortran
  !       Xnl library by G. Ph. van Vledder, mod_xnl4v5.f90) writes no
  !       files and no screen output. Its warnings, errors and output
  !       lines are returned in a status report, which W3SNL2M writes
  !       after each call.
  !     - The library has one state (as the former Fortran module
  !       m_xnldata). Possible bug (not tested): INSNL2 initializes it
  !       each time a model definition file is read, so that with
  !       several grids (ww3_multi) the setup of the last grid is used
  !       for all grids, which is wrong if the spectral grids differ.
  !
  !  6. Switches :
  !
  !     None.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT, C_CHAR
  !/
  PUBLIC
  !/
  INTEGER, PRIVATE, SAVE  :: NDSXNL(2) = 0, IXNLST(2) = 0
  INTEGER, PRIVATE, PARAMETER :: XNL_OUT_LOG = 1, XNL_OUT_PRT = 2,  &
       XNL_OUT_SCR = 3
  !/
  !/ C interface of the Xnl library (xnl4v5_capi.h)
  !/
  INTERFACE
    SUBROUTINE XNL_CONFIG_ENTRY_ADD_CPP ( KEY, KEY_LENGTH, VALUE )   &
         BIND(C, NAME='xnl_config_entry_add_cpp')
      IMPORT :: C_INT, C_FLOAT, C_CHAR
      CHARACTER(KIND=C_CHAR), INTENT(IN) :: KEY(*)
      INTEGER(C_INT), VALUE, INTENT(IN)  :: KEY_LENGTH
      REAL(C_FLOAT), VALUE, INTENT(IN)   :: VALUE
    END SUBROUTINE XNL_CONFIG_ENTRY_ADD_CPP
    INTEGER(C_INT) FUNCTION XNL_INIT_CPP ( SIGMA, DIRD, NSIGMA,     &
         NDIR, PFTAIL, X_GRAV, DEPTH, NDEPTH, IQUAD, IQGRID, IPROC, &
         CONFIG_FOUND ) BIND(C, NAME='xnl_init_cpp')
      IMPORT :: C_INT, C_FLOAT
      REAL(C_FLOAT), INTENT(IN)          :: SIGMA(*), DIRD(*),     &
           DEPTH(*)
      INTEGER(C_INT), VALUE, INTENT(IN)  :: NSIGMA, NDIR, NDEPTH,  &
           IQUAD, IQGRID, IPROC, CONFIG_FOUND
      REAL(C_FLOAT), VALUE, INTENT(IN)   :: PFTAIL, X_GRAV
    END FUNCTION XNL_INIT_CPP
    INTEGER(C_INT) FUNCTION XNL_MAIN_CPP ( ASPEC, SIGMA, ANGLE,     &
         NSIG, NDIR, DEPTH, IQUAD, XNL, DIAG, IPROC )               &
         BIND(C, NAME='xnl_main_cpp')
      IMPORT :: C_INT, C_FLOAT
      REAL(C_FLOAT), INTENT(IN)          :: ASPEC(*), SIGMA(*),    &
           ANGLE(*)
      INTEGER(C_INT), VALUE, INTENT(IN)  :: NSIG, NDIR, IQUAD,     &
           IPROC
      REAL(C_FLOAT), VALUE, INTENT(IN)   :: DEPTH
      REAL(C_FLOAT), INTENT(OUT)         :: XNL(*), DIAG(*)
    END FUNCTION XNL_MAIN_CPP
    INTEGER(C_INT) FUNCTION XNL_MESSAGE_COUNT_CPP ( )               &
         BIND(C, NAME='xnl_message_count_cpp')
      IMPORT :: C_INT
    END FUNCTION XNL_MESSAGE_COUNT_CPP
    INTEGER(C_INT) FUNCTION XNL_MESSAGE_GET_CPP ( INDEX, SEVERITY,  &
         NAME, NAME_LENGTH, TEXT, TEXT_LENGTH, TRACE, TRACE_LENGTH )&
         BIND(C, NAME='xnl_message_get_cpp')
      IMPORT :: C_INT, C_CHAR
      INTEGER(C_INT), VALUE, INTENT(IN)  :: INDEX, NAME_LENGTH,    &
           TEXT_LENGTH, TRACE_LENGTH
      INTEGER(C_INT), INTENT(OUT)        :: SEVERITY
      CHARACTER(KIND=C_CHAR), INTENT(OUT) :: NAME(*), TEXT(*),     &
           TRACE(*)
    END FUNCTION XNL_MESSAGE_GET_CPP
    SUBROUTINE XNL_MESSAGE_LINE_GET_CPP ( INDEX, LINE_INDEX, LINE,  &
         LINE_LENGTH ) BIND(C, NAME='xnl_message_line_get_cpp')
      IMPORT :: C_INT, C_CHAR
      INTEGER(C_INT), VALUE, INTENT(IN)  :: INDEX, LINE_INDEX,     &
           LINE_LENGTH
      CHARACTER(KIND=C_CHAR), INTENT(OUT) :: LINE(*)
    END SUBROUTINE XNL_MESSAGE_LINE_GET_CPP
    INTEGER(C_INT) FUNCTION XNL_OUTPUT_COUNT_CPP ( )                &
         BIND(C, NAME='xnl_output_count_cpp')
      IMPORT :: C_INT
    END FUNCTION XNL_OUTPUT_COUNT_CPP
    INTEGER(C_INT) FUNCTION XNL_OUTPUT_GET_CPP ( INDEX, LINE,       &
         LINE_LENGTH ) BIND(C, NAME='xnl_output_get_cpp')
      IMPORT :: C_INT, C_CHAR
      INTEGER(C_INT), VALUE, INTENT(IN)  :: INDEX, LINE_LENGTH
      CHARACTER(KIND=C_CHAR), INTENT(OUT) :: LINE(*)
    END FUNCTION XNL_OUTPUT_GET_CPP
    SUBROUTINE XNL_REPORT_CLEAR_CPP ( )                             &
         BIND(C, NAME='xnl_report_clear_cpp')
    END SUBROUTINE XNL_REPORT_CLEAR_CPP
  END INTERFACE
  !/
  PRIVATE :: XNL_CONFIG_ENTRY_ADD_CPP, XNL_INIT_CPP, XNL_MAIN_CPP,  &
       XNL_MESSAGE_COUNT_CPP, XNL_MESSAGE_GET_CPP,                  &
       XNL_MESSAGE_LINE_GET_CPP, XNL_OUTPUT_COUNT_CPP,              &
       XNL_OUTPUT_GET_CPP, XNL_REPORT_CLEAR_CPP, C_INT, C_FLOAT,     &
       C_CHAR
  !/
CONTAINS
!/ ------------------------------------------------------------------- /
!>
!> @brief Interface to exact interactions.
!>
!> @param[in] A      Action spectrum A(ITH,IK) as a function of
!>                   direction (rad)  and wavenumber.
!> @param[in] CG     Group velocities (dimension NK).
!> @param[in] DEPTH  Water depth in meters.
!> @param[out] S     Source term.
!> @param[out] D     Diagonal term of derivative.
!>
!> @author H. L. Tolman
!> @author G. Ph. van Vledder
!> @date   24-Dec-2004
!>
  SUBROUTINE W3SNL2 (  A, CG, DEPTH, S, D )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |        G. Ph. van Vledder         |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         24-Dec-2004 |
    !/                  +-----------------------------------+
    !/
    !/    14-Feb-2000 : Origination                         ( version 2.01 )
    !/    02-Feb-2001 : Exact-NL version 3.0                ( version 2.07 )
    !/    26-Aug-2002 : Exact-NL version 4.0                ( version 2.22 )
    !/    11-Nov-2002 : Interface fix                       ( version 3.00 )
    !/    25-Sep-2003 : Exact-NL version 5.0                ( version 3.05 )
    !/    24-Dec-2004 : Multiple model version.             ( version 3.06 )
    !/    04-Jul-2025 : Remove labelled statements          ( version X.XX )
    !/    01-Dec-2026 : Print Xnl messages (W3SNL2M)        ( version X.XX )
    !/    02-Dec-2026 : S, T, T0 and T1 switch code removed ( version X.XX )
    !/    02-Dec-2026 : Xnl library in C++ (xnl_main_cpp)   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Interface to exact interactions
    !
    !  2. Method :
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action spectrum A(ITH,IK) as a function of
    !                         direction (rad)  and wavenumber.
    !       CG      R.A.  I   Group velocities (dimension NK).
    !       DEPTH   Real  I   Water depth in meters.
    !       S       R.A.  O   Source term.
    !       D       R.A.  O   Diagonal term of derivative.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module     Description
    !     ----------------------------------------------------------------
    !      xnl_main_cpp
    !                Func. C++        Main Xnl routine (XNL_MAIN,
    !                                 xnl4v5_capi.h).
    !      W3SNL2M   Subr. W3SNL2MD   Write the Xnl status report.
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
    !     - The following settings are hardwired into the xnl_init routine
    !       of Gerbrant van Vledder (they can be reset in the file
    !       xnl4v5.cfg, read by INSNL2).
    !
    !         iq_prt = 0
    !         iq_log = 0
    !         iq_screen = 0
    !
    !       (corrected 02-Dec-2026: iufind was listed as 0; iufind is
    !       removed with the files of the library).
    !       The settings iq_test and iq_trace are removed from the Xnl
    !       library (with their output), as the S and T switch code here.
    !     - The S, T, T0 and T1 switch code is removed (02-Dec-2026), as
    !       for the other converted source terms. Possible bug in the
    !       removed T0 code: SOUT(IK,ITH) was set from S(IK,ITH) with S
    !       dimensioned (NTH,NK), and SOUT and DOUT were dimensioned
    !       (NK,NK) instead of (NK,NTH).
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
    !/
    USE W3GDATMD, ONLY: NK, NTH, SIG, TH, IQTPE
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NTH,NK), CG(NK), DEPTH
    REAL, INTENT(OUT)       :: S(NTH,NK), D(NTH,NK)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IK, ITH, IERR = 0
    REAL                    :: A2(NK,NTH), S2(NK,NTH), D2(NK,NTH)
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Convert input spectrum ----------------------------------------- *
    !     (Action sigma spectrum, reversed indices)
    !
    DO IK=1, NK
      DO ITH=1, NTH
        A2(IK,ITH) = A(ITH,IK) / CG(IK)
      END DO
    END DO
    !
    ! 2.  Call exact interaction routines -------------------------------- *
    !
    IERR = XNL_MAIN_CPP ( A2, SIG(1:NK), TH, NK, NTH, DEPTH, IQTPE, &
         S2, D2, IAPROC )
    !
    ! Print warnings and errors of the Xnl library
    !
    CALL W3SNL2M ( 'W3SNL2' )
    !
    IF ( IERR .EQ. 0 ) THEN
      !
      ! 3.  Pack results in proper format ---------------------------------- *
      !
      DO IK=1, NK
        DO ITH=1, NTH
          S(ITH,IK) = S2(IK,ITH) * CG(IK)
          D(ITH,IK) = D2(IK,ITH)
        END DO
      END DO
      !
    ELSE
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) IERR
      CALL EXTCDE ( 1 )
      !
    END IF
    !
    RETURN
    !
    ! Format statements
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SNL2 :'/                &
         '     xnl_main RETURN CODE NON ZERO : ',I4,' ***'/)
    !
    !/
    !/ End of W3SNL2 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SNL2
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Preprocessing for nonlinear interactions (Xnl).
  !>
  !> @author H. L. Tolman
  !> @author G. Ph. van Vledder
  !> @date   24-Dec-2004
  !>
  SUBROUTINE INSNL2
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |        G. Ph. van Vledder         |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         24-Dec-2004 |
    !/                  +-----------------------------------+
    !/
    !/    02-Feb-2001 : Origination.                        ( version 2.07 )
    !/    25-Sep-2003 : Exact-NL version 5.0                ( version 3.05 )
    !/    24-Dec-2004 : Multiple model version.             ( version 3.06 )
    !/    01-Dec-2026 : Possible bug in direction units documented ( X.XX )
    !/    01-Dec-2026 : Print Xnl messages (W3SNL2M)        ( version X.XX )
    !/    02-Dec-2026 : S and T switch code removed         ( version X.XX )
    !/    02-Dec-2026 : Xnl library in C++, xnl4v5.cfg read ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Preprocessing for nonlinear interactions (Xnl).
    !
    !  2. Method :
    !
    !     See Xnl documentation.
    !
    !  3. Parameters :
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module      Description
    !     ----------------------------------------------------------------
    !      xnl_config_entry_add_cpp
    !                Subr. C++         Entry of xnl4v5.cfg (xnl4v5_capi.h).
    !      xnl_init_cpp
    !                Func. C++         Xnl initialization routine
    !                                  (XNL_INIT, xnl4v5_capi.h).
    !      W3SNL2M   Subr. W3SNL2MD    Write the Xnl status report.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Model definition file management.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !  7. Remarks :
    !
    !     - The S and T switch code is removed (02-Dec-2026), as for the
    !       other converted source terms.
    !     - The modules of init_constants and xnl_init were interchanged
    !       in the list of subroutines used (corrected 02-Dec-2026).
    !     - The configuration file xnl4v5.cfg of the Xnl library (KEY
    !       value pairs, list-directed) is read here, as before in
    !       Q_SETCONFIG of the library, and its entries are passed to the
    !       library (02-Dec-2026). The constants of the Xnl library
    !       (init_constants) are set by the library.
    !
    !  8. Structure :
    !
    !     - See source code.
    !
    !  9. Switches :
    !
    !     None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS
    USE W3GDATMD, ONLY: NK, NTH, SIG, TH,                           &
         NLTAIL, DPTHNL, NDPTHS, IQTPE
    USE W3ODATMD, ONLY: NDSE, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    !/ Local parameters
    !/
    INTEGER                 :: IGRD, IERR, IUCFG, IEND, ICFG
    REAL                    :: XGRAV, RPAR
    CHARACTER(LEN=10)       :: CPAR
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Set necessary values : ----------------------------------------- *
    !
    XGRAV  = GRAV
    IGRD   = 3
    !
    ! 2.  Configuration file of the Xnl library : ------------------------ *
    !     (KEY value pairs, read as in Q_SETCONFIG of the library)
    !
    ICFG   = 0
    OPEN ( NEWUNIT=IUCFG, FILE='xnl4v5.cfg', STATUS='OLD',           &
         FORM='FORMATTED', ACTION='READ', IOSTAT=IEND )
    IF ( IEND .EQ. 0 ) THEN
      ICFG   = 1
      DO
        READ (IUCFG,*,IOSTAT=IEND) CPAR, RPAR
        IF ( IEND .NE. 0 ) EXIT
        CALL XNL_CONFIG_ENTRY_ADD_CPP ( CPAR, LEN(CPAR), RPAR )
      END DO
      CLOSE ( IUCFG )
    END IF
    !
    ! 3.  Call initialization routines : --------------------------------- *
    !
    ! Possible bug (documented 01-Dec-2026): xnl_init expects the
    ! directions in degrees, TH is in radians. No effect for the full
    ! circle (IGRD = 3) used here (see xnl4v5_init.h).
    IERR = XNL_INIT_CPP ( SIG(1:NK), TH, NK, NTH, NLTAIL, XGRAV,     &
         DPTHNL, NDPTHS, IQTPE, IGRD, IAPROC, ICFG )
    !
    ! Print warnings and errors of the Xnl library
    !
    CALL W3SNL2M ( 'INSNL2' )
    !
    IF ( IERR .NE. 0 ) THEN
      IF ( IAPROC .EQ. NAPERR ) WRITE (NDSE,1000) IERR
      CALL EXTCDE ( 1 )
    END IF
    !
    RETURN
    !
    !     Format statements
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN INSNL2 :'/                &
         '     xnl_init RETURN CODE NON ZERO : ',I8/)
    !/
    !/ End of INSNL2 ----------------------------------------------------- /
    !/
  END SUBROUTINE INSNL2
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Write the status report of the Xnl library.
  !>
  !> @details The Xnl library does not write to any file or to the
  !>  screen. It adds its warnings and errors (messages) and its output
  !>  lines to a status report, which this routine writes and clears. It
  !>  is called after xnl_init (INSNL2) and xnl_main (W3SNL2).
  !>  - Messages are printed to NDSE on processor NAPERR, as the other
  !>    error output of W3SNL2 and INSNL2. The calling routine stops the
  !>    model after an error (non-zero return code).
  !>  - Output lines of the channels log and print are written to the
  !>    files xnl4v5.log and xnl4v5.prt (the former files of the Xnl
  !>    library) on processor NAPERR. A file is created when its first
  !>    line is written. With the default settings of the library
  !>    (PRINT, LOGGING and SCREEN 0, see xnl4v5.cfg) there are no
  !>    output lines, so that no files are created.
  !>  - Output lines of the channel screen are written to NDSO on
  !>    processor NAPOUT.
  !>  The report is cleared on all processors.
  !>
  !> @param[in] ROUTINE  Name of the calling routine.
  !>
  !> @author H. L. Tolman  @date 02-Dec-2026
  !>
  SUBROUTINE W3SNL2M ( ROUTINE )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         02-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    01-Dec-2026 : Origination.                        ( version X.XX )
    !/    02-Dec-2026 : Output lines of the status report.  ( version X.XX )
    !/    02-Dec-2026 : C interface of the Xnl library.     ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Write the status report of the Xnl library (warnings, errors
    !     and output lines), and clear the report.
    !
    !  2. Method :
    !
    !     Read the messages and output lines with the C interface of the
    !     Xnl library (xnl4v5_capi.h).
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       ROUTINE   C*(*)  I   Name of the calling routine.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name                     Type  Description (xnl4v5_capi.h)
    !     ----------------------------------------------------------------
    !      xnl_message_count_cpp    Func. Number of messages.
    !      xnl_message_get_cpp      Func. Get a message.
    !      xnl_message_line_get_cpp Subr. Get an additional line.
    !      xnl_output_count_cpp     Func. Number of output lines.
    !      xnl_output_get_cpp       Func. Get an output line.
    !      xnl_report_clear_cpp     Subr. Clear the status report.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !     W3SNL2, INSNL2
    !
    !  7. Remarks :
    !
    !     - The files xnl4v5.log/prt are kept open until the end of
    !       the run, as by the Xnl library before. With several grids,
    !       the output of all grids is written to the same files (the
    !       Xnl library recreated the files in each call of xnl_init).
    !     - If a file cannot be opened, its lines are not written.
    !     - With the default settings of the Xnl library there is no
    !       output (since 02-Dec-2026 also no banner in xnl4v5.prt), so
    !       that W3SNL2M only prints warnings and errors.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3ODATMD, ONLY: NDSE, NDSO, IAPROC, NAPERR, NAPOUT
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: ROUTINE
    !
    INTEGER                 :: IMSG, ILINE, ISEV, NLINES, ICHAN,    &
         IERR
    LOGICAL                 :: WRITTEN(2)
    CHARACTER(LEN=16)       :: NAME
    CHARACTER(LEN=128)      :: TEXT, LINE
    CHARACTER(LEN=256)      :: TRACE, OLINE
    CHARACTER(LEN=10), PARAMETER :: FNAME(2) =                      &
         (/ 'xnl4v5.log', 'xnl4v5.prt' /)
    !
    ! 1.  Warnings and errors -------------------------------------------- *
    !
    DO IMSG=1, XNL_MESSAGE_COUNT_CPP()
      NLINES = XNL_MESSAGE_GET_CPP ( IMSG, ISEV, NAME, LEN(NAME),    &
           TEXT, LEN(TEXT), TRACE, LEN(TRACE) )
      IF ( IAPROC .EQ. NAPERR ) THEN
        IF ( ISEV .EQ. 1 ) THEN
          WRITE (NDSE,1000) ROUTINE, TRIM(NAME)
        ELSE
          WRITE (NDSE,1001) ROUTINE, TRIM(NAME)
        END IF
        IF ( LEN_TRIM(TEXT) .GT. 0 ) WRITE (NDSE,1002) TRIM(TEXT)
        DO ILINE=1, NLINES
          CALL XNL_MESSAGE_LINE_GET_CPP ( IMSG, ILINE, LINE,        &
               LEN(LINE) )
          WRITE (NDSE,1002) TRIM(LINE)
        END DO
        IF ( LEN_TRIM(TRACE) .GT. 0 ) WRITE (NDSE,1003) TRIM(TRACE)
      END IF
    END DO
    !
    ! 2.  Output lines --------------------------------------------------- *
    !
    ! The channels log and print (1, 2) are the indices of NDSXNL,
    ! IXNLST and FNAME
    !
    WRITTEN = .FALSE.
    DO ILINE=1, XNL_OUTPUT_COUNT_CPP()
      ICHAN = XNL_OUTPUT_GET_CPP ( ILINE, OLINE, LEN(OLINE) )
      IF ( ICHAN .EQ. XNL_OUT_SCR ) THEN
        IF ( IAPROC .EQ. NAPOUT ) WRITE (NDSO,'(A)') TRIM(OLINE)
      ELSE IF ( ICHAN .EQ. XNL_OUT_LOG .OR.                         &
           ICHAN .EQ. XNL_OUT_PRT ) THEN
        IF ( IAPROC .EQ. NAPERR ) THEN
          IF ( IXNLST(ICHAN) .EQ. 0 ) THEN
            OPEN ( NEWUNIT=NDSXNL(ICHAN), FILE=FNAME(ICHAN),          &
                 STATUS='REPLACE', ACTION='WRITE', IOSTAT=IERR )
            IF ( IERR .EQ. 0 ) THEN
              IXNLST(ICHAN) = 1
            ELSE
              IXNLST(ICHAN) = 2
              WRITE (NDSE,1004) ROUTINE, FNAME(ICHAN), IERR
            END IF
          END IF
          IF ( IXNLST(ICHAN) .EQ. 1 ) THEN
            WRITE (NDSXNL(ICHAN),'(A)') TRIM(OLINE)
            WRITTEN(ICHAN) = .TRUE.
          END IF
        END IF
      END IF
    END DO
    DO ICHAN=1, 2
      IF ( WRITTEN(ICHAN) ) FLUSH ( NDSXNL(ICHAN) )
    END DO
    !
    CALL XNL_REPORT_CLEAR_CPP
    !
    RETURN
    !
    !     Format statements
    !
1000 FORMAT (/' *** WAVEWATCH III WARNING IN ',A,' (Xnl) : ',A)
1001 FORMAT (/' *** WAVEWATCH III ERROR IN ',A,' (Xnl) : ',A)
1002 FORMAT ( '     ',A)
1003 FORMAT ( '     Xnl trace : ',A)
1004 FORMAT (/' *** WAVEWATCH III WARNING IN ',A,' (Xnl) : ',      &
         'CANNOT OPEN ',A,', IOSTAT =',I6)
    !/
    !/ End of W3SNL2M ---------------------------------------------------- /
    !/
  END SUBROUTINE W3SNL2M
  !/
  !/ End of module W3SNL2MD -------------------------------------------- /
  !/
END MODULE W3SNL2MD
