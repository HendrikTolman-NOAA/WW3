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
  !      NDSXNL    I.A.  Private  Unit numbers of the files xnl4v5.log,
  !                               xnl4v5.prt and xnl4v5.tst, written by
  !                               W3SNL2M.
  !      IXNLST    I.A.  Private  Status of these files: 0 not opened,
  !                               1 open, 2 could not be opened.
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
  !     See subroutine.
  !
  !  5. Remarks :
  !
  !     - The Xnl library (m_xnldata) writes no files and no screen
  !       output. Its warnings, errors and output lines are returned in
  !       a status report, which W3SNL2M writes after each call.
  !
  !  6. Switches :
  !
  !       !/S   Enable subroutine tracing.
  !       !/T   Enable general test output.
  !       !/T0  2-D print plot of source term.
  !       !/T1  Print arrays.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  PUBLIC
  !/
  INTEGER, PRIVATE, SAVE  :: NDSXNL(3) = 0, IXNLST(3) = 0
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
    !      STRACE    Subr. W3SERVMD   Subroutine tracing.
    !      xnl_main  Subr. m_xnldata  Main Xnl routine.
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
    !       of Gerbrant van Vledder.
    !
    !         iufind = 0
    !         iq_prt = 0
    !         iq_test = 0
    !         iq_trace = 0
    !         iq_log = 0
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !       !/S   Enable subroutine tracing.
    !       !/T   Enable general test output.
    !       !/T0  2-D print plot of source term.
    !       !/T1  Print arrays.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    !/
    USE CONSTANTS
    USE W3GDATMD, ONLY: NK, NTH, SIG, TH, IQTPE
    USE W3ODATMD, ONLY: NDSE, NDST, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
#ifdef W3_T0
    USE W3ARRYMD, ONLY: PRT2DS
#endif
#ifdef W3_T1
    USE W3ARRYMD, ONLY: OUTMAT
#endif
    USE m_xnldata, ONLY: xnl_main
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
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    REAL                    :: A2(NK,NTH), S2(NK,NTH), D2(NK,NTH)
#ifdef W3_T0
    REAL                    :: SOUT(NK,NK), DOUT(NK,NK)
#endif
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SNL2')
#endif
#ifdef W3_T
    WRITE (NDST,9000) IQTPE
#endif
    !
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
    CALL xnl_main ( A2, SIG(1:NK), TH, NK, NTH, DEPTH, IQTPE,       &
         S2, D2, IAPROC, IERR )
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
      ! ... Test output :
      !
#ifdef W3_T0
      DO IK=1, NK
        DO ITH=1, NTH
          SOUT(IK,ITH) = S(IK,ITH) * TPI * SIG(IK) / CG(IK)
          DOUT(IK,ITH) = D(IK,ITH)
        END DO
      END DO
      CALL PRT2DS (NDST, NK, NK, NTH, SOUT, SIG(1:NK), '  ', 1.,  &
           0.0, 0.001, 'Snl(f,t)', ' ', 'NONAME')
      CALL PRT2DS (NDST, NK, NK, NTH, DOUT, SIG(1:NK), '  ', 1.,  &
           0.0, 0.001, 'Diag Snl', ' ', 'NONAME')
#endif
      !
#ifdef W3_T1
      CALL OUTMAT (NDST, S, NTH, NTH, NK, 'Snl')
      CALL OUTMAT (NDST, D, NTH, NTH, NK, 'Diag Snl')
#endif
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
#ifdef W3_T
9000 FORMAT (' TEST W3SNL2 : IQTPE :',I4)
#endif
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
    !      STRACE    Subr. W3SERVMD    Subroutine tracing.
    !      init_constants
    !                Subr. m_xnldata   Xnl initialization routine.
    !      xnl_init  Subr. m_constants Xnl initialization routine.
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
    !  8. Structure :
    !
    !     - See source code.
    !
    !  9. Switches :
    !
    !       !/S      Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS
    USE W3GDATMD, ONLY: NK, NTH, SIG, TH,                           &
         NLTAIL, DPTHNL, NDPTHS, IQTPE
    USE W3ODATMD, ONLY: NDSE, NDST, IAPROC, NAPERR
    USE W3SERVMD, ONLY: EXTCDE
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    USE m_xnldata
    USE m_constants, ONLY: init_constants
    !/
    IMPLICIT NONE
    !/
    !/ Local parameters
    !/
    INTEGER                 :: IGRD, IERR
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    REAL                    :: XGRAV
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'INSNL2')
#endif
    !
    ! 1.  Set necessary values : ----------------------------------------- *
    !
    XGRAV  = GRAV
    IGRD   = 3
    !
#ifdef W3_T
    WRITE (NDST,9000) NLTAIL, XGRAV, IQTPE, IGRD, NDPTHS
    WRITE (NDST,9001) DPTHNL
    WRITE (NDST,9002) SIG(1)*TPIINV, SIG(NK)*TPIINV,             &
         TH(1)*RADE, TH(NTH)*RADE
#endif
    !
    ! 2.  Call initialization routines : --------------------------------- *
    !
    CALL init_constants
    !
    ! Possible bug (documented 01-Dec-2026): xnl_init expects the
    ! directions in degrees, TH is in radians. No effect for the full
    ! circle (IGRD = 3) used here (see xnl4v5_init.h).
    CALL xnl_init ( SIG(1:NK), TH, NK, NTH, NLTAIL, XGRAV,          &
         DPTHNL, NDPTHS, IQTPE, IGRD, IAPROC, IERR )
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
    !
#ifdef W3_T
9000 FORMAT (' TEST INSNL2 : NLTAIL :',F6.1/                      &
         '               XGRAV  :',F8.3/                      &
         '               IQTPE  :',I4/                        &
         '               IGRD   :',I4/                        &
         '               NDPTHS :',I4,'   (depths follow)')
9001 FORMAT ('             ',5E10.3)
9002 FORMAT ('               FREQS  :',2F8.3/                     &
         '               DIRS   :',2F6.1)
#endif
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
  !>  - Output lines of the channels log, print and test are written to
  !>    the files xnl4v5.log, xnl4v5.prt and xnl4v5.tst (the former
  !>    files of the Xnl library) on processor NAPERR. A file is created
  !>    when its first line is written.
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
    !/
    !  1. Purpose :
    !
    !     Write the status report of the Xnl library (warnings, errors
    !     and output lines), and clear the report.
    !
    !  2. Method :
    !
    !     Read the messages with xnl_message_count, xnl_message_get and
    !     xnl_message_line, and the output lines with xnl_output_count
    !     and xnl_output_get of module m_xnldata.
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
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      xnl_message_count  Func. m_xnldata Number of messages.
    !      xnl_message_get    Subr. m_xnldata Get a message.
    !      xnl_message_line   Subr. m_xnldata Get an additional line.
    !      xnl_output_count   Func. m_xnldata Number of output lines.
    !      xnl_output_get     Subr. m_xnldata Get an output line.
    !      xnl_report_clear   Subr. m_xnldata Clear the status report.
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !     W3SNL2, INSNL2
    !
    !  7. Remarks :
    !
    !     - The files xnl4v5.log/prt/tst are kept open until the end of
    !       the run, as by the Xnl library before. With several grids,
    !       the output of all grids is written to the same files (the
    !       Xnl library recreated the files in each call of xnl_init).
    !     - If a file cannot be opened, its lines are not written.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE W3ODATMD, ONLY: NDSE, NDSO, IAPROC, NAPERR, NAPOUT
    USE m_xnldata, ONLY: xnl_message_count, xnl_message_get,        &
         xnl_message_line, xnl_output_count, xnl_output_get,        &
         xnl_report_clear, xnl_out_log, xnl_out_prt, xnl_out_tst,   &
         xnl_out_scr
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: ROUTINE
    !
    INTEGER                 :: IMSG, ILINE, ISEV, NLINES, ICHAN,    &
         IERR
    LOGICAL                 :: WRITTEN(3)
    CHARACTER(LEN=16)       :: NAME
    CHARACTER(LEN=128)      :: TEXT, LINE
    CHARACTER(LEN=256)      :: TRACE, OLINE
    CHARACTER(LEN=10), PARAMETER :: FNAME(3) =                      &
         (/ 'xnl4v5.log', 'xnl4v5.prt', 'xnl4v5.tst' /)
    !
    ! 1.  Warnings and errors -------------------------------------------- *
    !
    DO IMSG=1, xnl_message_count()
      CALL xnl_message_get ( IMSG, ISEV, NAME, TEXT, TRACE, NLINES )
      IF ( IAPROC .EQ. NAPERR ) THEN
        IF ( ISEV .EQ. 1 ) THEN
          WRITE (NDSE,1000) ROUTINE, TRIM(NAME)
        ELSE
          WRITE (NDSE,1001) ROUTINE, TRIM(NAME)
        END IF
        IF ( LEN_TRIM(TEXT) .GT. 0 ) WRITE (NDSE,1002) TRIM(TEXT)
        DO ILINE=1, NLINES
          CALL xnl_message_line ( IMSG, ILINE, LINE )
          WRITE (NDSE,1002) TRIM(LINE)
        END DO
        IF ( LEN_TRIM(TRACE) .GT. 0 ) WRITE (NDSE,1003) TRIM(TRACE)
      END IF
    END DO
    !
    ! 2.  Output lines --------------------------------------------------- *
    !
    ! The channels log, print and test (1, 2, 3) are the indices of
    ! NDSXNL, IXNLST and FNAME
    !
    WRITTEN = .FALSE.
    DO ILINE=1, xnl_output_count()
      CALL xnl_output_get ( ILINE, ICHAN, OLINE )
      IF ( ICHAN .EQ. xnl_out_scr ) THEN
        IF ( IAPROC .EQ. NAPOUT ) WRITE (NDSO,'(A)') TRIM(OLINE)
      ELSE IF ( ICHAN .EQ. xnl_out_log .OR. ICHAN .EQ. xnl_out_prt  &
           .OR. ICHAN .EQ. xnl_out_tst ) THEN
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
    DO ICHAN=1, 3
      IF ( WRITTEN(ICHAN) ) FLUSH ( NDSXNL(ICHAN) )
    END DO
    !
    CALL xnl_report_clear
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
